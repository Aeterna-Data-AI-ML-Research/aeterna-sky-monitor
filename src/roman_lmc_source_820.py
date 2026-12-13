"""Test the 3.18-hour binary interpretation of WFI01 cadence source 820."""

import argparse
import csv
from itertools import combinations, product
from pathlib import Path
import re

import asdf
import numpy as np

from expanded_sample import write_json
from progress import progress_run
from real_photometry import resource_log
from roman_dense_cutouts import sha
from roman_lmc_confirmation import archived
from roman_lmc_discovery_archive import BANDS
from roman_lmc_discovery_search import blocks
from roman_lmc_discovery_sed import measure_band
from roman_lmc_night_errors import scaled_mad
from roman_lmc_discovery_pixels import load
from roman_lmc_offline_colors import corrected_aperture
from roman_lmc_stellar_search import NativePatch, patch_curves, relative, seal
from validate_source import csv_output


SOURCE = 820
OUT = Path('/output')
PRIOR = Path('/stellar')
CACHE = Path('/cache')
DATA = Path('/data')
LEDGER = Path('/shared/progress.sqlite3')
Q_PRODUCT = re.compile(r'r(01006\d{14})_\d{4}_wfi\d{2}_(f\d{3})_cal')
MIN_APERTURE_MARGIN = 12


def read(path):
    from roman_lmc_17det_report import read_json
    return read_json(path)


def cached_q_paths():
    for root in (DATA/'roman-lmc-cadence', DATA/'roman-lmc-repeat', CACHE/'roman-lmc-repeat/cutouts'):
        manifest = root/'manifest.json'
        if manifest.is_file():
            rows = read(manifest)
            rows = rows.get('verified', rows.get('visits', rows.get('cutouts', [])))
            for row in rows:
                name = row.get('product', '')
                if Q_PRODUCT.fullmatch(Path(name).stem):
                    yield root/name, row
        else:
            for path in sorted(root.glob('r01006*_cal.asdf')):
                yield path, {}
    discovery = CACHE/'roman-lmc-discovery'
    for root in [discovery, *sorted((discovery/'target_followups').glob('*'))]:
        for dirname, name in (('q-1272', 'q_1272_manifest.json'), ('q-1272-retry', 'q_1272_retry_manifest.json')):
            manifest = root/name
            if manifest.is_file():
                for band, row in sorted(read(manifest).items()):
                    if row.get('status') == 'verified':
                        yield root/dirname/f'{band}.asdf', row
    for root in sorted(CACHE.glob('roman-lmc-phase/*/micro-stamps/q/*')):
        if Q_PRODUCT.fullmatch(root.name):
            receipt = root/'receipt.json'
            if not receipt.is_file():
                continue
            metadata = read(receipt)
            for row in metadata.get('results', []):
                if isinstance(row, dict) and row.get('path'):
                    yield root/Path(row['path']).name, row
            for path in sorted(root.glob('*.asdf')):
                if not path.name.startswith('._'):
                    yield path, dict(product=root.name+'.asdf')


def q_inventory(scene, record):
    with Path('/metadata/visits_Q.csv').open(encoding='utf-8-sig', newline='') as stream:
        visits = {row['visit_id'] for row in csv.DictReader(stream)}
    result, seen = [], set()
    for path, expected in cached_q_paths():
        if path in seen or not path.is_file():
            continue
        seen.add(path)
        with asdf.open(path, lazy_load=True) as item:
            tree = item.tree
            info = dict(tree.get('provenance', {}))
            name = info.get('product', expected.get('product', path.name))
            match = Q_PRODUCT.fullmatch(Path(name).stem)
            if match is None or match[1] not in visits:
                continue
            if not all(k in tree for k in ('wcs', 'data', 'err', 'dq')):
                continue
            origin = info.get('bounds', info.get('origin', tree.get('origin', tree.get('bounds'))))
            if origin is None:
                continue
            bounds = np.asarray(origin, dtype=float)[:2]
            wcs = tree['wcs']
            xy = np.asarray(wcs.invert(*scene[0], with_bounding_box=False)) - bounds
            dimensions = np.asarray(tree['data'].shape[::-1])
            finite = np.isfinite(xy).all()
            margin = float(min(xy[0], xy[1], *(dimensions-1-xy))) if finite else None
        digest = sha(path)
        pinned = expected.get('cutout_sha256', expected.get('sha256'))
        if pinned is not None and digest != pinned:
            raise ValueError(f'Cached Dataset Q checksum fails for {path}')
        band = match[2].upper()
        contained = margin is not None and margin >= MIN_APERTURE_MARGIN
        status = 'outside_retained_pixels'
        photometry = {}
        if margin is not None and 0 <= margin < MIN_APERTURE_MARGIN:
            status = 'insufficient_aperture_margin'
        if contained:
            calibration = ('pixelarea_steradians', 'conversion_megajanskys', 'conversion_uncertainty')
            if not all(key in info for key in calibration):
                status = 'no_absolute_calibration_in_cutout'
            elif len(scene) < 2:
                status = 'no_scene_neighbor'
            else:
                row = dict(info, filter=band, product=name, cutout_sha256=digest,
                           bounds=bounds.tolist(), scene_positions_deg=scene.tolist())
                try:
                    photometry = measure_band(path, row, record, aperture_mode=True)
                    status = photometry['status']
                except (ValueError, np.linalg.LinAlgError) as error:
                    status = 'fit_requires_review'
                    photometry = dict(reason=str(error))
        result.append(dict(path=str(path), product=name, filter=band, status=status,
                           target_margin_px=margin, sha256=digest, manifest_hash_verified=pinned is not None,
                           **{k: v for k, v in photometry.items() if k not in ('status', 'filter', 'product')}))
    bands = {}
    for band in BANDS:
        rows = [row for row in result if row['filter'] == band]
        covered = [row for row in rows if (row['target_margin_px'] or 0) >= MIN_APERTURE_MARGIN]
        measured = [row for row in covered if row['status'] == 'measured']
        bands[band] = dict(cached=len(rows), covering=len(covered), measured=len(measured),
                           status='measured' if measured else 'no_calibrated_detection' if covered else 'no_cached_pixels')
    colors = {}
    for a, b in combinations(BANDS, 2):
        left = next((row for row in result if row['filter'] == a and row['status'] == 'measured'), None)
        right = next((row for row in result if row['filter'] == b and row['status'] == 'measured'), None)
        if left and right:
            colors[f'{a}-{b}'] = dict(ab_color=left['ab_mag']-right['ab_mag'],
                                     error=float(np.hypot(left['ab_mag_error'], right['ab_mag_error'])),
                                     utc=[left.get('utc'), right.get('utc')])
    record('source_820_cached_dataset_q', 'succeeded', cutouts=len(result), bands=bands, colors=colors)
    return dict(bands=bands, colors=colors, cutouts=result)


def columns(t, period, multipliers):
    phase = 2*np.pi*t/period
    return np.column_stack([basis(h*phase) for h in multipliers for basis in (np.cos, np.sin)])


def noise_floor(t, y, e):
    recent = np.diff(t) <= 5/60
    scatter = float(scaled_mad(np.diff(y)[recent]))/np.sqrt(2) if recent.any() else 0.
    return np.maximum(e, max(.001, scatter))


def solve(design, y, noise):
    scaled = design/noise[:, None]
    operator = np.linalg.pinv(scaled)
    coefficients = operator@(y/noise)
    residual = (y-design@coefficients)/noise
    return coefficients, residual, operator


def minima(t, y, e, period, block, origin):
    t = t-origin
    time_groups = np.cumsum(np.r_[0, np.diff(t) > .5])
    baseline = (time_groups[:, None] == np.unique(time_groups)).astype(float)
    equal = np.column_stack((baseline, columns(t, period, (1, 2))))
    orbital = np.column_stack((equal, columns(t, 2*period, (1, 3))))
    noise = noise_floor(t, y, e)
    coefficients, equal_residual, _ = solve(equal, y, noise)
    _, orbit_residual, _ = solve(orbital, y, noise)
    grid = np.linspace(0., period, 2048, endpoint=False)
    wave = columns(grid, period, (1, 2)) @ coefficients[-4:]
    trough = grid[np.argmin(wave)]
    cycle = np.rint((t-trough)/period).astype(int)
    displacement = (t-trough)/period-cycle
    profile = np.exp(-.5*(displacement/.10)**2)
    sign = np.where(cycle % 2, 1., -1.)
    contrast = np.column_stack((equal, -.5*sign*profile))
    fitted, resid, op = solve(contrast, y, noise)
    even = np.unique(cycle[(cycle % 2 == 0) & (abs(displacement) <= .12)], return_counts=True)[1]
    odd = np.unique(cycle[(cycle % 2 == 1) & (abs(displacement) <= .12)], return_counts=True)[1]
    ranks = np.linalg.matrix_rank(contrast)
    chi_equal, chi_orbit = float(equal_residual@equal_residual), float(orbit_residual@orbit_residual)
    score = chi_orbit - chi_equal + (orbital.shape[1]-equal.shape[1])*np.log(len(y))
    formal = float(np.linalg.norm(op[-1])*np.sqrt(max(1., (resid@resid)/max(1, len(y)-ranks))))
    unique = np.unique(cycle)
    selector = cycle[:, None] == unique
    # Flip whole-cycle residuals together to keep local covariance in the contrast.
    contributions = (op[-1]*resid)@selector
    if len(unique) <= 16:
        flips = np.asarray(list(product((-1., 1.), repeat=len(unique))))
    else:
        flips = np.random.default_rng(820).choice([-1., 1.], size=(16_384, len(unique)))
    error_draws = flips@contributions
    size = np.quantile(error_draws, [.025, .975])
    dropped = []
    for index in unique:
        keep = cycle != index
        if np.linalg.matrix_rank(contrast[keep]) == ranks:
            dropped.append(float(solve(contrast[keep], y[keep], noise[keep])[0][-1]))
    return dict(block=block, visits=len(y), period_hours=period, tested_orbit_hours=2*period,
                span_hours=float(np.ptp(t)), minimum_phase_hours=float(trough),
                sampled_minima_even=int((even >= 2).sum()), sampled_minima_odd=int((odd >= 2).sum()),
                odd_minus_even_depth_pp=float(100*fitted[-1]), scaled_formal_error_pp=100*formal,
                whole_cycle_wild_interval_95_pp=((fitted[-1]+size)*100).tolist(),
                leave_one_cycle_out_range_pp=[100*min(dropped), 100*max(dropped)] if dropped else None,
                cycle_clusters=len(unique), equal_chi2=chi_equal, orbit_chi2=chi_orbit,
                delta_bic_orbit_minus_equal=float(score),
                residual_point_to_point_percent=float(100*scaled_mad(np.diff(equal_residual*noise))/np.sqrt(2)))


def timing(curves, candidate, record):
    index = int(np.flatnonzero(curves.sources == SOURCE)[0])
    t, y, e, indices = relative(curves, index)
    period = candidate['fit']['period_hours']
    sensitivity = {
        row['first_visit']:row['period_hours'] for row in
        read(archived(PRIOR/'stellar_followup_report.json'))['pulsator_separate_epochs']
    }
    native = NativePatch(curves)
    scene = native.source(SOURCE)
    timing_results, rows = [], []
    for block in blocks(t, 6.):
        if len(block) < 30 or np.ptp(t[block]) < 2*period:
            continue
        start = str(curves.visits[indices[block[0]]])
        origin = t[block[0]]
        aperture_result = minima(t[block], y[block], e[block], period, start, origin)
        frames = []
        for j in block:
            measured = native.measure(scene, indices[j])
            if measured is not None and measured['flux'][0] > 0:
                frames.append((j, measured))
        result = dict(first_visit=start, aperture=aperture_result)
        if len(frames) >= 30 and np.ptp(t[[j for j, _ in frames]]) >= 2*period:
            choose = np.array([j for j, _ in frames])
            raw = np.array([m['flux'][0] for _, m in frames])
            error = np.array([m['error'][0] for _, m in frames])
            level = np.median(raw)
            result['native_scene'] = minima(t[choose], raw/level-1., error/level, period, start, origin)
            if start in sensitivity:
                local_period = sensitivity[start]
                result['native_local_period'] = minima(t[choose], raw/level-1., error/level, local_period, start, origin)
            rows.extend(dict(visit=m['visit'], block=start, time_hours=float(t[j]), native_rate=m['flux'][0],
                             native_error=m['error'][0], reduced_chi2=m['reduced_chi2'], dq=m['source_dq'])
                        for j, m in frames)
        timing_results.append(result)
        record('source_820_alternating_minima', 'succeeded', **result)
    csv_output(OUT/'native_light_curve.csv', rows,
               fields=('visit','block','time_hours','native_rate','native_error','reduced_chi2','dq'))
    return timing_results


def aperture_check(record):
    original = Path('/source-prior')
    witness = read(archived(original/'source_820_followup.json'))
    sensitivity = {r['first_visit']: r['period_hours'] for r in
                   read(archived(PRIOR/'stellar_followup_report.json'))['pulsator_separate_epochs']}
    curves = patch_curves()
    patch = NativePatch(curves)
    j = int(np.flatnonzero(curves.sources == SOURCE)[0])
    t, y, e, indices = relative(curves, j)
    distance = np.linalg.norm(patch.xy-patch.xy[SOURCE], axis=1)
    ratio = patch.brightness/patch.brightness[SOURCE]
    nearby = np.flatnonzero((distance > .9) & (distance < 13.) & (ratio >= .008))
    neighbors = sorted(nearby, key=lambda k: -ratio[k])[:8]
    scene = [SOURCE, *neighbors]
    results, output_rows = [], []
    period = witness['photometric_period_hours']
    for block in blocks(t, 6.):
        if len(block) < 30 or np.ptp(t[block]) < 2*period:
            continue
        visit = str(curves.visits[indices[block[0]]])
        origin = t[block[0]]
        local = sensitivity[visit]
        result = dict(first_visit=visit, archived_aperture_local_period=minima(t[block], y[block], e[block],
                                                                              local, visit, origin))
        measured = []
        for k in block:
            index = indices[k]
            path, row = patch.paths[index], patch.rows[index]
            if sha(path) != row['cutout_sha256']:
                raise ValueError('Cached timing cutout failed its checksum')
            frame, wcs, offset = load(path, row, patch.patch)
            positions = np.asarray(wcs.invert(*patch.sky[:, scene], with_bounding_box=False)).T
            if not np.isfinite(positions).all():
                continue
            positions += patch.centers[index, SOURCE] - positions[0] - offset
            try:
                fit = corrected_aperture(frame, positions, patch.model, refit_center=False)
            except (ValueError, np.linalg.LinAlgError):
                continue
            rate = fit['rate'] / patch.factor[index]
            error = fit['formal'] / patch.factor[index]
            if not np.isfinite([rate, error]).all() or rate <= 0 or error <= 0:
                continue
            measured.append((k, rate, error))
            output_rows.append(dict(visit=row['visit'], block=visit, time_hours=float(t[k]), rate=float(rate),
                                    error=float(error), core_inflation=fit['core_inflation'],
                                    reduced_chi2=fit['full_scene_chi2'], neighbors=len(neighbors)))
        if len(measured) >= 30:
            points, flux, err = np.asarray(measured).T
            times = t[points.astype(int)]
            if np.ptp(times) >= 2*period:
                level = float(np.median(flux))
                for name, p in (('neighbor_subtracted_aperture', period), ('neighbor_subtracted_local_period', local)):
                    result[name] = minima(times, flux/level-1., err/level, p, visit, origin)
        record('source_820_aperture_sensitivity', 'succeeded', **result)
        results.append(result)
    csv_output(OUT/'neighbor_subtracted_aperture.csv', output_rows,
               fields=('visit','block','time_hours','rate','error','core_inflation','reduced_chi2','neighbors'))
    path = OUT/'source_820_aperture_sensitivity.json'
    write_json(path, dict(neighbors=[dict(source=int(k), separation_px=float(distance[k]), flux_ratio=float(ratio[k]))
                                    for k in neighbors],
                          fit=results, prior_report_sha256=sha(original/'source_820_followup.json'),
                          audit_code_sha256=sha(Path(__file__))))
    record('source_820_aperture_check_verified', 'succeeded', sha256=sha(path))


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('stage', nargs='?', default='followup', choices=('followup', 'aperture-check'))
    stage = parser.parse_args().stage
    with progress_run(LEDGER, 'roman_lmc_source_820_followup') as record, \
            resource_log(OUT/'resources.csv', working_set_guard=True) as resources:
        if stage == 'aperture-check':
            aperture_check(record)
        else:
            stellar = read(archived(PRIOR/'stellar_search_report.json'))
            candidate = next(r for r in stellar['blind_periodic'] if r['field'] == 'wfi01-cadence' and r['source'] == SOURCE)
            curves = patch_curves()
            with np.load(Path('/previous/wfi01-cadence_pixels.npz')) as raw:
                xy = raw['xy']
                separation = np.linalg.norm(xy-xy[SOURCE], axis=1)
                neighbors = np.flatnonzero((separation > 1.) & (separation <= 10.))
                scene = raw['sky'][:, np.r_[SOURCE, neighbors[:5]]].T
            np.testing.assert_allclose(scene[0], candidate['sky_deg'], atol=1e-9, rtol=0)
            q = q_inventory(scene, record)
            write_json(OUT/'dataset_q_coverage.json', q)
            results = timing(curves, candidate, record)
            path = OUT/'source_820_followup.json'
            write_json(path, dict(source=SOURCE, sky_deg=candidate['sky_deg'],
                                  photometric_period_hours=candidate['fit']['period_hours'], dataset_q=q,
                                  alternating_minima=results, audit_code_sha256=sha(Path(__file__))))
            record('source_820_report_verified', 'succeeded', sha256=sha(path))
        record('resource_monitor', 'succeeded', **resources)
    seal()


if __name__ == '__main__':
    main()
