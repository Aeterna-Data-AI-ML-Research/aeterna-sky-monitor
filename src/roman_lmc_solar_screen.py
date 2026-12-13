"""Offline color–magnitude screen for solar analogues in archived Dataset Q."""
import csv
import json
import re
from dataclasses import dataclass
from pathlib import Path
from urllib.parse import unquote_plus

import asdf
from astropy.coordinates import SkyCoord
from astropy.stats import mad_std, sigma_clipped_stats
from astropy.table import Table
from astropy import units as u
import numpy as np
from scipy.spatial import cKDTree

from expanded_sample import write_json
from progress import progress_run
from real_photometry import resource_log, sources
from roman_dense_cutouts import sha
from roman_lmc_confirmation import archived
from roman_lmc_source_820_q import flux_with_sky_mask
from validate_source import csv_output

BANDS = ('F062', 'F087', 'F106', 'F129', 'F146', 'F158', 'F184', 'F213')
SUN_AB = np.array([4.66, 4.51, 4.51, 4.54, 4.60, 4.62, 4.81, 5.05])
EXTINCTION = np.array([.86, .51, .37, .27, .23, .20, .15, .12])
LMC_DISTANCE_MODULUS = 18.477
AV = np.linspace(0, .60, 61)
OFFSETS = (-.50, .50)
AB_ZERO_MICROJY = 3631e6
PHOTOMETRY_FLOOR = .07
MODEL_FLOOR = .08
OUT = Path('/work/results')
SOLAR_FLUX = AB_ZERO_MICROJY * 10**(-.4 * (
    SUN_AB + LMC_DISTANCE_MODULUS + AV[:, None] * EXTINCTION))


@dataclass
class Exposure:
    path: Path
    receipt: dict
    digest: str
    image: tuple
    origin: np.ndarray
    wcs: object
    xy: np.ndarray
    brightness: np.ndarray

    @property
    def dimensions(self):
        return np.array(self.image[0].shape[::-1])


def load_exposure(path, receipt, digest):
    if sha(path) != digest:
        raise ValueError(f'Cutout changed since verification: {path}')
    with asdf.open(path) as item:
        data, err, dq = (np.array(item[key]) for key in ('data', 'err', 'dq'))
        wcs = item['wcs']
    bad = (dq != 0) | ~np.isfinite(data) | ~np.isfinite(err) | (err <= 0)
    _, background, scatter = sigma_clipped_stats(data, mask=bad)
    frame = (np.where(bad, 0., data - background), err, dq, bad, float(scatter))
    catalog, xy = sources(frame[0], bad, scatter)
    return Exposure(path, receipt, digest, frame, np.asarray(receipt['bounds']),
                    wcs, xy, np.asarray(catalog['flux']))


def inventory():
    path = Path('/sweep/source-820-q/20261212T024718Z')
    receipts = json.loads(archived(path/'cutout_receipts.json').read_text())['attempts']
    yield 'WFI01-820-field', [
        (path/'cutouts'/row['product'], row, row['sha256'])
        for row in receipts if row['status'] == 'verified']
    work = Path('/repo/tmp/roman-lmc-discovery')
    archive = Path('/repo/outputs/roman-lmc-discovery')
    inputs = []
    for directory, name in [('q-1272', 'q_1272_manifest.json'),
                            ('q-1272-retry', 'q_1272_retry_manifest.json')]:
        manifest = json.loads(archived(archive/name).read_text())
        inputs.extend((work/directory/f'{band}.asdf', row, row['cutout_sha256'])
                      for band, row in manifest.items() if row['status'] == 'verified')
    yield 'LMC-1272-field', inputs


def inside(xy, dimensions):
    return np.all((xy >= 12) & (xy < dimensions - 12), axis=1)


def register(frame, sky, tree):
    centers = np.asarray(frame.wcs.invert(*sky.T, with_bounding_box=False)).T - frame.origin
    idx = np.flatnonzero(inside(centers, frame.dimensions))
    distance, matched = tree.query(centers[idx])
    unique = np.bincount(matched, minlength=len(frame.xy))[matched] == 1
    select = (distance < 2.5) & unique
    offsets = frame.xy[matched[select]] - centers[idx[select]]
    if len(offsets) < 8:
        return None
    clean = np.linalg.norm(offsets - np.median(offsets, axis=0), axis=1) < .65
    if clean.sum() < 8:
        return None
    shift = np.median(offsets[clean], axis=0)
    rms = np.sqrt(np.mean(np.sum((offsets[clean] - shift)**2, axis=1)))
    return centers + shift, shift.tolist(), int(clean.sum()), float(rms)


def aperture(frame, tree, center, radius):
    local = frame.xy[tree.query_ball_point(center, 13.)]
    result = flux_with_sky_mask(frame.image, center, radius, local)
    if result is None or result[2] > .001 or not np.isfinite(result[:2]).all():
        return None
    return result[:2]


def growth(frame, tree, separation):
    eligible = np.flatnonzero(inside(frame.xy, frame.dimensions) & (separation > 7.2))
    ordered = eligible[np.argsort(-frame.brightness[eligible])]
    samples = []
    for idx in ordered[:100]:
        center = frame.xy[idx]
        measurements = [aperture(frame, tree, center, radius) for radius in (3., 4., 6.)]
        if any(value is None for value in measurements):
            continue
        (three, _), (four, _), (six, error) = measurements
        if six > 12 * error and .48 < three / six < four / six < 1.05:
            samples.append((three / six, four / six))
    if len(samples) < 4:
        return None
    correction = np.median(samples, axis=0)
    scatter = mad_std(samples, axis=0) / correction
    return correction, scatter, len(samples)


def measure(frame, tree, centers, calibration, valid, measurements, field):
    correction, scatter, _ = calibration
    receipt = frame.receipt
    conversion = receipt['conversion_megajanskys'] * receipt['pixelarea_steradians'] * 1e12
    fractional_error = receipt['conversion_uncertainty'] / receipt['conversion_megajanskys']
    scale = conversion / correction
    system = np.hypot(fractional_error, max(PHOTOMETRY_FLOOR, scatter[0]))
    count = 0
    band = receipt['filter']
    for index in np.flatnonzero(valid & inside(centers, frame.dimensions)):
        center = centers[index]
        distances, nearest = tree.query(center, k=2)
        # Flag close neighbors or ambiguous registration in every individual exposure.
        if ((1.4 < distances[0] < 5.) or distances[1] < 5.
                or (distances[0] <= 1.4 and distances[1] < 8.
                    and frame.brightness[nearest[1]] > frame.brightness[nearest[0]])):
            continue
        three = aperture(frame, tree, center, 3.)
        four = aperture(frame, tree, center, 4.)
        if three is None or four is None:
            continue
        flux3, flux4 = scale * np.array([three[0], four[0]])
        err3, err4 = scale * np.array([three[1], four[1]])
        if abs(flux3 - flux4) > 3 * np.hypot(err3, err4) + .12 * abs(flux3):
            continue
        measurements[index].append(dict(
            field=field, source_id=index + 1, filter=band, product=receipt['product'],
            x_px=float(center[0] + frame.origin[0]), y_px=float(center[1] + frame.origin[1]),
            flux_microjy=float(flux3), formal_error_microjy=float(err3),
            systematic_fraction=float(system), flux_radius4_microjy=float(flux4),
            formal_error_radius4_microjy=float(err4)))
        count += 1
    return count


def combine(rows):
    flux, error = np.full(len(BANDS), np.nan), np.full(len(BANDS), np.nan)
    random_error = np.full(len(BANDS), np.nan)
    duplicates, conflict = 0, False
    for i, band in enumerate(BANDS):
        visits = [item for item in rows if item['filter'] == band]
        if not visits:
            continue
        values = np.array([r['flux_microjy'] for r in visits])
        formal = np.array([r['formal_error_microjy'] for r in visits])
        systematic = np.array([r['systematic_fraction'] for r in visits])
        individual_error = np.hypot(formal, values * systematic)
        weights = individual_error**-2
        flux[i] = weights @ values / weights.sum()
        random_error[i] = np.linalg.norm(weights * formal) / weights.sum()
        error[i] = np.hypot(random_error[i], abs(flux[i]) * max(systematic))
        if len(visits) > 1:
            duplicates += 1
            for j in range(len(visits) - 1):
                diff = abs(values[j] - values[j+1:])
                noise = np.hypot(individual_error[j], individual_error[j+1:])
                conflict |= bool(np.any(diff > 3 * noise))
    return flux, error, random_error, duplicates, conflict


def summarize(flux, error, random_error):
    return {band: dict(flux_microjy=float(f), error_microjy=float(e), formal_snr=float(f/r))
            for band, f, e, r in zip(BANDS, flux, error, random_error, strict=True) if np.isfinite(e)}


def fit(flux, error):
    covered = np.isfinite(error)
    estimate = SOLAR_FLUX[:, covered]
    # Use a fractional model scatter at the observed flux scale, plus measurement noise.
    sigma = np.hypot(error[covered], .4*np.log(10)*MODEL_FLOOR*np.abs(flux[covered]))
    observed = flux[covered] / sigma
    design = estimate / sigma
    scale = (design @ observed) / np.sum(design**2, axis=1)
    scale = np.clip(scale, 10**(-.4 * OFFSETS[1]), 10**(-.4 * OFFSETS[0]))
    squared_residual = np.sum((observed - scale[:, None]*design)**2, axis=1)
    best = np.argmin(squared_residual)
    return (float(AV[best]), float(-2.5*np.log10(scale[best])),
            float(squared_residual[best] / (covered.sum() - 2)))


def screening(field, sky, separation, valid, measurements):
    summary = dict(detected=len(sky), isolated_and_in_reference=int(valid.sum()),
                   four_band_quality=0, brightness_window=0, repeat_disagreements=0,
                   passes_all=0)
    candidates = []
    for i in np.flatnonzero(valid):
        flux, error, random_error, repeat, conflict = combine(measurements[i])
        detected = flux >= 5*random_error
        if detected.sum() < 4 or not detected[0] or not detected[2] or not detected[4:].any():
            continue
        summary['four_band_quality'] += 1
        f106 = -2.5*np.log10(flux[2]/AB_ZERO_MICROJY)
        if not 22.45 <= f106 <= 23.75:
            continue
        summary['brightness_window'] += 1
        if conflict:
            summary['repeat_disagreements'] += 1
            continue
        av, offset, chi2 = fit(flux, error)
        if chi2 > 2.5:
            continue
        m062 = -2.5*np.log10(flux[0] / AB_ZERO_MICROJY)
        color_error = (2.5/np.log(10)) * np.hypot(error[0]/flux[0], error[2]/flux[2])
        red = next(j for j in (4, 5, 6, 7) if detected[j])
        mr = -2.5*np.log10(flux[red] / AB_ZERO_MICROJY)
        candidates.append(dict(
            field=field, source_id=int(i+1), ra_icrs_deg=float(sky[i, 0]),
            dec_icrs_deg=float(sky[i, 1]), detected_bands=int(detected.sum()),
            bands_with_repeat_measurements=repeat, nearest_reference_source_px=float(separation[i]),
            m_f106_ab=float(f106), f062_minus_f106_ab=float(m062-f106),
            f062_minus_f106_uncertainty_mag=float(color_error), red_filter=BANDS[red],
            red_ab_mag=float(mr), fitted_av_mag=av, fitted_luminosity_offset_mag=offset,
            reduced_chi2=chi2, measurements=summarize(flux, error, random_error)))
    summary['passes_all'] = len(candidates)
    return summary, candidates


def search_field(field, paths, record):
    exposures = [load_exposure(*info) for info in paths]
    reference = max((e for e in exposures if e.receipt['filter'] == 'F106'),
                    key=lambda e: np.prod(e.dimensions))
    sky = np.column_stack(reference.wcs(*(reference.xy + reference.origin).T))
    reference_distance = cKDTree(reference.xy).query(reference.xy, k=2)[0][:, 1]
    valid = (reference_distance >= 5.) & inside(reference.xy, reference.dimensions)
    measurements = [[] for _ in reference.xy]
    manifest = []
    for frame in exposures:
        tree = cKDTree(frame.xy)
        separation = tree.query(frame.xy, k=2)[0][:, 1]
        registration = register(frame, sky, tree)
        calibration = growth(frame, tree, separation) if registration is not None else None
        row = dict(field=field, product=frame.receipt['product'], filter=frame.receipt['filter'],
                   path=str(frame.path), sha256=frame.digest, dimensions=frame.dimensions.tolist(),
                   detector_origin_zero_based_xy=frame.origin.tolist())
        if registration is None or calibration is None:
            row.update(status='insufficient_references',
                       reason='registration' if registration is None else 'aperture_growth')
        else:
            centers, shift, matches, rms = registration
            correction, scatter, calibrators = calibration
            count = measure(frame, tree, centers, calibration, valid, measurements, field)
            row.update(status='measured', shift_px=shift, registration_stars=matches,
                       registration_rms_px=rms, growth_stars=calibrators,
                       three_and_four_px_growth=correction.tolist(),
                       three_and_four_px_fractional_scatter=scatter.tolist(), forced=count)
        record('exposure_verification_and_photometry', 'succeeded', exposure=row)
        manifest.append(row)
    bands = {row['filter'] for row in manifest if row['status'] == 'measured'}
    summary, candidates = screening(field, sky, reference_distance, valid, measurements)
    summary.update(reference_product=reference.receipt['product'], cutouts=len(exposures),
                   calibrated_filters=sorted(bands),
                   cutouts_with_photometry=sum(row['status'] == 'measured' for row in manifest))
    record('photometric_selection', 'succeeded', field=field, **summary)
    return summary, candidates, manifest, [row for series in measurements for row in series]


def cached_gaia():
    root = Path('/sweep/source-820-catalogs/20261212T034700Z')
    path = root/'catalog_receipts/gaia_dr3-0.json'
    query = json.loads(archived(path, root/'SHA256SUMS').read_text())
    if query['status'] != 200:
        raise ValueError('Cached Gaia TAP query did not succeed')
    pattern = r"CIRCLE\('ICRS',([-\d.]+),([-\d.]+),([-\d.]+)\)"
    ra, dec, radius_deg = map(float, re.search(pattern, unquote_plus(query['url'])).groups())
    rows = list(csv.DictReader(query['body'].splitlines()))
    yield (path, [ra, dec], radius_deg*3600, [row['source_id'] for row in rows],
           [(float(row['ra']), float(row['dec'])) for row in rows])

    root = Path('/repo/outputs/roman-lmc-discovery')
    for path in sorted((root/'catalogs').glob('*_gaia_dr3_sources.json')):
        query = json.loads(archived(path, root/'SHA256SUMS').read_text())
        for item in query['tables']:
            path_table = archived(path.parent/item['file'], root/'SHA256SUMS')
            table = Table.read(path_table, format='ascii.ecsv')
            yield (path_table, query['cone_deg'], query['radius_arcsec'], table['Source'],
                   np.column_stack((table['RA_ICRS'], table['DE_ICRS'])))


def crossmatch(candidates, record):
    if not candidates:
        record('cached_gaia_review', 'succeeded', inside_search_cone=0, within_half_arcsec=0)
        return
    targets = SkyCoord([row['ra_icrs_deg'] for row in candidates],
                       [row['dec_icrs_deg'] for row in candidates], unit='deg')
    match_radius = .5
    for row in candidates:
        row.update(cached_gaia_status='outside_cached_cones',
                   cached_gaia_source_id=None, cached_gaia_separation_arcsec=None)
    for file, cone, radius, ids, positions in cached_gaia():
        covered = targets.separation(SkyCoord(*cone, unit='deg')).arcsec + match_radius <= radius
        catalog = SkyCoord(np.asarray(positions).reshape(-1, 2), unit='deg')
        for i in np.flatnonzero(covered):
            row = candidates[i]
            if row['cached_gaia_status'] == 'outside_cached_cones':
                row['cached_gaia_status'] = 'no_match_within_0.5_arcsec'
            if len(catalog):
                separation = targets[i].separation(catalog).arcsec
                nearest = np.argmin(separation)
                previous = row['cached_gaia_separation_arcsec']
                if separation[nearest] <= match_radius and (previous is None or separation[nearest] < previous):
                    row.update(cached_gaia_status='positional_match_within_0.5_arcsec',
                               cached_gaia_source_id=str(ids[nearest]),
                               cached_gaia_separation_arcsec=float(separation[nearest]))
        record('verify_cached_gaia_cone', 'succeeded', file=str(file), sha256=sha(file),
               candidates_with_full_search_radius=int(covered.sum()))
    record('cached_gaia_review', 'succeeded',
           inside_search_cone=sum(row['cached_gaia_status'] != 'outside_cached_cones' for row in candidates),
           within_half_arcsec=sum(row['cached_gaia_source_id'] is not None for row in candidates))


def main():
    summary, candidates, manifest, measurements = {}, [], [], []
    with progress_run(OUT/'progress.sqlite3', 'dataset-q-solar-analogue-screen') as record:
        with resource_log(OUT/'resources.csv', working_set_guard=True) as resources:
            for field, inputs in inventory():
                record('read_local_inputs', 'started', field=field, cutouts=len(inputs))
                result, selected, exposures, series = search_field(field, inputs, record)
                summary[field] = result
                candidates.extend(selected)
                manifest.extend(exposures)
                measurements.extend(series)
            crossmatch(candidates, record)
        candidates.sort(key=lambda row: (-row['detected_bands'],
                                         -row['bands_with_repeat_measurements'], row['reduced_chi2']))
        write_json(OUT/'screen.json', dict(
            fields=summary, candidates=candidates, resources=resources,
            screen=dict(bands=BANDS, absolute_solar_ab=SUN_AB.tolist(),
                        relative_extinction=EXTINCTION.tolist(),
                        lmc_distance_modulus_mag=LMC_DISTANCE_MODULUS,
                        av_mag_range=[float(AV[0]), float(AV[-1])],
                        luminosity_offset_mag_range=OFFSETS, photometry_fractional_floor=PHOTOMETRY_FLOOR,
                        approximate_template_floor_mag=MODEL_FLOOR,
                        min_formal_detection_snr=5, min_detected_bands=4, max_reduced_chi2=2.5)))
        write_json(OUT/'inputs.json', manifest)
        csv_output(OUT/'measurements.csv', measurements, fields=[
            'field', 'source_id', 'filter', 'product', 'x_px', 'y_px', 'flux_microjy',
            'formal_error_microjy', 'systematic_fraction', 'flux_radius4_microjy',
            'formal_error_radius4_microjy'])
        fields = ['field', 'source_id', 'ra_icrs_deg', 'dec_icrs_deg', 'detected_bands',
                  'bands_with_repeat_measurements', 'nearest_reference_source_px', 'm_f106_ab',
                  'f062_minus_f106_ab', 'f062_minus_f106_uncertainty_mag', 'red_filter',
                  'red_ab_mag', 'fitted_av_mag', 'fitted_luminosity_offset_mag', 'reduced_chi2',
                  'cached_gaia_status', 'cached_gaia_source_id', 'cached_gaia_separation_arcsec']
        csv_output(OUT/'candidates.csv', [{key: row[key] for key in fields} for row in candidates],
                   fields=fields)
        record('write_reports', 'succeeded', sources=len(candidates), measurements=len(measurements))
    checks = [f'{sha(path)}  {path.name}' for path in sorted(OUT.iterdir()) if path.is_file()]
    (OUT/'SHA256SUMS').write_text('\n'.join(checks) + '\n')
    print(json.dumps(dict(fields=summary, candidate_count=len(candidates))))


if __name__ == '__main__':
    main()
