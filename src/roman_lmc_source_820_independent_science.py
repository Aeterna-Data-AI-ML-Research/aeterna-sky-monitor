"""Native-pixel photometry and period comparisons for the sealed source-820 cohort."""

from collections import Counter
import io
from pathlib import Path
import warnings

from astropy.stats import sigma_clipped_stats
from astropy.time import Time
import asdf
import numpy as np
from scipy.spatial import cKDTree

from expanded_sample import write_json
from real_photometry import align, sources
from roman_dense_cutouts import sha
from roman_lmc_discovery_publish import copy_verified
from roman_lmc_night_errors import scaled_mad
from roman_lmc_source_820 import columns, minima, solve
from roman_lmc_source_820_independent import (
    MAX_VISITS, OUT, PERIOD, SOURCE, WORK, coverage_stats, official_time, read_plan, sealed_stage, time_groups,
)
from roman_lmc_source_820_q import flux_with_sky_mask, scene_coordinates
from validate_source import csv_output

RADIUS = (3., 2.5, 3.5)
LOCAL_PERIOD_RANGE = (1.50, 1.68)
MAX_REFERENCES = 42
MIN_REFERENCES = 5


def local_catalog(sky):
    scene, neighbors = scene_coordinates(sky)
    patch = Path('/previous/wfi01-cadence_pixels.npz')
    with np.load(patch) as catalog:
        distance = np.linalg.norm(catalog['xy']-catalog['xy'][SOURCE], axis=1)
        bright, ratio, saturated = (catalog[k] for k in ('brightness', 'ratio', 'saturated'))
        usable_geometry = (distance > 15.) & (distance < 58.) & np.isfinite(bright) & (bright > 0) & np.isfinite(ratio)
        eligible = np.flatnonzero(usable_geometry & (ratio < .45) & ~saturated)
        strict_count = len(eligible)
        # A tiny stamp can have no completely isolated sources. Keep controls
        # spatially separate from the target and rank by old-image flux and
        # contamination. Current-visit aperture masks and coverage still apply.
        if strict_count < MIN_REFERENCES:
            eligible = np.flatnonzero(usable_geometry)
        score = bright[eligible]/(1.+np.maximum(ratio[eligible], 0.))
        order = np.lexsort((-score, saturated[eligible]))
        ranking = eligible[order][:MAX_REFERENCES]
        reference_sky = catalog['sky'][:, ranking].T
    return np.vstack((scene, reference_sky)), np.array([SOURCE, *neighbors, *ranking]), len(scene), strict_count


def sample_stamp(path, row, sky, science_count):
    with asdf.open(path, lazy_load=True) as item:
        image, error, dq = (np.asarray(item[key]) for key in ('data', 'err', 'dq'))
        points = np.asarray(item['wcs'].invert(*sky.T, with_bounding_box=False)).T-row['bounds']
    values = np.full((len(RADIUS), len(points), 2), np.nan)
    delta = np.zeros(2)
    registered = 0
    mask = (dq != 0) | ~np.isfinite(image) | ~np.isfinite(error) | (error <= 0)
    _, background, scatter = sigma_clipped_stats(image, mask=mask)
    image = np.where(mask, 0., image-background)
    frame = image, error, dq, mask, float(scatter)
    dims = np.array(image.shape[::-1])
    xy = np.empty((0, 2))
    try:
        catalog, xy = sources(image, mask, scatter)
        reference = points[science_count:]
        inside = ((reference > 5.) & (reference < dims-5.)).all(axis=1)
        delta, registered, _ = align(reference[inside], catalog, xy)
    except ValueError:
        # Native WCS geometry is the predeclared fallback. Keep the method in
        # the exposure record and compare it separately if enough frames use it.
        pass
    centers = points+delta
    known = np.vstack((xy, centers[np.isfinite(centers).all(axis=1)]))
    tree = cKDTree(known)
    target_mask = [None]*len(RADIUS)
    for j, center in enumerate(centers):
        if not ((center >= 11.) & (center < dims-11.)).all():
            continue
        close = known[tree.query_ball_point(center, 13.)]
        for k, radius in enumerate(RADIUS):
            measured = flux_with_sky_mask(frame, center, radius, close)
            if measured is None:
                continue
            rate, sigma, masked_area = measured
            if rate > 0 and sigma > 0 and rate/sigma >= 8. and masked_area <= .02:
                values[k, j] = (rate, sigma)
            if j == 0:
                target_mask[k] = masked_area
    diagnostics = dict(registration_stars=registered, dx_px=float(delta[0]), dy_px=float(delta[1]),
                       target_x_px=float(centers[0,0]+row['bounds'][0]),
                       target_y_px=float(centers[0,1]+row['bounds'][1]), target_masked_area=target_mask)
    return values, diagnostics


def normalize(raw, count, detectors):
    # Each star keeps its own normalization by detector. Comparison stars
    # are chosen using the discovery catalogue and only their own quality.
    scaled = np.full_like(raw, np.nan)
    uncorrected = np.full_like(raw, np.nan)
    references = {}
    comparison_counts = np.zeros(len(raw), dtype=int)
    reference_scale = np.full(len(raw), np.nan)
    for detector in np.unique(detectors):
        in_detector = detectors == detector
        local = raw[in_detector]
        rate = local[:, :, 0]
        eligible = np.count_nonzero(np.isfinite(rate[:, count:]), axis=0) >= max(12, len(local)//2)
        ref = np.flatnonzero(eligible)+count
        references[detector] = ref.tolist()
        with warnings.catch_warnings():
            warnings.filterwarnings('ignore', 'All-NaN slice encountered', RuntimeWarning)
            center = np.nanmedian(rate, axis=0)
            relative = local/center[None, :, None]
            if len(ref):
                reference_scale[in_detector] = np.nanmedian(relative[:, ref, 0], axis=1)
        found = np.isfinite(relative[:, ref, 0]).sum(axis=1)
        uncorrected[in_detector] = relative
        comparison_counts[in_detector] = found
        gain = np.where(found >= MIN_REFERENCES, reference_scale[in_detector], np.nan)
        scaled[in_detector] = relative/gain[:, None, None]
    return scaled, uncorrected, comparison_counts, references, reference_scale


def usable_mask(values):
    return np.isfinite(values).all(axis=1) & (values[:, 1] > 0)


def paired_correlation(first, second):
    paired = np.isfinite(first) & np.isfinite(second)
    if paired.sum() < 12 or min(np.std(first[paired]), np.std(second[paired])) == 0:
        return None
    return float(np.corrcoef(first[paired], second[paired])[0, 1])


def series_noise(t, y, e):
    dt = np.diff(t)
    nearby = dt <= min(.5, 2*np.median(dt))
    ptp = scaled_mad(np.diff(y)[nearby])/np.sqrt(2) if nearby.any() else 0.
    return np.maximum(e, max(.001, float(ptp)))


def period_fit(t, y, e, *, scan=False, shuffle=False):
    t = t-t[0]
    groups = time_groups(t)
    which = np.zeros(len(t), dtype=int)
    for j, group in enumerate(groups):
        which[group] = j
    offset = (which[:, None] == np.arange(len(groups))).astype(float)
    noise = series_noise(t, y, e)
    _, null_resid, _ = solve(offset, y, noise)
    null_chi = float(null_resid@null_resid)

    def model(period):
        design = np.column_stack((offset, columns(t, period, (1, 2))))
        beta, resid, operator = solve(design, y, noise)
        return design, beta, resid, operator

    design, beta, residual, op = model(PERIOD)
    chi = float(residual@residual)
    peak = float(np.hypot(*beta[-4:-2]))
    gradient = beta[-4:-2]/max(peak, 1e-15)
    formal = np.linalg.norm(gradient@op[-4:-2])*np.sqrt(max(1., chi/max(1, len(y)-design.shape[1])))
    result = dict(visits=len(t), span_hours=float(np.ptp(t)), photometric_cycles=float(np.ptp(t)/PERIOD),
                  period_hours=PERIOD, semiamplitude_percent=100*peak, scaled_formal_error_pp=float(100*formal),
                  delta_bic_flat_minus_period=float(null_chi-chi-4*np.log(len(y))),
                  residual_rms_pp=float(100*np.sqrt(np.mean((residual*noise)**2))), time_group_count=len(groups))
    if scan:
        periods = np.linspace(*LOCAL_PERIOD_RANGE, 241)
        scores = [float((r := model(period)[2])@r) for period in periods]
        j = int(np.argmin(scores))
        result.update(lobe_best_period_hours=float(periods[j]), lobe_hits_boundary=j in (0, len(periods)-1),
                      lobe_delta_chi2_from_fixed=float(chi-scores[j]))
    if shuffle:
        # Sign-flip contiguous segments of null residuals in 25-minute bins.
        # This assesses repeatability against short-range noise at the one locked frequency.
        cluster = np.unique(np.c_[which, np.floor(t/(25/60)).astype(int)], axis=0, return_inverse=True)[1]
        design_w = design/noise[:, None]
        null_w = offset/noise[:, None]
        harmonic_w = design_w[:, -4:]-null_w@(np.linalg.pinv(null_w)@design_w[:, -4:])
        basis, _ = np.linalg.qr(harmonic_w)
        draws = np.random.default_rng(SOURCE).choice([-1., 1.], size=(8192, cluster.max()+1))
        beat = np.sum(((draws[:, cluster]*null_resid)@basis)**2, axis=1) >= null_chi-chi
        result.update(null_sign_flip_p=float((1+beat.sum())/(1+len(beat))), null_blocks=int(cluster.max()+1))
    return result


def test_variant(times, values, name, *, detailed=False):
    good = usable_mask(values)
    t, (rate, sigma) = times[good], values[good].T
    observed = coverage_stats(t)
    result = dict(method=name, coverage=observed)
    if len(t) < 24 or np.ptp(t) < 2*PERIOD or observed['double_period_phase_bins_worst_origin'] < 8:
        return dict(result, status='insufficient_usable_samples')
    y = rate-1.
    fitted = period_fit(t, y, sigma, scan=detailed, shuffle=detailed)
    result.update(status='measured', fixed_period=fitted)
    if detailed:
        noise = series_noise(t, y, sigma)
        result['alternating_minima'] = minima(t, y, noise, PERIOD, name, t[0])
        local = fitted['lobe_best_period_hours']
        result['alternating_minima_local_period'] = minima(t, y, noise, local, name, t[0])
        segments = []
        for group in time_groups(t):
            if len(group) >= 15 and np.ptp(t[group]) >= 2*PERIOD:
                segments.append(dict(first_hour=float(t[group[0]]-t[0]),
                                     **period_fit(t[group], y[group], sigma[group], scan=True)))
        result['separated_time_groups'] = segments
        for half, use in zip(('first_half', 'second_half'), (t < np.median(t), t >= np.median(t)), strict=True):
            if use.sum() >= 15 and np.ptp(t[use]) >= 2*PERIOD:
                result[half] = period_fit(t[use], y[use], sigma[use])
    return result


def calibrated_midpoint(row):
    header = WORK/'headers'/row['product']
    if (sha(header) != row['header_sha256']
            or copy_verified(header, OUT/'headers'/header.name) != row['header_sha256']):
        raise ValueError('Calibrated timing header failed checksum verification')
    with asdf.open(io.BytesIO(header.read_bytes()), lazy_load=True) as item:
        exposure = item['roman']['meta']['exposure']
        start = Time(exposure['start_time']).utc
        end = Time(exposure['end_time']).utc
    if not 0 < (end-start).sec < 120 or abs(start.unix/3600-official_time(row)) > 2/60:
        raise ValueError(f'Calibrated exposure times disagree with visit {row["visit"]}')
    return start+(end-start)/2


def measure(record):
    plan, coverage_hash = read_plan()
    cutouts, pixel_hash = sealed_stage('cutout_receipts.json', 'source_820_independent_cutouts_sealed')
    if cutouts['coverage_sha256'] != coverage_hash:
        raise ValueError('Photometry receipt list does not bind to the verified WCS plan')
    expected = {row['product']:row['header_sha256'] for row in plan['selected']}
    rows = sorted((row for row in cutouts['attempts'] if row['status']=='verified'), key=official_time)
    if not rows or len(rows) > MAX_VISITS or any(expected[row['product']] != row['header_sha256'] for row in rows):
        raise ValueError('No bounded set of received pixels matches the independent coverage plan')
    first_report = OUT/'independent_period_report.json'
    saved_first = OUT/'initial_reference_attempt'
    if first_report.is_file() and not saved_first.is_dir():
        saved_first.mkdir()
        for name in ('independent_period_report.json', 'independent_light_curves.csv'):
            copy_verified(OUT/name, saved_first/name)
    positions, ids, scene_count, strict_count = local_catalog(np.array(plan['sky_deg']))
    record('source_820_independent_reference_selection', 'succeeded', strict_isolated=strict_count,
           selected=len(ids)-scene_count)
    data, diagnostics = [], []
    (OUT/'cutouts').mkdir(exist_ok=True)
    for index, row in enumerate(rows, start=1):
        path = WORK/'cutouts'/row['product']
        if sha(path) != row['sha256'] or copy_verified(path, OUT/'cutouts'/path.name) != row['sha256']:
            raise ValueError('Offline archive pixels failed cutout checksum verification')
        values, details = sample_stamp(path, row, positions, scene_count)
        data.append(values)
        diagnostics.append(details)
        if index%20 == 0 or index==len(rows):
            record('source_820_independent_native_photometry', 'succeeded', complete=index, total=len(rows))
    (OUT/'headers').mkdir(exist_ok=True)
    midpoints = [calibrated_midpoint(row) for row in rows]
    times = np.array([t.unix/3600 for t in midpoints])
    if np.any(np.diff(times) <= 0):
        raise ValueError('Calibrated exposure midpoints must be in chronological order')
    detectors = np.array([row['detector'] for row in rows])
    r3, r25, r35 = np.moveaxis(data, 1, 0)
    corrected, raw, counts, refs, gain = normalize(r3, scene_count, detectors)
    primary = test_variant(times, corrected[:, 0], 'weighted_3px_differential', detailed=True)
    variants = [test_variant(times, raw[:, 0], 'weighted_3px_raw', detailed=True)]
    for radius, raw_values in zip(RADIUS[1:], (r25, r35), strict=True):
        scaled, uncorrected, *_ = normalize(raw_values, scene_count, detectors)
        variants.extend((test_variant(times, scaled[:, 0], f'weighted_{radius:g}px'),
                         test_variant(times, uncorrected[:, 0], f'weighted_{radius:g}px_raw')))
    controls = {}
    for index, source in enumerate(ids[1:], start=1):
        result = test_variant(times, corrected[:, index], 'weighted_3px_differential')
        result['same_visit_target_flux_r'] = paired_correlation(corrected[:, 0, 0], corrected[:, index, 0])
        controls[str(source)] = result
    trials = []
    for j, row in enumerate(rows):
        for k, source in enumerate(ids):
            r, e = corrected[j, k]
            if k > 0 and not np.isfinite(r):
                continue
            trials.append(dict(visit=row['visit'], detector=row['detector'], utc=row['utc'], mid_mjd=float(midpoints[j].mjd),
                               elapsed_hours=float(times[j]-times[0]), source=int(source),
                               role='target' if k == 0 else 'neighbor' if k < scene_count else 'comparison',
                               rate=r3[j,k,0], error=r3[j,k,1], relative_flux=r, relative_error=e,
                               raw_relative_flux=raw[j,k,0], comparison_stars=int(counts[j]), gain=gain[j],
                               **diagnostics[j]))
    csv_output(OUT/'independent_light_curves.csv', trials, fields=list(trials[0]))
    report = OUT/'independent_period_report.json'
    write_json(report, dict(source=SOURCE, sky_deg=plan['sky_deg'], selected=plan['selected_stats'],
                           acquisitions=dict(Counter(row['status'] for row in cutouts['attempts'])),
                           primary=primary, sensitivity=variants,
                           neighbors={str(source): controls[str(source)] for source in ids[1:scene_count]},
                           comparisons={str(source): controls[str(source)] for source in ids[scene_count:]},
                           reference_ids={key:ids[indices].tolist() for key, indices in refs.items()},
                           strict_isolated_reference_candidates=strict_count,
                           locally_registered_visits=sum(d['registration_stars'] > 0 for d in diagnostics),
                           calibrated_midpoints=len(midpoints),
                           coverage_sha256=coverage_hash, cutout_receipts_sha256=pixel_hash,
                           science_code_sha256=sha(Path(__file__))))
    record('source_820_independent_result', 'succeeded', sha256=sha(report, retries=5), primary=primary,
           sensitivity=variants)
