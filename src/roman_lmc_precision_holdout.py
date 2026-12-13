"""Prospectively qualify a fresh Roman field on disjoint visits."""

import argparse
from concurrent.futures import ThreadPoolExecutor
from contextlib import closing
import hashlib
import os
from pathlib import Path
import shutil
import sqlite3
from tempfile import TemporaryDirectory
import time

import numpy as np
import requests
from scipy.spatial import cKDTree
from scipy.stats import beta

from expanded_sample import write_json
from progress import progress_run
from real_photometry import resource_log
from roman_dense_cutouts import sha
from roman_lmc_17det_acquire import (
    HALF, acquisition_checkpoint, atomic_bytes, batch, header_tree,
    opened_product, qualification_product, require_budget, verified_checkpoint,
)
from roman_lmc_17det_analyze import (
    MIN_CLEAN_VISITS, TOTAL_TRIALS, detector_psfs, measure, periodic_scan, score_star, solution_clock,
)
from roman_lmc_17det_core import MIN_FREE_BYTES, QUAL, verify_visit_groups
from roman_lmc_17det_qualification import qualification_catalog, sky_vectors
from roman_lmc_17det_report import read_json
from roman_lmc_confirmation import dataset_clock
from roman_lmc_detector_holdout import calibrated_multipliers, verify_holdout_freeze
from roman_lmc_discovery_pixels import save_npz
from roman_lmc_followup_scoring import templates
from roman_lmc_microstamps import TransportError
from roman_lmc_microstamps_secondary import centered
from roman_lmc_microstamps_transport import read_stamps
from roman_lmc_night_errors import neighbor_pairs, scaled_mad, segment_levels
from roman_lmc_night_transits import DURATIONS
from roman_lmc_transit_vetting import PhaseEventVetter, corrected_operator, route_with_vetting


WORK = Path('/night')
OUT = Path('/output')
LEDGER = Path('/shared/progress.sqlite3')
SWEEP = Path('/sweep')
VETTING = Path('/vetting')
DET = 'WFI06'
METADATA = Path('/metadata')
MAX_SCATTER = .01
MAX_DEPTH_ERROR = .00127
MIN_QUALIFICATION_PAIRS = 25
QUALIFICATION_CAP = 40
TARGET_CAP = 30
QUALIFICATION_RECIPE_MIN_REFERENCE_VISITS = 48


def require_hash(path, expected):
    if sha(path) != expected:
        raise ValueError(f'Checksum mismatch for {path}')


def sealed_inputs():
    visit_path = SWEEP / 'visit_freeze.json'
    manifest = dict(reversed(row.split('  ', 1)) for row in (SWEEP / 'RUN_SHA256SUMS').read_text().splitlines())
    require_hash(visit_path, manifest[visit_path.name])
    visit_freeze = read_json(visit_path)
    groups = visit_freeze['visits']
    verify_visit_groups(groups)
    require_hash(METADATA / 'visits_M.csv', visit_freeze['official_sha256'])
    lock = VETTING / 'holdout_freeze.json'
    require_hash(lock, '8837cc089e854e7f14656809bd1579d19b371d9e88590f897557d53d498fa8e2')
    freeze = verify_holdout_freeze(lock, 'WFI04', groups['search'])
    if (SWEEP / 'detectors' / DET).exists() or (VETTING / 'detectors' / DET).exists():
        raise ValueError(f'{DET} has already been used in the detector sweep')
    return groups, freeze


def qualification_visits(groups):
    clock = dataset_clock(METADATA)
    rows = sorted(groups['confirmation_late'], key=lambda v: clock[v]['epoch'])
    # Use six consecutive 12-visit intervals spanning the independent late data.
    selected = []
    for block in np.array_split(rows, 6):
        first = min(range(len(block) - 11), key=lambda j: clock[block[j + 11]]['epoch'] - clock[block[j]]['epoch'])
        selected.extend(block[first:first + 12].tolist())
    return selected


def get_header(visit, public_root):
    directory = WORK / 'headers'
    path = directory / f'{visit}.asdf'
    receipt = directory / f'{visit}.json'
    checkpoint = verified_checkpoint(path, receipt, visit)
    if checkpoint is not None:
        return checkpoint
    pinned = f'{public_root}/r{visit}_0001_{DET.lower()}_f146_cal.asdf' if public_root else None
    with requests.Session() as session:
        try:
            _, _, prefix, product = opened_product(session, visit, DET, pinned)
        except (OSError, RuntimeError, TransportError, requests.RequestException):
            if pinned is None:
                raise
            _, _, prefix, product = opened_product(session, visit, DET)
    atomic_bytes(path, prefix)
    checkpoint = acquisition_checkpoint(path, product)
    write_json(receipt, checkpoint)
    return checkpoint


def verified_header_bytes(row):
    path = WORK / 'headers' / row['path']
    payload = path.read_bytes()
    if hashlib.sha256(payload).hexdigest() != row['sha256']:
        raise ValueError(f'Checksum mismatch for {path}')
    return payload


def header_projection(rows, sky):
    results = []
    with ThreadPoolExecutor(max_workers=6) as pool:
        for row, payload in zip(rows, pool.map(verified_header_bytes, rows), strict=True):
            _, wcs, identity = header_tree(payload)
            if identity != (row['visit'], DET, 'F146'):
                raise ValueError(f'Unexpected WCS identity {identity}')
            results.append(np.asarray(wcs.invert(*sky.T, with_bounding_box=False)).T)
    return np.array(results)


def interior(positions):
    return np.isfinite(positions).all(axis=-1) & ((positions >= 650.) & (positions <= 3450.)).all(axis=-1)


def preflight(groups, record):
    time, _ = solution_clock(groups['search'])
    _, periods, _, _ = templates(time)
    coverage = len(periods) / TOTAL_TRIALS
    if coverage < .75:
        raise ValueError(f'Only {coverage:.2%} of search geometry has three events')
    quals = qualification_visits(groups)
    verify_visit_groups(dict(qualification=quals, search=groups['search'], catalog=[QUAL]))
    record('three_event_clock_preflight', 'succeeded', detector=DET, search=len(time),
           qualification=len(quals), covered_grid=len(periods), total_grid=TOTAL_TRIALS)
    (WORK / 'headers').mkdir(exist_ok=True)
    pivot = get_header(QUAL, None)
    public_root = pivot['cloud'].rsplit('/', 1)[0] if '/roman/public/1018/L2/' in pivot['cloud'] else None
    headers = []
    visits = groups['search'] + quals
    with ThreadPoolExecutor(max_workers=6) as pool:
        for i in range(0, len(visits), 32):
            require_budget(WORK, 32 * 384 * 1024)
            headers.extend(batch(pool, lambda v: get_header(v, public_root), visits[i:i + 32]))
            record('calibrated_wcs_headers', 'succeeded', verified=len(headers), expected=len(visits))
    _, wcs, _ = header_tree((WORK / 'headers' / pivot['path']).read_bytes())
    axis = np.linspace(900., 3200., 7)
    grid = np.vstack([a.ravel() for a in np.meshgrid(axis, axis)])
    grid_sky = np.asarray(wcs(*grid)).T
    common = int(interior(header_projection(headers, grid_sky)).all(axis=0).sum())
    if not common:
        raise ValueError('No grid point has common qualification and search footprints')
    write_json(OUT / 'coverage_preflight.json', dict(
        detector=DET, catalog=pivot, search=headers[:len(time)], qualification=headers[len(time):],
        common_grid_points=common, total_grid_points=len(grid_sky), covered_grid=len(periods),
        total_grid=TOTAL_TRIALS, search_span_hours=float(np.ptp(time))))
    record('joint_wcs_coverage_preflight', 'succeeded', detector=DET, common_grid_points=common,
           total_grid_points=len(grid_sky), sha256=sha(OUT / 'coverage_preflight.json'))


def coverage_inputs(groups):
    path = OUT / 'coverage_preflight.json'
    result = read_json(path)
    verify_checkpoint('joint_wcs_coverage_preflight', path)
    for key, visits in (('search', groups['search']), ('qualification', qualification_visits(groups))):
        if [row['visit'] for row in result[key]] != visits:
            raise ValueError(f'Mismatched {key} visit list')
    return result


def verify_checkpoint(stage, path):
    with closing(sqlite3.connect(f'file:{LEDGER}?mode=ro', uri=True)) as db:
        found = db.execute(
            "SELECT count(*) FROM events e JOIN runs r ON e.run_id=r.id "
            "WHERE e.stage=? AND e.status='succeeded' AND r.status='succeeded' "
            "AND json_extract(e.details,'$.sha256')=?",
            (stage, sha(path)),
        ).fetchone()[0]
    if not found:
        raise ValueError(f'No successful {stage} ledger checkpoint for {path}')


def catalog_acquire(groups, freeze, record):
    expected = coverage_inputs(groups)['catalog']
    target, receipt = WORK / 'qualification.asdf', WORK / 'catalog_receipt.json'
    checked = verified_checkpoint(target, receipt, QUAL)
    if checked is None:
        product = qualification_product(DET)
        if product['product'] != expected['product']:
            raise ValueError('MAST did not identify the expected catalog exposure')
        checked = range_catalog(target, expected, record)
        write_json(receipt, checked)
    for key in ('visit', 'product', 'cloud', 'etag', 'bytes'):
        if checked[key] != expected[key]:
            raise ValueError(f'Catalog exposure differs from the preflight in {key}')
    record('independent_catalog_image', 'succeeded', **checked)


def archive_retry(operation, *args):
    for attempt in range(4):
        try:
            return operation(*args)
        except (requests.RequestException, TransportError):
            if attempt == 3:
                raise
            time.sleep(2**attempt)


def range_catalog(target, expected, record):
    """Download the one catalog exposure in independently verified ranges."""
    ranges = WORK / 'catalog_ranges'
    ranges.mkdir(exist_ok=True)
    extent = expected['bytes']
    block = 4 * 1024**2
    offsets = list(range(0, extent, block))
    require_budget(WORK, extent * 2)
    public = expected['cloud'] if '/roman/public/1018/L2/' in expected['cloud'] else None

    def get_range(start):
        path = ranges / f'{start:012d}.part'
        receipt = path.with_suffix('.json')
        size = min(block, extent - start)
        sealed = verified_checkpoint(path, receipt, expected['visit'])
        if sealed is not None:
            if sealed['etag'] != expected['etag'] or path.stat().st_size != size:
                raise ValueError('Cached catalog range identity changed')
            return path
        with requests.Session() as session:
            remote, _, prefix, product = opened_product(session, QUAL, DET, public)
            if prefix != verified_header_bytes(expected) or any(
                    product[k] != expected[k] for k in ('cloud', 'etag', 'bytes', 'product')):
                raise ValueError('Catalog exposure identity changed after preflight')
            payload = remote.read(start, size)
        atomic_bytes(path, payload)
        write_json(receipt, acquisition_checkpoint(path, product))
        return path

    parts = []
    with ThreadPoolExecutor(max_workers=4) as pool:
        for i in range(0, len(offsets), 12):
            parts.extend(batch(pool, lambda start: archive_retry(get_range, start), offsets[i:i + 12]))
            record('catalog_ranges_verified', 'succeeded', ranges=len(parts), total=len(offsets))
    with TemporaryDirectory(dir=WORK) as scratch:
        assembled = Path(scratch) / target.name
        with assembled.open('wb') as stream:
            for part in parts:
                with part.open('rb') as payload:
                    shutil.copyfileobj(payload, stream)
            stream.flush()
            os.fsync(stream.fileno())
        if assembled.stat().st_size != extent:
            raise ValueError('Catalog range assembly has the wrong size')
        assembled.replace(target)
    result = acquisition_checkpoint(target, {k: expected[k] for k in ('visit', 'product', 'cloud', 'bytes', 'etag')})
    write_json(WORK / 'catalog_receipt.json', result)
    shutil.rmtree(ranges)
    return result


def prior_positions():
    folders = [SWEEP / 'detectors' / sca for sca in ('WFI01', 'WFI02', 'WFI03', 'WFI10')]
    folders.extend(VETTING / 'detectors' / sca for sca in ('WFI04', 'WFI05'))
    stars = []
    for folder in folders:
        roster = read_json(folder / 'cohort_freeze.json')
        stars.extend(row['sky_deg'][0] for row in roster['targets'] + roster['psf_stars'])
    return cKDTree(sky_vectors(stars))


def catalog_plan(groups, freeze, record):
    pre = coverage_inputs(groups)
    catalog = verified_checkpoint(WORK / 'qualification.asdf', WORK / 'catalog_receipt.json', QUAL)
    candidates, preferred, reserve = qualification_catalog(WORK / 'qualification.asdf', DET, catalog, record)
    combined = {r['source']: r for r in reserve + preferred + candidates}
    all_stars = list(combined.values())
    if not candidates or not all_stars:
        raise ValueError('Catalog has no usable unsaturated bright stars')
    sky = np.array([row['sky_deg'][0] for row in all_stars])
    chord, _ = prior_positions().query(sky_vectors(sky))
    arcsec = np.degrees(2 * np.arcsin(np.clip(chord / 2, 0, 1))) * 3600
    complete = interior(header_projection(pre['search'] + pre['qualification'], sky)).all(axis=0)
    good = {row['source'] for i, row in enumerate(all_stars) if complete[i] and arcsec[i] > 6.}
    ranked = sorted((r for r in candidates if r['source'] in good),
                    key=lambda row: (row['qualification_error'], row['source']))
    targets = ranked[:QUALIFICATION_CAP]
    if not targets:
        raise ValueError('No bright target qualifies geometrically on both visit sets')
    excluded = {row['source'] for row in targets}
    ymin, ymax = np.quantile([row['xy'][1] for row in targets], [0., 1.])
    available = {row['source']: row for row in reserve + preferred
                 if row['source'] in good and row['source'] not in excluded}
    def order(row):
        y = row['xy'][1]
        return (max(ymin - y, y - ymax, 0.), row.get('qualification_error', 1.), row['source'])

    training = [dict(row, group=i % 2) for i, row in enumerate(sorted(available.values(), key=order)[:12])]
    if len(training) != 12:
        raise ValueError(f'Only {len(training)} disjoint reference stars have full coverage')
    path = OUT / 'qualification_plan.json'
    write_json(path, dict(detector=DET, targets=targets, psf_stars=training, eligible=len(ranked),
                          coverage_sha256=sha(OUT / 'coverage_preflight.json'), catalog_sha256=catalog['sha256'],
                          qualification_rule_source_sha256=sha(Path(__file__)),
                          rules=dict(max_scatter=MAX_SCATTER, max_projected_depth_error=MAX_DEPTH_ERROR,
                                     minimum_pairs=MIN_QUALIFICATION_PAIRS, selected_target_cap=TARGET_CAP,
                                     minimum_reference_visits=QUALIFICATION_RECIPE_MIN_REFERENCE_VISITS)))
    record('qualification_targets_sealed', 'succeeded', eligible=len(ranked), targets=len(targets),
           references=len(training), sha256=sha(path))


def capture(row, stage, sky, indices):
    path = stage / 'packs' / f"{row['visit']}.npz"
    receipt = path.with_suffix('.json')
    checked = verified_checkpoint(path, receipt, row['visit'])
    if checked is not None:
        if any(checked[k] != row[k] for k in ('etag', 'bytes', 'cloud', 'product')):
            raise ValueError(f'Cached pack changed archive identity for {row["visit"]}')
        return checked
    header = verified_header_bytes(row)
    public = row['cloud'] if '/roman/public/1018/L2/' in row['cloud'] else None
    with requests.Session() as session:
        remote, wcs, prefix, product = opened_product(session, row['visit'], DET, public)
        if prefix != header or any(product[k] != row[k] for k in ('etag', 'bytes', 'cloud', 'product')):
            raise ValueError(f'Archive identity changed after WCS preflight at {row["visit"]}')
        scene = np.asarray(wcs.invert(*sky.T, with_bounding_box=False)).T
        if not np.isfinite(scene).all() or not interior(scene[indices]).all():
            raise ValueError(f'Native stamp exceeds the verified footprint at {row["visit"]}')
        origins = np.rint(scene[indices]).astype(int) - HALF
        bounds = [(*origin, *(origin + 2 * HALF + 1)) for origin in origins]
        data = read_stamps(prefix, remote.read, remote.size, bounds, read_ahead=1024**2)
    save_npz(path, origins=origins, projected_scene=scene, **data)
    checked = acquisition_checkpoint(path, dict(product, transferred=remote.transferred))
    write_json(receipt, checked)
    return checked


def acquire_packs(which, roster, rows, record):
    stage = WORK / which
    (stage / 'packs').mkdir(parents=True, exist_ok=True)
    groups = [np.asarray(row['sky_deg']) for row in roster['targets'] + roster['psf_stars']]
    indices = np.r_[0, np.cumsum([len(group) for group in groups])[:-1]]
    sky = np.concatenate(groups)
    packs = []
    with ThreadPoolExecutor(max_workers=6) as pool:
        for i in range(0, len(rows), 16):
            require_budget(WORK, 16 * len(groups) * 33**2 * 12 + 1024**2)
            packs.extend(batch(pool, lambda row: archive_retry(capture, row, stage, sky, indices), rows[i:i + 16]))
            record(f'{which}_native_packs', 'succeeded', verified=len(packs), expected=len(rows),
                   transferred_bytes=sum(row['transferred'] for row in packs), staged_bytes=require_budget(WORK))
    return packs


def qualification_acquire(groups, freeze, record):
    pre = coverage_inputs(groups)
    path = OUT / 'qualification_plan.json'
    verify_checkpoint('qualification_targets_sealed', path)
    roster = read_json(path)
    require_hash(Path(__file__), roster['qualification_rule_source_sha256'])
    require_hash(OUT / 'coverage_preflight.json', roster['coverage_sha256'])
    packs = acquire_packs('qual', roster, pre['qualification'], record)
    write_json(OUT / 'qualification_packs.json', dict(plan_sha256=sha(path), packs=packs))


def measure_packs(which, roster, packs, clock, recipe, record):
    stage = WORK / which
    targets, training = roster['targets'], roster['psf_stars']
    models = detector_psfs(stage, packs, targets + training, training, record, f'{DET}_{which}')
    flux, error, response, saturated, quality = measure(stage, packs, targets, training, models, record)
    corrections, calibration = calibrated_multipliers(
        stage, packs, targets, training, models, response, clock, record, f'{DET}_{which}', recipe)
    write_json(OUT / f'{which}_calibration.json', calibration)
    return flux, error, response, saturated, quality, corrections


def projected_precision(time, segments, flux, error, response, search_template):
    local = segment_levels(flux, segments)
    adjacent = neighbor_pairs(time, segments)
    if (local <= 0).any() or adjacent.sum() < MIN_QUALIFICATION_PAIRS:
        return None
    differences = np.diff(flux / local)[adjacent]
    relative = error / local
    pair_error = np.hypot(relative[:-1], relative[1:])[adjacent]
    scatter = float(scaled_mad(differences) / np.sqrt(2.))
    studentized = float(np.median(relative) * scaled_mad(differences / pair_error))
    if studentized <= 0 or np.median(response) <= 0:
        return None
    projected = float(np.median(studentized / (search_template * np.median(response))))
    return dict(scatter=scatter, projected_depth_error=projected, studentized_error=studentized,
                median_native_response=float(np.median(response)), pairs=int(adjacent.sum()))


def freeze_cohort(groups, freeze, record):
    path = OUT / 'precision_freeze.json'
    if path.exists():
        verify_checkpoint('precision_cohort_frozen', path)
        return
    pre = coverage_inputs(groups)
    plan = OUT / 'qualification_plan.json'
    verify_checkpoint('qualification_targets_sealed', plan)
    roster = read_json(plan)
    require_hash(Path(__file__), roster['qualification_rule_source_sha256'])
    receipts = read_json(OUT / 'qualification_packs.json')
    require_hash(plan, receipts['plan_sha256'])
    packs = receipts['packs']
    if [row['visit'] for row in packs] != [row['visit'] for row in pre['qualification']]:
        raise ValueError('Qualification photometry visit set changed')
    clock = dataset_clock(METADATA)
    qual_t = np.array([clock[row['visit']]['epoch'] / 3600 for row in packs])
    qual_t -= qual_t[0]
    qual_b = np.r_[0, np.cumsum(np.diff(qual_t) > .25)]
    search_t, search_b = solution_clock(groups['search'])
    boxes = templates(search_t)[0]
    search_template = np.linalg.norm(centered(boxes, search_b, np.ones(len(search_t))), axis=0)
    qual_recipe = dict(freeze['calibration'], minimum_reference_visits=QUALIFICATION_RECIPE_MIN_REFERENCE_VISITS)
    flux, error, response, saturated, _, correct = measure_packs(
        'qual', roster, packs, (qual_t, qual_b), qual_recipe, record)
    results, selected = [], []
    for i, star in enumerate(roster['targets']):
        use = np.isfinite(flux[:, i])
        if saturated[:, i].any():
            reason, precision = 'saturation', None
        elif use.sum() < MIN_QUALIFICATION_PAIRS + 1:
            reason, precision = 'insufficient_clean_visits', None
        else:
            values = corrected_operator(flux[use, i], error[use, i], response[use, i],
                                        correct[0, use, i], qual_b[use])
            precision = projected_precision(qual_t[use], qual_b[use], *values, search_template)
            if precision is None:
                reason = 'invalid_or_insufficient_precision_samples'
            elif precision['scatter'] > MAX_SCATTER:
                reason = 'scatter'
            elif precision['projected_depth_error'] > MAX_DEPTH_ERROR:
                reason = 'depth_error'
            elif len(selected) >= TARGET_CAP:
                reason = 'frozen_cap'
            else:
                reason = 'selected'
                selected.append(dict(star, precision=precision))
        results.append(dict(source=star['source'], reason=reason, usable_visits=int(use.sum()), precision=precision))
    write_json(OUT / 'qualification_results.json', results)
    write_json(path, dict(detector=DET, targets=selected, psf_stars=roster['psf_stars'], rules=roster['rules'],
                          qualification_visits=[row['visit'] for row in packs], search_visits=groups['search'],
                          plan_sha256=sha(plan), coverage_sha256=sha(OUT / 'coverage_preflight.json'),
                          qualification_results_sha256=sha(OUT / 'qualification_results.json'),
                          scorer_sha256=sha(VETTING / 'holdout_freeze.json'), code_sha256=sha(Path(__file__))))
    record('precision_cohort_frozen', 'succeeded', selected=len(selected), tested=len(results), sha256=sha(path))


def frozen_roster(groups):
    path = OUT / 'precision_freeze.json'
    verify_checkpoint('precision_cohort_frozen', path)
    roster = read_json(path)
    verify_visit_groups(dict(search=roster['search_visits'], qualification=roster['qualification_visits'], catalog=[QUAL]))
    if roster['search_visits'] != groups['search'] or roster['qualification_visits'] != qualification_visits(groups):
        raise ValueError('Frozen run visit split changed')
    require_hash(Path(__file__), roster['code_sha256'])
    require_hash(OUT / 'coverage_preflight.json', roster['coverage_sha256'])
    require_hash(OUT / 'qualification_results.json', roster['qualification_results_sha256'])
    require_hash(VETTING / 'holdout_freeze.json', roster['scorer_sha256'])
    return roster


def search_acquire(groups, freeze, record):
    roster = frozen_roster(groups)
    pre = coverage_inputs(groups)
    packs = acquire_packs('search', roster, pre['search'], record) if roster['targets'] else []
    write_json(OUT / 'search_packs.json', dict(freeze_sha256=sha(OUT / 'precision_freeze.json'), packs=packs))


def score(groups, freeze, record):
    roster = frozen_roster(groups)
    receipts = read_json(OUT / 'search_packs.json')
    require_hash(OUT / 'precision_freeze.json', receipts['freeze_sha256'])
    targets = roster['targets']
    packs = receipts['packs']
    trial_dir = OUT / 'trials'
    trial_dir.mkdir(exist_ok=True)
    rows = []
    if targets:
        if [row['visit'] for row in packs] != groups['search']:
            raise ValueError('Search products do not match the frozen roster')
        clock = t, b = solution_clock(groups['search'])
        flux, err, response, sat, quality, correct = measure_packs(
            'search', roster, packs, clock, freeze['calibration'], record)
        for i, target in enumerate(targets):
            source = target['source']
            use = np.isfinite(flux[:, i])
            detail = dict(source=source, sky_deg=target['sky_deg'][0], qualification=target['precision'],
                          usable_visits=int(use.sum()), total_trials=TOTAL_TRIALS)
            if sat[:, i].any() or use.sum() < MIN_CLEAN_VISITS or not len(templates(t[use])[1]):
                rows.append(dict(detail, status='insufficient_search_quality'))
                continue
            native = (flux[use, i], err[use, i], response[use, i])
            primary, alternate = [corrected_operator(*native, c[use, i], b[use]) for c in correct]
            vetter = PhaseEventVetter(t[use], b[use], *alternate, freeze['settings'])
            path = trial_dir / f'{source}.npz'
            result, (signal, noise) = score_star(t[use], b[use], *primary, freeze['thresholds'], path, extra_vet=vetter)
            route = route_with_vetting(result, periodic_scan(t[use], b[use], signal, noise), freeze['thresholds'])
            rows.append(dict(detail | result | route, status='scored'))
            record('frozen_star_scored', 'succeeded', source=source, recovered=result['covered_recovered'],
                   covered=result['covered'], alert=result['vetted_alert'], sha256=sha(path))
        save_npz(OUT / 'search_photometry.npz', time=t, segments=b, flux=flux, error=err, response=response,
                 saturation=sat, quality=quality, multipliers=correct,
                 sources=np.array([row['source'] for row in targets]))
    write_json(OUT / 'candidate_dispositions.json', rows)
    used = [row for row in rows if row['status'] == 'scored']
    alert_count = sum(row['vetted_alert'] for row in used)
    metrics = dict(selected=len(targets), scored=len(used), quality_rejected=len(targets) - len(used),
                   recovered=sum(row['covered_recovered'] for row in used), covered=sum(row['covered'] for row in used),
                   raw_alerts=sum(row['raw_alert'] for row in used), vetted_alerts=alert_count,
                   exact_recovered=sum(row['exact_recovered'] for row in used), all_trials=TOTAL_TRIALS * len(targets),
                   upper_alert_rate_95=(float(beta.ppf(.95, alert_count + 1, len(used) - alert_count))
                                        if alert_count < len(used) else (1. if used else None)))
    by_duration = {}
    for duration in DURATIONS:
        covered, recovered = 0, 0
        for row in used:
            with np.load(trial_dir / f"{row['source']}.npz") as trials:
                eligible = trials['durations_hours'] == duration
                covered += int(eligible.sum())
                recovered += int(trials['recovered'][eligible].sum())
        by_duration[str(int(duration * 60))] = dict(
            covered=covered, recovered=recovered, all_trials=metrics['all_trials'] // len(DURATIONS))
    write_json(OUT / 'precision_holdout_report.json', dict(
        detector=DET, **metrics, duration_minutes=by_duration, freeze_sha256=receipts['freeze_sha256']))
    record('precision_holdout_result', 'succeeded', **metrics)


def seal():
    with TemporaryDirectory(dir=OUT) as directory:
        staging = Path(directory)
        with closing(sqlite3.connect(LEDGER)) as source, closing(sqlite3.connect(staging / 'progress.sqlite3')) as target:
            source.backup(target)
            if target.execute('PRAGMA integrity_check').fetchall() != [('ok',)]:
                raise ValueError('Precision holdout ledger failed integrity check')
        (staging / 'progress.sqlite3').replace(OUT / 'progress.sqlite3')
        paths = sorted(path for path in OUT.rglob('*') if path.is_file() and
                       staging not in path.parents and path.name != 'SHA256SUMS')
        manifest = staging / 'SHA256SUMS'
        manifest.write_text(''.join(f'{sha(path)}  {path.relative_to(OUT)}\n' for path in paths))
        manifest.replace(OUT / 'SHA256SUMS')


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('stage', choices=STAGES)
    stage = parser.parse_args().stage
    with progress_run(LEDGER, f'roman_precision_holdout_{stage}_{DET}') as record, \
            resource_log(OUT / f'{stage}_resources.csv', working_set_guard=True) as resources:
        if shutil.disk_usage(WORK).free < MIN_FREE_BYTES:
            raise ValueError('Roman staging needs at least 5 GiB free')
        groups, freeze = sealed_inputs()
        STAGES[stage](groups, freeze, record)
        record('resource_monitor', 'succeeded', **resources)
    if stage == 'score':
        seal()


STAGES = dict(headers=lambda groups, freeze, record: preflight(groups, record),
              **{'catalog-acquire': catalog_acquire, 'catalog-plan': catalog_plan,
                 'qualify-acquire': qualification_acquire, 'freeze': freeze_cohort,
                 'search-acquire': search_acquire, 'score': score})

if __name__ == '__main__':
    main()
