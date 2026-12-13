"""Independently test the two frozen source-820 periods on unused Dataset M visits."""

import argparse
from collections import Counter
from concurrent.futures import ThreadPoolExecutor
from contextlib import closing
import csv
from datetime import datetime
import io
from pathlib import Path
import shutil
import sqlite3
import time

import asdf
import numpy as np
import requests

from expanded_sample import write_json
from kepler_overlap_cutouts import apertures, nominal_margins
from progress import progress_run
from real_photometry import resource_log
from roman_dense_cutouts import durable_asdf, sha
from roman_lmc_17det_acquire import opened_product
from roman_lmc_17det_report import read_json
from roman_lmc_confirmation import archived
from roman_lmc_microstamps import TransportError, atomic_bytes, header_tree, transport_failure
from roman_lmc_microstamps_transport import read_stamps
from roman_lmc_source_820_q import seal_results

OUT, WORK, PRIOR, BASE = map(Path, ('/output', '/night', '/source-820', '/baseline'))
LEDGER = Path('/shared/progress.sqlite3')
VISITS, SIAF, USED = map(Path, ('/metadata/visits_M.csv', '/siaf.xml', '/used.json'))
SOURCE = 820
HALF_WIDTH = 68
PERIOD = 1.5909585440661265
GAP_HOURS = .5
MAX_VISITS = 156
MIN_CADENCE_HOURS = 5/60
MIN_ORBITS = 3
ATTEMPT_ERRORS = (OSError, TransportError, RuntimeError, requests.RequestException)


def official_time(row):
    return datetime.fromisoformat(row['utc']).timestamp()/3600


def time_groups(times):
    return np.split(np.arange(len(times)), np.flatnonzero(np.diff(times) > GAP_HOURS)+1)


def coverage_stats(times):
    times = np.array(times)
    if not len(times):
        return dict(visits=0, hours=0., longest_group_hours=0., group_hours=[], orbital_cycles_in_groups=0.,
                    orbital_cycles_elapsed=0., double_period_phase_bins_worst_origin=0)
    durations = [float(np.ptp(times[group])) for group in time_groups(times)]
    ratios = times/(2*PERIOD)
    bins = min(len(np.unique(np.floor((ratios+offset)%1.*12))) for offset in np.arange(12)/144)
    return dict(visits=len(times), hours=float(np.ptp(times)), longest_group_hours=max(durations),
                group_hours=durations, orbital_cycles_in_groups=sum(durations)/(2*PERIOD),
                orbital_cycles_elapsed=float(np.ptp(times)/(2*PERIOD)), double_period_phase_bins_worst_origin=bins)


def candidate_products(unused, sky, cached):
    detectors = apertures(SIAF)
    scale = 3600*np.array([np.cos(np.deg2rad(sky[1])), 1.])
    for row in unused:
        visit = row['visit_id']
        margins = nominal_margins(row, detectors, np.zeros((1, 2)), sky_origin=sky, sky_scale=scale)[:, 0]
        for detector, margin in zip(detectors, margins, strict=True):
            if margin >= -15. or (detector == 'WFI01' and visit in cached):
                yield dict(visit=visit, detector=detector, utc=row['start_utc'], nominal_margin_arcsec=float(margin),
                           product=f'r{visit}_0001_{detector.lower()}_f146_cal.asdf')


def verified_header(row, sky, cache, cache_dir):
    destination = WORK/'headers'/row['product']
    marker = destination.with_suffix('.json')
    if marker.is_file():
        saved = read_json(marker)
        if sha(destination) != saved['header_sha256']:
            raise ValueError('Resumed WCS checkpoint failed checksum verification')
        return saved
    visit, detector = row['visit'], row['detector']
    identity = cache.get(visit) if detector == 'WFI01' else None
    if identity is not None:
        header = cache_dir/'headers'/identity['path']
        if sha(header) != identity['sha256']:
            raise ValueError(f'Sealed WCS header changed for {visit}')
        prefix, wcs, actual = header_tree(header.read_bytes())
        transferred = 0
    else:
        for delay in (0, 1, 3):
            if delay:
                time.sleep(delay)
            try:
                with requests.Session() as session:
                    cloud = f'stpubdata.s3.us-east-1.amazonaws.com/roman/public/1018/L2/{row["product"]}'
                    try:
                        remote, wcs, prefix, identity = opened_product(session, visit, detector, pinned_cloud=cloud)
                    except ATTEMPT_ERRORS:
                        remote, wcs, prefix, identity = opened_product(session, visit, detector)
                    transferred = remote.transferred
                actual = (visit, detector, 'F146')
                break
            except ATTEMPT_ERRORS as error:
                failure = transport_failure(error)
        else:
            return dict(row, status='header_unavailable', error=failure)
    if actual != (visit, detector, 'F146') or identity['product'] != row['product']:
        raise ValueError('Calibrated WCS observation differs from official visit and detector')
    x, y = np.asarray(wcs.invert(*sky, with_bounding_box=False))
    margin = float(min(x, y, 4087-x, 4087-y)) if np.isfinite([x, y]).all() else None
    atomic_bytes(destination, prefix)
    result = dict(row, cloud=identity['cloud'], bytes=identity['bytes'], etag=identity['etag'],
                  header_sha256=sha(destination, retries=5), header_transport_bytes=transferred,
                  target_pixel=[float(x), float(y)] if margin is not None else None, margin_px=margin,
                  status='verified_overlap' if margin is not None and margin >= HALF_WIDTH+5 else 'outside_or_edge')
    write_json(marker, result)
    return result


def select_visits(rows):
    best_by_visit = {}
    for row in sorted(rows, key=lambda r: (r['detector'] != 'WFI01', -r['margin_px'])):
        best_by_visit.setdefault(row['visit'], row)
    ordered = sorted(best_by_visit.values(), key=official_time)
    times = np.array([official_time(row) for row in ordered])
    groups = time_groups(times) if len(times) else []
    # Ignore short isolated fragments. Select only one detector within each run
    # and use a minimum cadence so dense archives do not dominate the budget.
    long_groups = [group for group in groups if np.ptp(times[group]) >= PERIOD]
    cadence = max(MIN_CADENCE_HOURS, sum(np.ptp(times[g]) for g in long_groups)/max(1, MAX_VISITS-2*len(long_groups)))
    picked = []
    for group in long_groups:
        counts = Counter(ordered[k]['detector'] for k in group)
        detector = max(counts, key=lambda key: (counts[key], key == 'WFI01'))
        last = -np.inf
        for k in group:
            if ordered[k]['detector'] == detector and times[k]-last >= cadence:
                picked.append(ordered[k])
                last = times[k]
        final = group[-1]
        if ordered[final]['detector'] == detector and times[final]-last > cadence/2:
            picked.append(ordered[final])
    if len(picked) > MAX_VISITS:
        raise ValueError('Thinned source window exceeded the authorized cutout budget')
    return ordered, picked


def coverage(record):
    extraction = read_json(archived(Path('/evidence/wfi01-cadence_extraction.json')))
    freeze = read_json(archived(BASE/'visit_freeze.json', BASE/'RUN_SHA256SUMS'))
    if sha(USED) != extraction['manifest_sha256'] or sha(VISITS) != freeze['official_sha256']:
        raise ValueError('Discovery exclusion list or official Dataset M visit list changed')
    used = {row['visit'] for row in read_json(USED)['requested'] if row['dataset']=='M'}
    source = read_json(archived(PRIOR/'source_820_followup.json'))
    sky = source['sky_deg']
    with VISITS.open(encoding='utf-8-sig', newline='') as stream:
        official = [row for row in csv.DictReader(stream) if row['exposure_type']=='WFI_IMAGE'
                    and row['filters']=='F146×1' and row['visit_id'].startswith('01018')]
    unused = [row for row in official if row['visit_id'] not in used]
    cache_dir = BASE/'detectors/WFI01'
    cache = {row['visit']:row for row in read_json(archived(
        cache_dir/'qualification_receipts.json', BASE/'RUN_SHA256SUMS'))['headers']}
    (WORK/'headers').mkdir(exist_ok=True)
    candidates = list(candidate_products(unused, sky, cache))
    print(f'Checking {len(candidates)} calibrated headers across {len(unused)} unused visits', flush=True)
    checked = []
    with ThreadPoolExecutor(max_workers=6) as pool:
        for row in pool.map(lambda candidate: verified_header(candidate, sky, cache, cache_dir), candidates):
            checked.append(row)
            if len(checked)%50 == 0 or len(checked)==len(candidates):
                record('source_820_independent_wcs', 'succeeded', complete=len(checked), total=len(candidates),
                       status_counts=dict(Counter(item['status'] for item in checked)))
    verified, selected = select_visits([row for row in checked if row['status']=='verified_overlap'])
    selected_stats = coverage_stats([official_time(row) for row in selected])
    ready = selected_stats['orbital_cycles_in_groups'] >= MIN_ORBITS and (
        selected_stats['double_period_phase_bins_worst_origin'] >= 11)
    path = OUT/'coverage.json'
    write_json(path, dict(source=SOURCE, sky_deg=sky, official_visits=len(official), excluded_used_visits=len(used),
                          unused_official_visits=len(unused), period_hours=PERIOD, orbital_hours=2*PERIOD,
                          minimum_orbits_in_groups=MIN_ORBITS, half_width=HALF_WIDTH, acquisition_ready=ready,
                          official_sha256=sha(VISITS), discovery_manifest_sha256=sha(USED), siaf_sha256=sha(SIAF),
                          verified=coverage_stats([official_time(row) for row in verified]), selected_stats=selected_stats,
                          selected=selected, attempts=checked))
    record('source_820_independent_coverage_sealed', 'succeeded', sha256=sha(path, retries=5), ready=ready,
           **selected_stats)
    print(f'Coverage ready={ready} selected={selected_stats}', flush=True)


def sealed_stage(filename, event):
    path = OUT/filename
    digest = sha(path)
    with closing(sqlite3.connect(f'file:{LEDGER}?mode=ro', uri=True)) as database:
        sealed = database.execute(
            "SELECT 1 FROM events e JOIN runs r ON e.run_id=r.id "
            "WHERE e.stage=? AND e.status='succeeded' AND r.status='succeeded' "
            "AND json_extract(e.details,'$.sha256')=?", (event, digest)).fetchone()
    if not sealed:
        raise ValueError(f'No successful SQLite checkpoint for {filename}')
    return read_json(path), digest


def read_plan():
    return sealed_stage('coverage.json', 'source_820_independent_coverage_sealed')


def acquire_stamp(row):
    product = row['product']
    path = WORK/'cutouts'/product
    marker = path.with_suffix('.json')
    header = WORK/'headers'/product
    prefix = header.read_bytes()
    if sha(header) != row['header_sha256'] or row['status'] != 'verified_overlap':
        raise ValueError('Pixel download requires an identity-verified WCS header')
    if marker.is_file():
        saved = read_json(marker)
        if sha(path) != saved['sha256'] or saved['header_sha256'] != row['header_sha256']:
            raise ValueError('Retained pixels no longer match the WCS acquisition checkpoint')
        return saved
    for delay in (0, 2, 5):
        if delay:
            time.sleep(delay)
        try:
            with requests.Session() as session:
                pin = row['cloud'] if '/roman/public/1018/L2/' in row['cloud'] else None
                remote, wcs, current, metadata = opened_product(session, row['visit'], row['detector'], pinned_cloud=pin)
                if current != prefix or any(metadata[key] != row[key] for key in ('bytes', 'etag', 'cloud')):
                    raise ValueError('S3 product identity changed after the WCS checkpoint')
                origin = np.rint(row['target_pixel']).astype(int)-HALF_WIDTH
                bounds = [(*origin, *(origin+2*HALF_WIDTH+1))]
                pixels = read_stamps(prefix, remote.read, remote.size, bounds, read_ahead=1024**2)
            with asdf.open(io.BytesIO(prefix), lazy_load=True) as item:
                exposure = item['roman']['meta']['exposure']
                midpoint = exposure.get('mid_time')
                midpoint_mjd = None if midpoint is None else float(getattr(midpoint, 'mjd', midpoint))
            provenance = dict(row, bounds=origin.tolist(), mid_mjd=midpoint_mjd)
            checksum = durable_asdf(path, dict(wcs=wcs, provenance=provenance,
                                              **{name: layer[0] for name, layer in pixels.items()}))
            if sha(path, retries=5) != checksum:
                raise ValueError('Retained cutout checksum failed verification')
            result = dict(provenance, sha256=checksum, status='verified', range_bytes=remote.transferred)
            write_json(marker, result)
            return result
        except ATTEMPT_ERRORS as error:
            failure = transport_failure(error)
    return dict(row, status='pixels_unavailable', error=failure)


def acquire(record):
    plan, digest = read_plan()
    if not plan['acquisition_ready']:
        raise ValueError('Verified source-centered visits do not span three orbital cycles')
    (WORK/'cutouts').mkdir(exist_ok=True)
    results = []
    with ThreadPoolExecutor(max_workers=5) as pool:
        for row in pool.map(acquire_stamp, plan['selected']):
            results.append(row)
            record('source_820_independent_cutout', 'succeeded', visit=row['visit'], detector=row['detector'],
                   outcome=row['status'], range_bytes=row.get('range_bytes', 0), error=row.get('error'))
            if len(results)%20 == 0 or len(results)==len(plan['selected']):
                print(f"Acquired {len(results)}/{len(plan['selected'])} cutouts", flush=True)
    path = OUT/'cutout_receipts.json'
    write_json(path, dict(coverage_sha256=digest, attempts=results))
    record('source_820_independent_cutouts_sealed', 'succeeded', sha256=sha(path, retries=5),
           verified=sum(row['status']=='verified' for row in results),
           range_bytes=sum(row.get('range_bytes', 0) for row in results))


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('stage', choices=('coverage', 'acquire', 'measure'))
    stage = parser.parse_args().stage
    with (progress_run(LEDGER, f'roman_lmc_source_820_independent_{stage}') as record,
          resource_log(OUT/f'{stage}_resources.csv', working_set_guard=True) as resources):
        if shutil.disk_usage(WORK).free < 3*1024**3:
            raise ValueError('Staging safety floor requires at least 3 GiB of free disk')
        try:
            if stage == 'measure':
                from roman_lmc_source_820_independent_science import measure
                measure(record)
            else:
                {'coverage': coverage, 'acquire': acquire}[stage](record)
        finally:
            record('resource_monitor', 'succeeded', **resources)
    if stage == 'measure':
        seal_results()


if __name__ == '__main__':
    main()
