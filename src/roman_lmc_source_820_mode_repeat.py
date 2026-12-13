"""Check unused Roman cadence and test source 820's locked secondary period."""

import argparse
from collections import Counter
from concurrent.futures import ThreadPoolExecutor
import csv
from pathlib import Path
import shutil

import numpy as np

from expanded_sample import write_json
from progress import progress_run
from real_photometry import resource_log
from roman_dense_cutouts import sha
from roman_lmc_17det_report import read_json
from roman_lmc_confirmation import archived
from roman_lmc_discovery_publish import copy_verified
from roman_lmc_microstamps import header_tree
from roman_lmc_source_820_independent import (
    HALF_WIDTH, LEDGER, OUT, SOURCE, USED, VISITS, WORK, acquire_stamp, official_time, sealed_stage, time_groups,
)
from roman_lmc_source_820_q import scene_coordinates, seal_results

PRIOR, HEADERS, MODES = map(Path,('/prior','/prior-wcs','/modes'))
NEIGHBOR = 806
MIN_VISITS = 220
MIN_CYCLES = 8
MIN_PHASE_BINS = 10
MAX_STAMPS = 305


def cadence(times, period):
    times = np.asarray(times)
    if not len(times):
        return dict(visits=0)
    times = times-times[0]
    pieces = time_groups(times)
    longest = max(np.ptp(times[group]) for group in pieces)
    gaps = np.diff(times)*60
    bins = [len(np.unique(np.floor((part/period%1)*12))) for part in np.array_split(times,2) if len(part)]
    return dict(visits=len(times),duration_hours=float(np.ptp(times)),continuous_hours=float(longest),
                median_gap_minutes=float(np.median(gaps)) if len(gaps) else None,
                maximum_gap_minutes=float(gaps.max()) if len(gaps) else None,
                continuous_cycles=float(longest/period),half_phase_bins=bins)


def cadence_pass(stats):
    return (stats['visits']>=MIN_VISITS and stats['continuous_cycles']>=MIN_CYCLES
            and min(stats['half_phase_bins'])>=MIN_PHASE_BINS)


def wcs_check(row, scene):
    header = HEADERS/row['product']
    if sha(header)!=row['header_sha256']:
        raise ValueError(f'Sealed WCS header differs for {row["visit"]}')
    _,wcs,actual = header_tree(header.read_bytes())
    if actual!=(row['visit'],'WFI01','F146'):
        raise ValueError(f'Unexpected observation identity for {row["visit"]}')
    pos = np.asarray(wcs.invert(*scene.T,with_bounding_box=False)).T
    margins = np.min(np.minimum(pos,4087-pos),axis=1)
    if not np.isfinite(pos).all() or margins[0]<HALF_WIDTH+5:
        return None
    center = np.rint(pos[0])
    offsets = np.abs(pos-center)
    if offsets.max()>HALF_WIDTH-12:
        return None
    return dict(row,target_pixel=pos[0].tolist(),margin_px=float(margins[0]),scene_positions_px=pos.tolist())


def plan(record):
    old_path = archived(PRIOR/'coverage.json')
    old = read_json(old_path)
    cuts_path = archived(PRIOR/'cutout_receipts.json')
    receipts = read_json(cuts_path)
    if sha(old_path)!=receipts['coverage_sha256'] or sha(USED)!=old['discovery_manifest_sha256'] or sha(VISITS)!=old['official_sha256']:
        raise ValueError('Excluded visit lists or official inventory changed')
    with VISITS.open(encoding='utf-8-sig',newline='') as stream:
        official = {r['visit_id']:r for r in csv.DictReader(stream)}
    original = {r['visit'] for r in read_json(USED)['requested'] if r['dataset']=='M'}
    previous = {r['visit'] for r in receipts['attempts']}
    if previous!={r['visit'] for r in old['selected']} or original&previous:
        raise ValueError('Prior target cohorts are inconsistent')
    mode_path = archived(MODES/'second_mode_report.json')
    mode = read_json(mode_path)
    period = mode['tests']['candidate_first_overtone']['original_peak']['period_hours']
    sky = np.asarray(old['sky_deg'])
    scene,neighbors = scene_coordinates(sky)
    if NEIGHBOR not in neighbors:
        raise ValueError('Neighbor 806 missing from verified scene')
    unused = [r for r in old['attempts'] if r['visit'] not in (original|previous)
              and r['status']=='verified_overlap' and r['detector']=='WFI01']
    if len(official)!=len(original|previous|{r['visit'] for r in unused}):
        raise ValueError('Official inventory and verified coverage list differ')
    checked = [wcs_check(r,scene) for r in unused]
    verified = sorted((r for r in checked if r is not None),key=official_time)
    segments = time_groups(np.array([official_time(r) for r in verified])) if verified else []
    selected = [verified[i] for i in max(segments,key=len)] if segments else []
    coverage = cadence([official_time(r) for r in selected],period)
    ready = cadence_pass(coverage) and len(selected)<=MAX_STAMPS
    path = OUT/'coverage.json'
    if ready:
        (WORK/'headers').mkdir(exist_ok=True)
        for row in selected:
            name = row['product']
            if copy_verified(HEADERS/name,WORK/'headers'/name)!=row['header_sha256']:
                raise ValueError(f'Verified header failed transfer for {row["visit"]}')
    write_json(path,dict(source=SOURCE,sky_deg=sky.tolist(),scene_ids=[SOURCE,*neighbors],
                         official_visits=len(official),original_excluded=len(original),prior_timing_excluded=len(previous),
                         unused=len(unused),verified_wcs=len(verified),verified_unused_ids=[r['visit'] for r in verified],
                         period_hours=period,primary_period_hours=mode['primary_period_hours'],
                         selection_thresholds=dict(minimum_visits=MIN_VISITS,minimum_cycles=MIN_CYCLES,
                             minimum_phase_bins_per_half=MIN_PHASE_BINS,maximum_cutouts=MAX_STAMPS),
                         candidate_segments=[cadence([official_time(verified[i]) for i in g],period) for g in segments],
                         selected_cadence=coverage,selected=selected,acquisition_ready=bool(ready),
                         prior_coverage_sha256=sha(old_path),prior_cutouts_sha256=sha(cuts_path),
                         locked_signal_sha256=sha(mode_path)))
    record('source_820_mode_repeat_coverage','succeeded',sha256=sha(path,retries=5),
           ready=bool(ready),unused=len(unused),verified_wcs=len(verified),**coverage)
    print(f'Verified cadence ready={ready}: {coverage}',flush=True)


def acquire(record):
    plan_doc,digest = sealed_stage('coverage.json','source_820_mode_repeat_coverage')
    rows = plan_doc['selected']
    if not plan_doc['acquisition_ready'] or not 0<len(rows)<=MAX_STAMPS:
        raise ValueError('The sealed cadence did not qualify for pixel downloads')
    (WORK/'cutouts').mkdir(exist_ok=True)
    receipts = []
    with ThreadPoolExecutor(max_workers=5) as pool:
        for result in pool.map(acquire_stamp,rows):
            receipts.append(result)
            record('source_820_mode_repeat_cutout','succeeded',visit=result['visit'],outcome=result['status'],
                   range_bytes=result.get('range_bytes',0),error=result.get('error'))
            if len(receipts)%25==0 or len(receipts)==len(rows):
                print(f'Cutout acquisition checked {len(receipts)}/{len(rows)} visits',flush=True)
    path = OUT/'cutout_receipts.json'
    write_json(path,dict(coverage_sha256=digest,attempts=receipts))
    record('source_820_mode_repeat_cutouts','succeeded',sha256=sha(path,retries=5),
           counts=dict(Counter(r['status'] for r in receipts)),range_bytes=sum(r.get('range_bytes',0) for r in receipts))


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('stage',choices=('coverage','acquire','measure'))
    stage = parser.parse_args().stage
    with (progress_run(LEDGER,f'roman_lmc_source_820_mode_repeat_{stage}') as record,
          resource_log(OUT/f'{stage}_resources.csv',working_set_guard=True) as resources):
        if shutil.disk_usage(WORK).free<3*1024**3:
            raise ValueError('Source cutout staging requires 3 GiB free')
        try:
            if stage=='measure':
                from roman_lmc_source_820_mode_repeat_science import measure
                measure(record)
            else:
                {'coverage':plan,'acquire':acquire}[stage](record)
        finally:
            record('resource_monitor','succeeded',**resources)
    if stage=='measure':
        seal_results()


if __name__=='__main__':
    main()
