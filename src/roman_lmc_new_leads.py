"""Test predeclared Roman LMC signals on visits outside the original 438."""
import csv
from collections import Counter
from concurrent.futures import ThreadPoolExecutor
from contextlib import closing
from datetime import datetime
import json
from pathlib import Path
import sqlite3
import sys

import numpy as np

from expanded_sample import write_json
from kepler_overlap_cutouts import apertures, nominal_margins
from progress import progress_run
from real_photometry import resource_log
from roman_block_null import block_sign_test
from roman_dense_cutouts import sha
from roman_lmc_confirmation import archived
import roman_lmc_source_820_independent as cutouts

OUT = Path('/work/results')
SEARCH = Path('/repo/outputs/roman-lmc-class-search/20261212T112900Z')
OFFICIAL = Path('/repo/outputs/roman-independent-transits/metadata/visits_M.csv')
SIAF = Path('/repo/data/kepler-ngc6811/roman_siaf.xml')
BASE = Path('/sweep/20261211T134603Z')
TARGETS = {'WFI02': 63244, 'WFI04': 58529}
TEMPLATES = {'WFI02': ((1., 2.), (.5, 1.5)), 'WFI04': ((1.,),)}
HALF_WIDTH = 36


def epoch(text):
    return datetime.fromisoformat(text).timestamp() / 3600


def design(t, period, harmonics):
    angle = 2*np.pi * np.asarray(t)[:, None] * np.asarray(harmonics) / period
    return np.stack((np.cos(angle), np.sin(angle)), axis=-1).reshape(len(t), -1)


def freeze():
    lead_rows = json.loads(archived(SEARCH/'long.json').read_text())
    official_hash = json.loads(archived(BASE/'visit_freeze.json', BASE/'RUN_SHA256SUMS').read_text())['official_sha256']
    if sha(OFFICIAL) != official_hash:
        raise ValueError('Official visit list differs from the sealed reference')
    rows = []
    for field, source in TARGETS.items():
        record, = (r for r in lead_rows if r['kind'] == 'periodic' and
                   r['field'] == field and r['source'] == source)
        with np.load(archived(SEARCH/f'long-{field}.npz')) as old:
            visits = old['visit'].tolist()
            rates = old['y'][:, record['i']]
            t = old['t']
            assert len(visits) == len(set(visits)) == 438 and old['source'][record['i']] == source
        finite = np.isfinite(rates)
        harmonics = [h for family in TEMPLATES[field] for h in family]
        basis = np.c_[np.ones(len(t)), design(t, record['period'], harmonics)]
        beta = np.linalg.lstsq(basis[finite], rates[finite], rcond=None)[0][1:]
        rows.append(dict(field=field, source=source, sky=[record['ra'], record['dec']],
                         period_h=record['period'], harmonics=harmonics, coeff=beta.tolist(),
                         used=visits, expected_scatter=record['noise'], input_visits=int(finite.sum())))
    return dict(visit_list_sha256=official_hash, siaf_sha256=sha(SIAF),
                discovery_manifest_sha256=sha(SEARCH/'SHA256SUMS'), code_sha256=sha(Path(__file__)),
                target_list=rows, window_period_h=.5, family_alpha=.05, n_primary_tests=3,
                cutout_half_width=HALF_WIDTH, max_cutouts_per_target=176,
                minimum_expected_samples=32, minimum_phase_bins=6, phase_tolerance_cycles=.15)


def seal(result, event, payload, log):
    path = OUT/result
    write_json(path, payload)
    log(event, 'succeeded', sha256=sha(path))


def sealed(result, event):
    path = OUT/result
    with closing(sqlite3.connect((OUT/'progress.sqlite3').resolve().as_uri()+'?mode=ro', uri=True)) as db:
        matched = db.execute("SELECT 1 FROM events e JOIN runs r ON r.id=e.run_id "
                             "WHERE r.status='succeeded' AND e.status='succeeded' AND e.stage=? "
                             "AND json_extract(e.details,'$.sha256')=?", (event, sha(path))).fetchone()
        if not matched:
            raise ValueError(f'Unsealed {result}')
    return json.loads(path.read_text())


def official_visits():
    with OFFICIAL.open(encoding='utf-8-sig') as f:
        table = {r['visit_id']: r for r in csv.DictReader(f)}
    assert len(table) == 795
    return table


def nominal(plan, log):
    detectors = apertures(SIAF)
    table = official_visits()
    results = {}
    for target in plan['target_list']:
        scale = 3600*np.array([np.cos(np.deg2rad(target['sky'][1])), 1.])
        field = target['field']
        options = []
        for v, row in table.items():
            if v in target['used']:
                continue
            margins = nominal_margins(row, detectors, np.zeros((1, 2)),
                                      sky_origin=np.array(target['sky']), sky_scale=scale)[:, 0]
            for det, margin in zip(detectors, margins, strict=True):
                if margin >= -12.:
                    options.append(dict(visit=v, detector=det, utc=row['start_utc'],
                        epoch=row['car_execution'], nominal_margin_arcsec=float(margin),
                        product=f'r{v}_0001_{det.lower()}_f146_cal.asdf'))
        results[field] = options
        counts = Counter((r['epoch'],r['detector']) for r in options)
        log('nominal_overlap', 'succeeded', field=field, predicted=dict((str(k), v) for k,v in counts.items()))
        print(field, counts, flush=True)
    return results


def group_stats(rows, target, origin):
    t = np.array([epoch(r['utc']) - origin for r in rows])
    if not len(t):
        return dict(n=0)
    p = target['period_h'] * (2 if target['field'] == 'WFI02' else 1)
    phases = t/p
    bins = min(len(np.unique(np.floor((phases + d/96) % 1 * 12))) for d in range(8))
    return dict(n=len(t), span_h=float(np.ptp(t)), phase_bins=int(bins),
                cadence_blocks=len(np.unique(np.floor((t - t.min()) / .5))),
                samples_near_minima=[int(np.sum(abs((t / (p/2) - k + .5) % 1 - .5) <= .12))
                                     for k in (0., .5)])


def select(rows, target, origin, plan):
    best = {}
    for row in sorted(rows, key=lambda r: -r['margin_px']):
        best.setdefault(row['visit'], row)
    candidates = []
    stats = {}
    for observing_epoch in sorted({r['epoch'] for r in best.values()}):
        group = sorted((r for r in best.values() if r['epoch'] == observing_epoch), key=lambda r:r['utc'])
        stats[observing_epoch] = m = group_stats(group, target, origin)
        if (m['n'] >= plan['minimum_expected_samples'] and
                m['phase_bins'] >= plan['minimum_phase_bins'] and m['cadence_blocks'] >= 7):
            candidates.append(group)
    chosen = []
    for group in candidates:
        limit = plan['max_cutouts_per_target']
        allocation = min(len(group), max(1, round(limit * len(group) / sum(map(len,candidates)))))
        idx = np.linspace(0, len(group)-1, num=allocation, dtype=int)
        chosen.extend(group[i] for i in idx)
    selected_stats = {k: group_stats([r for r in chosen if r['epoch']==k], target, origin) for k in stats}
    return stats, chosen, selected_stats


def coverage(log):
    plan = sealed('freeze.json','preregistered')
    pools = sealed('nominal.json','nominal_sealed')
    official = official_visits()
    cutouts.HALF_WIDTH = HALF_WIDTH
    result = {}
    for target in plan['target_list']:
        field = target['field']
        cutouts.WORK = OUT/field
        (cutouts.WORK/'headers').mkdir(parents=True, exist_ok=True)
        def get(row):
            return cutouts.verified_header(row, target['sky'], {}, BASE)
        with ThreadPoolExecutor(max_workers=6) as pool:
            checked = []
            for row in pool.map(get, pools[field]):
                checked.append(row)
                if len(checked) % 40 == 0 or len(checked) == len(pools[field]):
                    log('headers', 'succeeded', field=field, checked=len(checked),
                        overlap=sum(r['status']=='verified_overlap' for r in checked))
        origin = epoch(official[target['used'][0]]['start_utc'])
        counts, picks, sampled = select([r for r in checked if r['status']=='verified_overlap'],
                                        target, origin, plan)
        assert len({r['visit'] for r in picks}) == len(picks)
        assert not set(target['used']) & {r['visit'] for r in picks}
        result[field] = dict(exact=counts, selected=sampled, visits=picks, checked=checked, origin=origin)
        print(field, counts, 'chosen',sampled, flush=True)
    seal('coverage.json','coverage_sealed',result,log)


def acquire(log):
    coverage = sealed('coverage.json','coverage_sealed')
    cutouts.HALF_WIDTH = HALF_WIDTH
    result = {}
    for field, group in coverage.items():
        cutouts.WORK = OUT/field
        (cutouts.WORK/'cutouts').mkdir(parents=True, exist_ok=True)
        result[field] = []
        with ThreadPoolExecutor(max_workers=4) as pool:
            for row in pool.map(cutouts.acquire_stamp, group['visits']):
                result[field].append(row)
                log('stamp', 'succeeded', field=field, visit=row['visit'],
                    outcome=row['status'], transferred=row.get('range_bytes',0), error=row.get('error'))
                if len(result[field]) % 25 == 0 or len(result[field]) == len(group['visits']):
                    print(field, len(result[field]), len(group['visits']), flush=True)
    seal('cutouts.json','stamps_sealed',result,log)


def main():
    stage = sys.argv[1]
    OUT.mkdir(parents=True, exist_ok=True)
    with (progress_run(OUT/'progress.sqlite3', f'roman-new-leads-{stage}') as log,
          resource_log(OUT/f'{stage}_resources.csv', working_set_guard=True) as resources):
        log('code', 'succeeded', sha256=sha(Path(__file__)),
            analysis_sha256=sha(Path(__file__).with_name('roman_lmc_new_leads_analysis.py')))
        if stage=='freeze':
            plan = freeze()
            seal('freeze.json', 'preregistered', plan, log)
            seal('nominal.json', 'nominal_sealed', nominal(plan,log), log)
        elif stage=='measure':
            from roman_lmc_new_leads_analysis import measure
            measure(log)
        elif stage=='catalogs':
            from roman_lmc_new_leads_analysis import catalogs
            catalogs(log)
        elif stage=='prepare-receipts':
            from roman_lmc_new_leads_analysis import prepare_receipts
            prepare_receipts(log)
        elif stage=='native':
            from roman_lmc_new_leads_native import run
            run(log)
        else:
            {'coverage':coverage,'acquire':acquire}[stage](log)
        log('resources','succeeded',**resources)


if __name__ == '__main__':
    main()
