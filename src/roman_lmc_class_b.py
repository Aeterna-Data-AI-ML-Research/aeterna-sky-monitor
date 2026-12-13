"""Production replay of the sealed periodic and eclipse search."""
import argparse
import copy
import csv
import hashlib
import inspect
import json
import os
from pathlib import Path
import resource
import sqlite3
import time

import asdf
import numpy as np

from progress import progress_run
from real_photometry import resource_log
from roman_dense_cutouts import sha
from roman_lmc_class_a2 import FLOOR, class_scan, continuous_groups, holdout_gate
from roman_lmc_class_a2_canaries import eclipse_mask
from roman_lmc_class_b_catalogs import (MISS, catalog_inputs, input_path, match, reference_epoch,
                                        regress, variable_type, verified_json)
from roman_lmc_class_b_pixels import phase_projection, vet
from roman_lmc_class_ingest import OUT, SEED
from roman_lmc_class_io import write_json
from roman_lmc_class_v2_stages import Archive, BENCHMARKS, matches_canary, quiet
from roman_lmc_confirmation import archived
from stage_a_fetch_roman import DiskBudgetExceeded, estimate_tiles, load_config

FLARES_STATUS = 'experimental_off'
POLICIES = {
    'periodic_policy': dict(minimum_discovery_snr=5, minimum_holdout_snr=4.5, minimum_trend_delta_bic=10,
                            multiepoch_max_p=.01),
    'eclipse_policy': dict(minimum_box_merit=4.5, minimum_paired_snr=5, widths_frames=[5,6,8,10,12,15]),
    'pixel_vet_policy': dict(minimum_target_snr=4, maximum_rival_fraction=.75, minimum_split_snr=1,
                             maximum_dipole_px=.45, registration_uncertainty_factor=1.4),
}
KIND_ORDER = ('periodic', 'dip')


def verified_archive(root):
    for item in ('canonical.npz', 'ingest.json', 'star_provenance.csv', 'progress.sqlite3'):
        archived(root / item)
    return Archive(root)


def scores(curve, config):
    active = config['classes']
    scanned = class_scan(*curve)
    if not active['periodic']['enabled']:
        scanned['train'] = None
    if not active['eclipse']['enabled']:
        scanned['discovery_boxes'] = []
    return holdout_gate(*curve, scanned, flares_enabled=active['flares']['enabled'])


def verify_projection():
    t = np.arange(16.)
    epoch = np.repeat([0, 1], 8)
    waves = np.column_stack((np.cos(t), np.sin(t)))
    y = (np.array([5., 15.])[epoch] + waves @ [1.7, -.4])[:,None]
    var = np.linspace(.5, 2, len(t))[:,None]
    valid = (t != 2)[:,None]
    good, fit, cov, dof = phase_projection(y, var, valid, waves, epoch)
    design = np.column_stack((epoch == 0, epoch == 1, waves))[valid[:,0]] / np.sqrt(var[valid])[:,None]
    np.testing.assert_allclose(fit[0], [1.7,-.4], atol=1e-12)
    np.testing.assert_allclose(cov[0], np.linalg.inv(design.T@design)[-2:,-2:], atol=1e-12)
    assert good[0] and dof[0] == len(design)-4


def configured_split(t, policy):
    arm = np.full(len(t), -1)
    epoch_breaks = np.flatnonzero(np.diff(t) > policy['multi_epoch_gap_h'])
    if len(epoch_breaks):
        cut = epoch_breaks[0]+1
        arm[:cut], arm[cut:] = 0, 1
    elif np.ptp(t) < policy['short_patch_span_h']:
        center = t[0] + policy['short_patch_training_fraction']*np.ptp(t)
        half = .5 * policy['short_patch_buffer_h']
        arm[t <= center-half], arm[t >= center+half] = 0, 1
    else:
        cut = t[0] + policy['contiguous_training_fraction']*np.ptp(t)
        arm[t <= cut], arm[t >= cut+policy['gp_buffer_h']] = 0, 1
    return arm


def metadata(config):
    stage = config['stage_b']
    path = archived(input_path(stage['calibration_header']), input_path(stage['calibration_manifest']))
    with asdf.open(path, lazy_load=True) as af:
        meta = af['roman']['meta']
        romancal = str(meta['calibration_software_version'])
        crds = str(meta['ref_file']['crds']['context'])
        exposure = float(meta['exposure']['exposure_time'])
        selected_filter = str(meta['instrument']['optical_element'])
    supplied = config['provenance_metadata']
    assert (romancal, crds) == (supplied['romancal_version'], supplied['crds_context']), (romancal, crds)
    assert selected_filter in config['filters'] and abs(exposure-config['exposure_time_s']) < 1e-4
    return dict(**supplied, representative_header=str(path), header_sha256=sha(path),
                schema_dependency_image=os.environ['ROMAN_SCHEMA_DEPENDENCY_IMAGE'],
                measured_exposure_time_s=exposure, filter=selected_filter)


def dry_run_cohort(a):
    rng = np.random.default_rng(SEED)
    rng.normal(size=24)  # Preserve the archived A2 dry-run control draw.
    eligible = a.eligible()
    controls = []
    for i in rng.permutation(eligible):
        if quiet(a.curve(i)):
            controls.append(int(i))
            if len(controls)==20:
                break
    assert len(controls) == 20
    sample = controls + rng.choice(eligible[~np.isin(eligible,controls)],180,replace=False).tolist()
    return rng, controls, sample


def score_shuffled_quiet(curve, rng, config):
    t,v,y,arm = curve
    null = y.copy()
    for subset in (arm==0,arm==1):
        null[subset] = rng.permutation(null[subset])
    result = scores((t,v,null,arm),config)
    return [kind for kind in KIND_ORDER if (result[kind] or {}).get('passed')]


def dry(a, root, config, catalogs, epoch, log):
    start = time.monotonic()
    load_config(Path('/repo/configs/roman_2027_template.json'))
    rows = json.loads(Path('/repo/configs/stage_a_mock_manifest.json').read_text())
    estimate = estimate_tiles(config, rows)
    dims = config['stage_a_fetch']['byte_range_cutout']
    expected = dims['width_px'] * dims['height_px'] * dims['bytes_per_pixel'] + dims['metadata_bytes']
    assert estimate['estimated_bytes'] == expected
    small = copy.deepcopy(config)
    small['stage_a_fetch']['max_local_disk_gb'] = (expected-1) / 10**9
    try:
        estimate_tiles(small, rows)
    except DiskBudgetExceeded:
        pass
    else:
        raise AssertionError('Stage A exceeded its configured size budget')
    verify_projection()
    for section, frozen in POLICIES.items():
        assert all(config[section][k] == v for k, v in frozen.items()), f'{section} would change the frozen scorer'
    assert config['split_policy']['multi_epoch_gap_h'] == 24
    assert config['classes']['flares'] == dict(enabled=False,mode=FLARES_STATUS)
    assert all(variable_type('simbad', {'otype': k}) for k in ('Be?', 'Be*', 'Em*', 'CV?', 'HB*','RR*'))
    assert not variable_type('simbad', {'otype': '*'})
    cat_tests = regress(catalogs, epoch)
    write_json(OUT/'catalog_regression.json',cat_tests)
    known = a.by_key['WFI09','180283']
    assert known == a.by_key['wfi09-development','5025']
    rng, controls, sample = dry_run_cohort(a)
    with sqlite3.connect(f'{(root/"progress.sqlite3").as_uri()}?mode=ro&immutable=1',uri=True) as db:
        frozen = dict(db.execute('SELECT star_uid,visit_lists_sha256 FROM split_freeze'))
    for i in sample:
        t, v, y, arm = curve = a.curve(i)
        train, held = arm==0, arm==1
        guard = config['split_policy']['short_patch_buffer_h' if a.stars[i]['rule']=='SHORT_PATCH' else 'gp_buffer_h']
        np.testing.assert_array_equal(configured_split(t,config['split_policy']),arm)
        assert set(v[train]).isdisjoint(v[held]) and len(set(v))==len(v) and min(t[held])-max(t[train])>=guard
        ids = a.arrays['visits'][v]
        digest = hashlib.sha256(json.dumps([ids[train].tolist(),ids[held].tolist()]).encode()).hexdigest()
        assert digest == frozen[a.stars[i]['star_uid']]
        permutation = rng.permutation(len(t))
        shuffled = tuple(values[permutation] for values in curve)
        assert scores(curve,config) == scores(shuffled,config)
        if i in controls:
            assert not score_shuffled_quiet(curve,rng,config), a.stars[i]['star_uid']
    elapsed = time.monotonic()-start
    assert elapsed < 30
    checks = dict(stars=200, shuffled_controls=20, shuffled_alerts=0, exact_permutation_invariance=True,
                  disjoint_buffered_splits=True, known_merge_uid=known, timing_covariance_checked=True,
                  stage_a_budget_abort_verified=True, stage_a_mock=estimate, elapsed_seconds=elapsed)
    write_json(OUT/'dry_run.json',checks)
    log('dry_run','succeeded',**checks)


def replay(a, root, config, log):
    freeze = verified_json(root/'canary_freeze.json')
    path = archived(root/'canary_curves.npz')
    assert sha(path) == freeze['canary_sha256'] and sha(root/'canonical.npz') == freeze['archive_sha256']
    prior = verified_json(root/'canary_recall.json')
    unmodified = []
    for i in a.eligible():
        result = scores(a.curve(i),config)
        assert result['flare'] is None and result['reverse'] is None
        unmodified.append(dict(index=int(i),star_uid=a.stars[i]['star_uid'],**result))
    by_uid = {r['star_uid']:r for r in unmodified}
    trials = []
    with np.load(path) as traces:
        offsets = traces['offsets']
        for j, row in enumerate(freeze['star_members']):
            kind = row['kind']
            if kind not in KIND_ORDER:
                continue
            t,v,y,arms = a.curve(row['index'])
            assert a.stars[row['index']]['star_uid'] == row['star_uid']
            injected = (t,v,y+traces['signal'][offsets[j]:offsets[j+1]],arms)
            result = scores(injected,config)
            trial = matches_canary(row,injected,result[kind])
            if kind == 'dip':
                truth = row['truth']
                mask = eclipse_mask(t-t[0],truth['period_h'],truth['epoch_h'],truth['duration_h'])
                sigma = max(FLOOR,by_uid[row['star_uid']]['noise']['sigma_diff'])
                widths = [min(15,max(map(len,continuous_groups(t,v,mask&(arms==side))))) for side in (0,1)]
                trial['theoretical_paired_snr'] = float(min(truth['depth']/(sigma*np.sqrt(1/w+1/8)) for w in widths))
            trials.append(trial)
    original = [r for r in prior['trials'] if r['kind'] in KIND_ORDER]
    for measured, reference in zip(trials,original,strict=True):
        assert all(measured[k] == reference[k] for k in reference), measured['star_uid']
    old_live = verified_json(root/'holdout_scores.json')
    for measured, reference in zip(unmodified, old_live, strict=True):
        assert all(measured[k] == reference[k] for k in ('star_uid','periodic','dip')), measured['star_uid']
    minima = config['eclipse_policy']['theoretical_paired_snr']
    groups = dict(periodic=[r for r in trials if r['kind']=='periodic'], dip=[r for r in trials if r['kind']=='dip'],
                  detectable_dip=[r for r in trials if r.get('theoretical_paired_snr',0)>=minima])
    metrics = {k:dict(recovered=sum(r['recovered'] for r in rows),trials=len(rows)) for k,rows in groups.items()}
    assert metrics['periodic']['trials'] == metrics['dip']['trials'] == 50
    canary = dict(seed=SEED, flares_status=FLARES_STATUS, positive_flare_triggers=0, sign_reversed_flare_triggers=0,
                  recall=metrics,trials=trials,exact_replay_parity=True)
    write_json(OUT/'holdout_scores.json',unmodified)
    write_json(OUT/'canary_recall.json',canary)
    log('periodic_eclipse_replay','succeeded',eligible=len(unmodified),metrics=metrics,exact_a2_parity=True,
        flares_status=FLARES_STATUS)
    return unmodified,metrics


def handoff(a, root, records, pixels, catalog_sources, epoch, log):
    ordered = sorted(pixels,key=lambda r:(r['kind']!='periodic',-r['result']['score'],r['star_uid']))
    catalog_results, shortlist = [], []
    for rank, row in enumerate(ordered, 1):
        known = [name for field,source in row['aliases'] for name in catalog_sources
                 if name == f'{field.upper()}-{source}' or (field,source,name)==('wfi01-cadence',820,'WFI01-820')]
        if known:
            name = next(iter(sorted(set(known))))
            source, queries, coverage = catalog_sources[name]
            clock, _, _, arms = a.curve(row['index'])
            cat = match(source,queries,epoch,coverage,row['result'].get('period_h'),float(np.ptp(clock[arms==0])))
        else:
            name = row['star_uid']
            cat = dict(catalog_cache_status=MISS,novelty_status='NOVELTY_PENDING_CATALOG_COVERAGE',
                       catalog_context=None,variable_matches_within_2_arcsec=None)
        catalog_results.append(dict(star_uid=row['star_uid'], name=name, kind=row['kind'],**cat))
        ready = bool(row.get('two_psf_passed')) and cat['novelty_status']=='NO_ASSOCIATION_IN_FROZEN_25'
        star = a.stars[row['index']]
        shortlist.append(dict(verification_protocol='v2026.2',star_uid=row['star_uid'],name=name,rank=rank,
                              ra_deg=star['ra_deg'],dec_deg=star['dec_deg'],kind=row['kind'],
                              frozen_period_h=row['result'].get('period_h'),holdout_score=row['result']['score'],
                              two_psf_passed=bool(row.get('two_psf_passed')),
                              catalog_cache_status=cat['catalog_cache_status'],catalog_novelty=cat['novelty_status'],
                              catalog_context_complete=cat.get('context_coverage_complete'),
                              disposition='QUEUE_FOR_VERIFICATION' if ready else 'WITHHOLD_PENDING_EVIDENCE',
                              evidence=['holdout_scores.json','pixel_vetting.json','catalog_triage.json']))
    by_uid = {r['star_uid']:r for r in records}
    with archived(root/'excluded.csv').open() as stream:
        excluded = {r['star_uid']:r for r in csv.DictReader(stream)}
    controls = {}
    for name in ('OGLE-LMC-DSCT-08557','OGLE-LMC-DSCT-08666'):
        field,source,period = BENCHMARKS[name]
        uid = a.by_key[field,source]
        t,_,_,arms = a.curve(a.uid_index[uid])
        rejected = excluded.get(uid)
        controls[name] = dict(star_uid=uid,status='coverage_underpowered',reference_period_h=period,
                              excluded_before_scoring=rejected,
                              train_visits=int(sum(arms==0)),holdout_visits=int(sum(arms==1)),
                              discovery_span_h=float(np.ptp(t[arms==0])) if any(arms==0) else None,
                              holdout_span_h=float(np.ptp(t[arms==1])) if any(arms==1) else None,
                              frozen_holdout=by_uid[uid]['periodic'] if uid in by_uid else None)
    write_json(OUT/'catalog_triage.json',catalog_results)
    write_json(OUT/'shortlist.json',shortlist)
    write_json(OUT/'controls.json',controls)
    log('catalog_triage','succeeded',catalogs=25,network_requests=0,candidates=len(shortlist))
    return shortlist,controls


def run(args):
    started=time.monotonic()
    config = load_config(args.config)
    stage=config['stage_b']
    if stage is None:
        raise ValueError('Configure archived Stage B inputs before production replay')
    root=input_path(stage['canonical'])
    a=verified_archive(root)
    epoch=reference_epoch(config)
    db=OUT/'progress.sqlite3'
    assert not db.exists(), 'Use a fresh run volume'
    with progress_run(db, 'roman-class-sprint-b') as log:
        with resource_log(OUT/'resources.csv',working_set_guard=True) as sampled:
            verified=metadata(config)
            log('provenance','succeeded',**verified,config_sha256=sha(Path(args.config)),seed=SEED)
            write_json(OUT/'survey_config.json', config)
            for f in (phase_projection,variable_type,match):
                print(inspect.getsource(f).rstrip(),flush=True)
            catalogs=catalog_inputs(config)
            dry(a,root,config,catalogs,epoch,log)
            live,metrics=replay(a,root,config,log)
            pixels=vet(a,live,config,input_path(stage['pixel_training']),OUT,log)
            write_json(OUT/'pixel_vetting.json',pixels)
            log('phased_pixel_triage','succeeded',tested=sum(r['disposition']=='tested' for r in pixels))
            shortlist,controls=handoff(a,root,live,pixels,catalogs,epoch,log)
            expected = {row['name']:row for row in shortlist}
            assert expected['WFI01-820']['rank'] == 1 and expected['WFI09-180283']['rank'] == 2
            assert all(expected[name]['disposition'] != 'QUEUE_FOR_VERIFICATION'
                       for name in ('WFI04-58529','WFI05-83636'))
        rss=int(resource.getrusage(resource.RUSAGE_SELF).ru_maxrss)*1024
        summary=dict(sprint='B',flares_status=FLARES_STATUS,provenance=verified,catalog_requests=0,canary_recall=metrics,
                     shortlist=len(shortlist),resources=dict(wall_seconds=time.monotonic()-started,peak_rss_bytes=rss,**sampled),
                     ready=False)
        summary['ready'] = (metrics['periodic']['recovered']/metrics['periodic']['trials']>=config['periodic_policy']['minimum_recall']
                            and metrics['detectable_dip']['recovered']/metrics['detectable_dip']['trials']>=config['eclipse_policy']['minimum_detectable_recall']
                            and rss < 1.5*1024**3)
        write_json(OUT/'summary.json',summary)
        render(summary,pixels,shortlist,controls)
        log('report','succeeded',ready=summary['ready'],**summary['resources'])
        assert summary['ready'], 'Sprint B failed its production recall or resource gate'


def render(summary,pixels,shortlist,controls):
    m=summary['canary_recall']
    by_uid={(r['star_uid'],r['kind']):r for r in pixels}
    lines=['# Discovery Funnel v2 Sprint B','',
           'flares_status = "experimental_off". Zero live flare alerts by configuration.','',
           '| Measure | A2 | Sprint B |','|---|---:|---:|']
    for key,label in (('periodic','Pulsators'),('dip','Eclipses overall'),('detectable_dip','Eclipses with theoretical paired S/N ≥7')):
        observed=f"{m[key]['recovered']}/{m[key]['trials']}"
        lines.append(f'| {label} | {observed} | {observed} |')
    lines.extend(['','| Rank | Source | PSF1 S/N and signed (dx,dy) px | PSF2 S/N and signed (dx,dy) px | Catalog triage |',
                  '|---:|---|---|---|---|'])
    for r in shortlist:
        p=by_uid[r['star_uid'],r['kind']]
        phot=[]
        for name in ('fitted','truth'):
            fit=p.get(name,{})
            dxdy=fit.get('signed_target_dipole_px')
            phot.append(f"{fit['significance'][0]:.3f} ({dxdy[0]:+.3f}, {dxdy[1]:+.3f})"
                        if dxdy is not None else fit.get('status','no_comparable_native_coverage'))
        lines.append(f"| {r['rank']} | {r['name']} | {phot[0]} | {phot[1]} | {r['catalog_novelty']} |")
    lines.extend(['',*[f"- {name} · {r['status']}." for name,r in controls.items()], '',
                  f"Peak RSS {summary['resources']['peak_rss_bytes']/1024**2:.1f} MiB. "
                  f"Wall time {summary['resources']['wall_seconds']:.2f} s.",
                  f"Calibration romancal {summary['provenance']['romancal_version']} and "
                  f"CRDS {summary['provenance']['crds_context']}.",''])
    text='\n'.join(lines)
    (OUT/'README.md').write_text(text)
    print(text,flush=True)


if __name__=='__main__':
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--config',required=True)
    run(parser.parse_args())
