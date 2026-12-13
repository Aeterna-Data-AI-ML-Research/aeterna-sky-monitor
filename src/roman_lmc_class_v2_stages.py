"""Canary calibration, discovery queue, and held-out scoring for Sprint A."""
from collections import Counter
from functools import partial
import inspect
import json
import sqlite3
import time
from types import SimpleNamespace

import numpy as np

from roman_dense_cutouts import sha
from roman_lmc_class_ingest import A2, A3, A4, OUT, SEED, JD_ZERO, sky_groups, split_hours, unit_vectors, RADIUS
from roman_lmc_class_io import csv_output, write_json
from roman_lmc_class_scoring import red_noise, synthesize, mad
if A2:
    from roman_lmc_class_a2 import class_scan, holdout_gate, residual_beta, periodic_scan, flare_scan, quiet_flare_noise, exact_vector_null, signed_sums, adjacent_scatter
    from roman_lmc_class_a2_canaries import coverage as a2_coverage, design as a2_design
else:
    from roman_lmc_class_scoring import class_scan, holdout_gate
if A3:
    from roman_lmc_class_a3 import Ensemble, discovery as class_scan, evaluate
if A4:
    from roman_lmc_class_a4 import Ensemble, flare_screen
    evaluate = partial(evaluate, flare_scorer=flare_screen)
from roman_lmc_discovery_pixels import save_npz


BENCHMARKS = {
    'WFI01-820': ('wfi01-cadence','820',1.59095854),
    'WFI09-184508': ('WFI09','184508',2.6487312750143217),
    'WFI09-180283': ('WFI09','180283',1.677636),
    'OGLE-LMC-DSCT-08557': ('wfi09-holdout','8959',1.68045),
    'OGLE-LMC-DSCT-08666': ('wfi09-development','6911',2.45834592),
}


def read(name):
    return json.loads((OUT/name).read_text())


class Archive:
    def __init__(self, root=OUT):
        import csv
        self.info = json.loads((root/'ingest.json').read_text())
        self.stars = self.info['stars']
        self.uid_index = {r['star_uid']: i for i,r in enumerate(self.stars)}
        with (root/'star_provenance.csv').open() as stream:
            self.maps = list(csv.DictReader(stream))
        self.by_key = {(r['field'],r['source']):r['star_uid'] for r in self.maps}
        with np.load(root/'canonical.npz') as content:
            self.arrays = {k:content[k] for k in content.files}
        self.offsets = self.arrays['offsets']

    def geometry(self, index):
        return slice(self.offsets[index],self.offsets[index+1])

    def curve(self,index):
        take = self.geometry(index)
        return tuple(self.arrays[k][take] for k in ('t','visit','y','arm'))

    def eligible(self):
        return np.flatnonzero(np.diff(self.offsets)>0)


def a3_flags(ensemble, index):
    _,visits,_,arms = ensemble.archive.curve(index)
    held = arms==1
    return ensemble.flags[:,ensemble.codes(index)[held],visits[held]]


def quiet(curve):
    t,_,y,arms = curve
    fit = arms==0
    if A2:
        diff=adjacent_scatter(t[fit],y[fit])
        scatter=mad(y[fit])
        return (diff is not None and max(diff,scatter)<=.01
                and np.max(abs(y[fit]-np.median(y[fit])))<8*max(.001,diff,scatter))
    noise = red_noise(t[fit],y[fit])
    return (noise is not None and noise['sigma_eff']<=.01
            and np.max(abs(y[fit]-np.median(y[fit])))<8*noise['sigma_eff'])


def dry_run(log, *, root=OUT, ensemble=None):
    a = ensemble.archive if ensemble is not None else Archive(root)
    start = time.monotonic()
    subjects = (('POST-FIT BETA', (residual_beta,periodic_scan)), ('OUT-OF-WINDOW FLARE NOISE',(quiet_flare_noise,flare_scan))) if A2 else (
        ('DEDUPLICATION',(sky_groups,)),('CHRONOLOGICAL SPLIT',(split_hours,)),('SCORING',(class_scan,)),('CANARY',(synthesize,)))
    for title, funcs in subjects:
        source='\n'.join(inspect.getsource(fn).rstrip() for fn in funcs)
        print(f'--- {title} ---\n'+source,flush=True)
    rng = np.random.default_rng(SEED)
    if A3 and ensemble is None:
        ensemble = Ensemble(a)
    audit = ensemble.audit() if A3 and not A4 else None
    if audit is not None:
        write_json(OUT/'common_mode_audit.json',audit)
        log('common_mode_sanity', 'succeeded' if audit['all_associated_peaks_flagged'] else 'failed',
            flagged_visits=audit['flagged_visits'],expected_shared=10,
            all_associated_peaks_flagged=audit['all_associated_peaks_flagged'])
    known = a.by_key['WFI09','180283']
    assert a.by_key['wfi09-development','5025']==known
    if A2:
        from roman_lmc_class_v2_pixels import supports
        visit_ids=np.array([f'V{i:02}' for i in range(24)])
        geometry=np.arange(24,dtype=float)*.1
        arm=np.repeat([0,1],12)
        stub=SimpleNamespace(curve=lambda index:(geometry,np.arange(24),np.cos(2*np.pi*geometry),arm),
                             arrays={'visits':visit_ids})
        trial=dict(index=0,kind='periodic',result=dict(period_h=1.,cos_coef=1.,sin_coef=0.,heldout_phase_free=False))
        high,low,_=supports(stub,trial,set(visit_ids[arm==1]))
        assert len(high)==len(low)==4 and set(high).isdisjoint(low)
        tt=np.arange(24,dtype=float)*.2
        yy=rng.normal(size=len(tt)); yy-=yy.mean()
        angles=tt[:,None]*np.array([2.1]); matrix=np.column_stack((np.cos(angles),np.sin(angles)))
        matrix-=matrix.mean(axis=0)
        q,_=np.linalg.qr(matrix,mode='reduced')
        _,ix=np.unique(np.floor(tt*2),return_inverse=True)
        blocks=np.zeros((ix.max()+1,2)); np.add.at(blocks,ix,q*yy[:,None])
        obs=np.linalg.norm(blocks.sum(0))
        expected=np.count_nonzero(np.linalg.norm(signed_sums(blocks),axis=1)>=obs-1e-12*np.linalg.norm(blocks,axis=1).sum())
        assert exact_vector_null(tt,yy,matrix)['exceedances']==expected
        from roman_lmc_class_io import numpy_json
        finite=json.dumps(np.array([np.float32(.2)]),default=numpy_json,allow_nan=False)
        assert np.isfinite(json.loads(finite)).all()
    eligible = a.eligible()
    quiet_controls = []
    for index in rng.permutation(eligible):
        if quiet(a.curve(index)):
            quiet_controls.append(int(index))
        if len(quiet_controls)==20:
            break
    assert len(quiet_controls)==20, 'The archive lacks 20 discovery-quiet controls'
    others = eligible[~np.isin(eligible,quiet_controls)]
    chosen = [*quiet_controls,*rng.choice(others,180,replace=False)]
    with sqlite3.connect(f'{(root / "progress.sqlite3").as_uri()}?mode=ro', uri=True) as db:
        rows = dict(db.execute('SELECT star_uid,visit_lists_sha256 FROM split_freeze'))
    import hashlib
    shuffled=0
    null_alerts=[]
    for index in chosen:
        t,visit,y,arms = a.curve(index)
        assert len(set(visit))==len(visit)
        assert set(visit[arms==0]).isdisjoint(visit[arms==1])
        bjd = t/24+JD_ZERO
        guard=.25 if A2 and a.stars[index]['rule']=='SHORT_PATCH' else .5
        assert max(bjd[arms==0])+guard/24<=min(bjd[arms==1])
        ids = a.arrays['visits'][visit]
        digest = hashlib.sha256(json.dumps([ids[arms==0].tolist(),ids[arms==1].tolist()]).encode()).hexdigest()
        assert rows[a.stars[index]['star_uid']]==digest
        perm = rng.permutation(len(t))
        v = (t,visit,y,arms)
        w = tuple(arr[perm] for arr in v)
        def score(curve):
            scan = class_scan(*curve)
            return evaluate(*curve,scan,a3_flags(ensemble,index)) if A3 else holdout_gate(*curve,scan)
        first = score(v)
        second = score(w)
        assert first==second, 'The score changed after permuting input rows'
        if index in quiet_controls:
            reshuffled=y.copy()
            for subset in (arms==0,arms==1):
                reshuffled[subset] = rng.permutation(y[subset])
            trial=t,visit,reshuffled,arms
            result=score(trial)
            kinds = ('periodic','dip','flare','reverse') if A3 else ('periodic','flare')
            passing = [k for k in kinds if (result.get(k) or {}).get('passed')]
            if passing:
                assert A4, a.stars[index]['star_uid']
                null_alerts.append(dict(star_uid=a.stars[index]['star_uid'],
                                        alerts={k:result[k] for k in passing}))
            shuffled+=1
    assert shuffled==20, 'The fixed dry-run draw lacks 20 discovery-quiet controls'
    elapsed=time.monotonic()-start
    assert elapsed<30, f'The 200-star assertions took {elapsed:.3f} s'
    write_json(OUT/'dry_run.json',dict(stars=200,shuffled_quiet_stars=shuffled,
                                      passing_periodic_or_flare_nulls=len(null_alerts),
                                      permutation_invariant=True,disjoint_buffered_splits=True,known_merge_uid=known,
                                      elapsed_seconds=elapsed, **({'null_alerts':null_alerts} if A4 else {})))
    log('dry_run_assertions','failed' if null_alerts else 'succeeded',stars=200,shuffle_controls=shuffled,
        elapsed_seconds=elapsed, **({'null_alerts':len(null_alerts)} if A4 else {}))
    return not null_alerts


def noise_and_canary(log):
    a = Archive()
    rng = np.random.default_rng(SEED)
    expected = [a.uid_index[a.by_key[field,source]] for field,source,_ in BENCHMARKS.values()]
    known = [(a.stars[i]['ra_deg'],a.stars[i]['dec_deg']) for i in expected]
    from pathlib import Path
    from roman_lmc_confirmation import archived
    for name in ('zenodo_lmc_1272_v1','zenodo_wfi09_212287_v1'):
        path = Path('/repo/docs/dataset')/name
        build = json.loads(archived(path/'provenance/build.json',path/'SHA256SUMS').read_text())
        known.append((build['ra_deg'],build['dec_deg']))
    vectors = unit_vectors(np.asarray(known))
    candidates = []
    for i in a.eligible():
        star=a.stars[i]
        if np.min(np.linalg.norm(vectors-unit_vectors(np.array([[star['ra_deg'],star['dec_deg']]]))[0],axis=1))<=RADIUS:
            continue
        curve=a.curve(i)
        t,v,y,arms=curve
        if (np.count_nonzero((arms[:-1]==0)&(arms[1:]==0)&(np.diff(t)<5/60))>=12 and quiet(curve)):
            candidates.append(i)
    if len(candidates)<150:
        raise ValueError(f'Only {len(candidates)} eligible discovery-quiet controls for 150 canaries')
    if A2:
        injections=a2_design(a,candidates,rng)
    else:
        injections=[]
        for i,kind in zip(rng.choice(candidates,150,replace=False),np.repeat(('periodic','dip','flare'),50),strict=True):
            t,_,_,arms=a.curve(i)
            signal,truth=synthesize(t,arms,kind,rng)
            injections.append((i,kind,signal,truth))
    info=[]; signals=[]; offsets=[0]
    for i,kind,signal,truth in injections:
        info.append(dict(is_canary=True,star_uid=a.stars[i]['star_uid'],index=int(i),kind=kind,truth=truth))
        offsets.append(offsets[-1]+len(signal)); signals.append(signal)
    save_npz(OUT/'canary_curves.npz',offsets=np.array(offsets),signal=np.concatenate(signals))
    write_json(OUT/'canary_freeze.json',dict(seed=SEED,quiet_candidates=len(candidates),star_members=info,
                                          archive_sha256=sha(OUT/'canonical.npz'),canary_sha256=sha(OUT/'canary_curves.npz')))
    log('canary_freeze','succeeded',selected=len(info),eligible_quiet=len(candidates))


def iter_curves(a):
    freeze = read('canary_freeze.json')
    if sha(OUT/'canonical.npz')!=freeze['archive_sha256'] or sha(OUT/'canary_curves.npz')!=freeze['canary_sha256']:
        raise ValueError('The canonical time series or locked canary injections changed')
    for index in a.eligible():
        yield dict(index=int(index),star_uid=a.stars[index]['star_uid'],is_canary=False),a.curve(index)
    with np.load(OUT/'canary_curves.npz') as f:
        offsets,signal=f['offsets'],f['signal']
    for j, row in enumerate(freeze['star_members']):
        t,visit,y,arms=a.curve(row['index'])
        yield row,(t,visit,y+signal[offsets[j]:offsets[j+1]],arms)


def scan(log):
    a = Archive()
    outcomes=[]
    for row,curve in iter_curves(a):
        outcomes.append(dict(**row, scan=class_scan(*curve)))
    write_json(OUT/'discovery_scores.json',outcomes)
    log('discovery_scored','succeeded',real=len(outcomes)-150,canaries=150,sha256=sha(OUT/'discovery_scores.json'))


def matches_canary(row, curve, result):
    t,v,y,arms=curve
    t=t-t[0]
    expected=row['truth']
    kind=row['kind']
    if kind=='periodic':
        period=expected['period_h']
        discovery_span=float(np.ptp(t[arms==0]))
        feasible=period<=.45*discovery_span
        matched=bool(result and abs(1/result['period_h']-1/period)<=.5/discovery_span)
    elif kind=='dip':
        delta=lambda x: abs((x-expected['epoch_h']+.5*expected['period_h'])%expected['period_h']-.5*expected['period_h'])
        inside=delta(t)<=.5*expected['duration_h']
        def support(select):
            i=np.flatnonzero(inside & select)
            return len(i)>=5 and any(len(q)>=5 for q in np.split(i,np.flatnonzero((np.diff(i)!=1)|(np.diff(v[i])!=1))+1))
        feasible=support(arms==0) and support(arms==1)
        matched=bool(result and all(delta(result[side]['time'])<=expected['duration_h']/2 for side in ('discovery','holdout')))
    else:
        # Coverage tests the sampled injected event, independent of its measured S/N.
        q=np.flatnonzero((arms==1)&(abs(t-expected['peak_h'])<.5*expected['fwhm_h']))
        feasible=len(q)>=5 and any(len(seen)>=5 for seen in np.split(q,np.flatnonzero(np.diff(v[q])!=1)+1))
        matched=bool(result and abs(result['peak_time']-expected['peak_h'])<=max(.1,.3*expected['fwhm_h']))
    if A2:
        feasible=a2_coverage(t,v,arms,kind,expected)
    return dict(**row,coverage_eligible=feasible,passed_screen=bool(result and result['passed']),
                recovered=bool(result and result['passed'] and matched), result=result)


def gate(log):
    a = Archive()
    models = read('discovery_scores.json')
    real=[];canaries=[]
    ensemble = Ensemble(a) if A3 else None
    flare_trials=[]
    for (row,curve),locked in zip(iter_curves(a),models,strict=True):
        if any(row[k]!=locked[k] for k in ('star_uid','is_canary','index')):
            raise ValueError('Frozen discovery scores and holdout row parity differ')
        metrics=evaluate(*curve,locked['scan'],a3_flags(ensemble,row['index'])) if A3 else holdout_gate(*curve,locked['scan'])
        if row['is_canary']:
            canaries.append(matches_canary(row,curve,metrics.get(row['kind'])))
            if A3 and row['kind']=='flare':
                matches={k:matches_canary(row,curve,v)['recovered'] for k,v in metrics['flare_stages'].items()}
                t,_,_,arms=curve
                targets=np.flatnonzero(arms==1)
                at=np.argmin(abs(t[targets]-t[0]-row['truth']['peak_h']))
                flare_trials.append(dict(star_uid=row['star_uid'],stages=matches,
                                         injected_peak_flagged=bool(a3_flags(ensemble,row['index'])[0,at])))
        else:
            real.append(dict(**row, **metrics))
    counts = Counter(k for r in real for k in ('periodic','dip','flare','reverse') if (r.get(k) or {}).get('passed'))
    summary={}
    for name in ('periodic','dip','flare'):
        trials=[r for r in canaries if r['kind']==name]
        eligible=[r for r in trials if r['coverage_eligible']]
        recovered=sum(r['recovered'] for r in trials)
        covered_recovered=sum(r['recovered'] for r in eligible)
        if A2 and len(eligible)!=50:
            raise ValueError(f'Expected 50 coverage-eligible {name} trials, found {len(eligible)}')
        summary[name]=dict(trials=len(trials),recovered=recovered,recall=recovered/len(trials),
                           coverage_eligible=len(eligible),covered_recovered=covered_recovered,
                           covered_recall=covered_recovered/len(eligible) if eligible else None)
    write_json(OUT/'holdout_scores.json',real)
    write_json(OUT/'canary_recall.json',dict(seed=SEED,recall=summary,trials=canaries,
                                          positive_flare_triggers=counts['flare'],sign_reversed_flare_triggers=counts['reverse']))
    if A3:
        stages=('pre_common_mode','post_common_mode') if A4 else ('pre_asymmetry','pre_common_mode','post_common_mode')
        live={stage:[sum(row[key][stage] is not None for row in real)
                     for key in ('flare_stages','reverse_stages')] for stage in stages}
        write_json(OUT/'flare_veto_counts.json',dict(live=live,canaries=flare_trials,
                   recovery_by_stage={k:sum(r['stages'][k] for r in flare_trials) for k in stages}))
        log('flare_veto_counts','succeeded',**live)
    log('holdout_scored','succeeded',real=len(real),canaries=len(canaries),counts=dict(counts))


def pixels(log):
    from roman_lmc_class_v2_pixels import vet
    vet(log)


def report(log):
    from roman_lmc_class_v2_report import render
    render(log)


STAGES = {'dry_run':dry_run,'noise_and_canary':noise_and_canary,'class_scan':scan,
          'holdout_gate':gate,'pixels_v2':pixels,'report_v2':report}
