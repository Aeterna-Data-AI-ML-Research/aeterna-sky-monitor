"""Apply the existing reference-star ridge regression to WFI04-58529."""
from contextlib import closing
from pathlib import Path
import csv
import json
import sqlite3

import numpy as np

from progress import progress_run
from real_photometry import resource_log
from roman_58529_verification import measure_wave
from roman_lmc_class_io import csv_output, write_json
from roman_lmc_confirmation import archived
from roman_lmc_new_leads import design
import roman_lmc_new_leads_analysis as phot
from roman_lmc_night_pixels import predictors
from roman_lmc_night_validation import (
    fit, period_design, predict_ridge, recenter_whitened, rotations, score_batch,
)
from roman_visit_precision import aperture_weights
from roman_dense_cutouts import sha

PRIOR = Path('outputs/roman-lmc-new-leads/20261213T013838Z')
VERIFY = Path('outputs/roman-58529-verification/20261213T020832Z')
OUT = Path('/work/results')
FIELD, SOURCE = 'WFI04', 58529
ARMS = {0:'classical', 1:'linear_ridge', 2:'nonlinear_ridge'}
FOLDS = 4
GUARD_H = .5
TRIALS = 2048
DEPTHS = (0., .005, .0064, .01)
INJECTION_ALPHA = .0125
PHASE_TOLERANCE = .15


def read(path, root=PRIOR):
    return json.loads(archived(root/path, root/'SHA256SUMS').read_text())


def prior_data():
    freeze = read('freeze.json')
    target = next(r for r in freeze['target_list'] if r['field']==FIELD and r['source']==SOURCE)
    cutouts = [r for r in read('cutouts.json')[FIELD] if r['status']=='verified' and r['epoch']=='CAR-166']
    cutouts.sort(key=lambda r:r['utc'])
    table = archived(PRIOR/'WFI04_light_curves.csv', PRIOR/'SHA256SUMS')
    with table.open() as f:
        previous = {r['visit']:r for r in csv.DictReader(f) if r['epoch']=='CAR-166' and r['radius_px']=='3.0'}
    receipt = read('receipt/gate_receipt.json', VERIFY)
    assert receipt['candidate_id']=='WFI04-58529'
    clock = read('input/time_history.json', VERIFY)['clock']
    hours = {r['visit']:r['bjd_hours'] for r in clock}
    visits = [r['visit'] for r in cutouts]
    assert len(visits)==len(set(visits))==70 and set(visits)==set(previous)
    assert not set(visits)&set(target['used'])
    use = np.array([bool(previous[v]['relative_flux'] and previous[v]['relative_error']) for v in visits])
    assert use.sum()==52
    t = np.array([hours[v]-hours[target['used'][0]] for v in visits])
    return target,freeze,cutouts,previous,visits,use,t


def detector_features(frames, positions, worlds, shifts):
    features=np.full((*positions.shape[:2],8),np.nan)
    for i,(frame,(_,origin)) in enumerate(zip(frames,worlds,strict=True)):
        for j,p in enumerate(positions[i]):
            if not np.isfinite(p).all():
                continue
            aperture=aperture_weights(frame,p,3.,allow_masked_wings=True)
            if aperture is not None:
                stamp,_,_,_,_,annulus=aperture
                sky=float(np.median(frame[0][stamp][annulus]))
                invalid=float(frame[3][stamp].mean())
                features[i,j]=predictors(p+origin,shifts[i],sky,invalid)
    return features


def relative_reference_curves(rates, train, excluded=None):
    """Normalize on training visits and use a leave-one-star-out visit gain."""
    keep=rates.copy()
    keep[keep<=0]=np.nan
    if excluded is not None:
        keep[:,excluded]=np.nan
    baseline=np.full(keep.shape[1],np.nan)
    for j,column in enumerate(keep.T):
        valid=train & np.isfinite(column)
        if valid.sum()>=8:
            baseline[j]=np.median(column[valid])
    normalized=keep/baseline
    residual=np.full_like(rates,np.nan)
    for j,column in enumerate(normalized.T):
        support=normalized[:,np.arange(keep.shape[1])!=j]
        usable=np.isfinite(column) & (np.isfinite(support).sum(axis=1)>=3)
        if usable.any():
            residual[usable,j]=column[usable]/np.nanmedian(support[usable],axis=1)-1
    return residual,normalized,baseline


def crossfit(t, folds, ref_flux, features, target_features, ids, record):
    """Run the existing model with purged blocks and leave-one-reference-out validation."""
    estimated={d:np.full(len(t),np.nan) for d in (1,2)}
    scores={d:np.full_like(ref_flux,np.nan) for d in (0,1,2)}
    support=[]
    for k in range(FOLDS):
        test=folds==k
        train=(t<t[test].min()-GUARD_H) | (t>t[test].max()+GUARD_H)
        residual,normalized,baseline=relative_reference_curves(ref_flux,train)
        good=np.isfinite(features).all(axis=2)&np.isfinite(residual)
        use=good&train[:,None]
        predict=test&np.isfinite(target_features).all(axis=1)
        refs=int(np.count_nonzero(use.any(axis=0)))
        if use.sum()<100 or refs<5:
            raise ValueError(f'Fold {k} has insufficient reference-only training support')
        for degree in (1,2):
            estimated[degree][predict]=predict_ridge(features[use],residual[use],target_features[predict],degree)
        val_support=[]
        for j in range(ref_flux.shape[1]):
            # Exclude this star from both the labels and the calibration used
            # for the other stars' training residuals.
            res,others,_=relative_reference_curves(ref_flux,train,excluded=j)
            ok=(np.isfinite(features).all(axis=2)&np.isfinite(res))&train[:,None]
            if ok.sum()<100 or not np.isfinite(baseline[j]):
                continue
            valid=(test&np.isfinite(features[:,j]).all(axis=1)&np.isfinite(normalized[:,j])&
                   (np.isfinite(others).sum(axis=1)>=3))
            if not valid.any():
                continue
            obs=normalized[valid,j]/np.nanmedian(others[valid],axis=1)-1
            scores[0][valid,j]=obs
            for degree in (1,2):
                scores[degree][valid,j]=obs-predict_ridge(features[ok],res[ok],features[valid,j],degree)
            val_support.append(str(ids[j]))
        item=dict(fold=k,training_visits=int(train.sum()),evaluation_visits=int(test.sum()),
                  reference_only_rows=int(use.sum()),training_stars=refs,evaluable_reference_ids=val_support)
        support.append(item)
        record('reference_fold','succeeded',**item)
    references=[]
    for j in range(ref_flux.shape[1]):
        matched=np.logical_and.reduce([np.isfinite(scores[d][:,j]) for d in (0,1,2)])
        if matched.sum()<30:
            continue
        references.append(dict(id=str(ids[j]),matched_visits=int(matched.sum()),
            rms_pp={ARMS[d]:float(100*np.sqrt(np.mean(scores[d][matched,j]**2))) for d in (0,1,2)}))
    if not references:
        raise ValueError('No references have sufficient matched evaluation rows')
    med={name:float(np.median([r['rms_pp'][name] for r in references])) for name in ARMS.values()}
    choice=min((1,2),key=lambda d:med[ARMS[d]])
    # Match the selection policy in roman_lmc_night_validation.validate_correction.
    selected=choice if len(references)>=5 and med[ARMS[choice]]<=.95*med['classical'] else 0
    return estimated,references,med,ARMS[selected],support


def observed(t,y,e,wave,trial,plan):
    test=phot.fixed_score(t,y,e,wave,np.ones((len(t),1)),plan)
    fit_result=measure_wave(t,y,e,trial)
    return dict(test, amplitude_pp=fit_result['amplitude_pp'],amplitude_error_pp=fit_result['amplitude_error_pp'],
                std_after_free_phase_pp=fit_result['residual_pp'])


def injections(t, fluxes, e, period):
    """Paired time-series recovery at a known period with empirical residual rotations."""
    phases=t/period
    groups=np.r_[0,np.cumsum(np.diff(t)>.5)]
    matrix,basis,dof=period_design(phases,e,groups)
    if dof<=0 or np.linalg.matrix_rank(matrix)!=2:
        raise ValueError('The matched visit cadence cannot support the fixed-period injection test')
    angle=np.random.default_rng(1717).uniform(0,2*np.pi,TRIALS)
    true=np.column_stack((np.cos(angle),np.sin(angle)))
    phases_target=(angle/(2*np.pi)) % 1.
    power_table={}
    for label,y in fluxes.items():
        estimate,(values,_,_,_)=fit(phases,y,e,groups)
        resid=values-matrix@np.array(estimate['coefficients'])
        null=recenter_whitened(rotations(resid,groups,TRIALS,np.random.default_rng(1952)),e,groups)
        # Baseline and ML use identical injected phases and residual rotation indices.
        rows=[]
        for amp in DEPTHS:
            samples=null+amp*(true@matrix.T)
            p=score_batch(samples,basis,dof)
            coefficient=samples@np.linalg.pinv(matrix).T
            amplitude=np.linalg.norm(coefficient,axis=1)
            predicted=np.arctan2(coefficient[:,1],coefficient[:,0])/(2*np.pi)
            phase_error=abs((predicted-phases_target+.5)%1-.5)
            hit=(p<INJECTION_ALPHA)&((amp==0)|(phase_error<=PHASE_TOLERANCE))
            rows.append(dict(injected_amplitude_pp=100*amp,events=int(hit.sum()),trials=TRIALS,
                             median_recovered_amplitude_pp=float(100*np.median(amplitude))))
        power_table[label]=rows
    return dict(simulation='Paired time-series injections into within-segment circularly rotated residuals',
                nominal_f_cutoff=INJECTION_ALPHA,phase_tolerance_cycles=PHASE_TOLERANCE,
                segment_lengths=[int(np.sum(groups==k)) for k in np.unique(groups)],results=power_table)


def main():
    OUT.mkdir(parents=True,exist_ok=True)
    target,freeze,rows,previous,visits,use,t=prior_data()
    trial=target['period_h']
    folds=np.zeros(len(t),int)
    for k,index in enumerate(np.array_split(np.arange(len(t)),FOLDS)):
        folds[index]=k
    plan=dict(candidate=f'{FIELD}-{SOURCE}',period_h=trial,alpha=.01,three_test_adjustment=3,
              training='Reference stars only. Four chronological folds, with a 30-minute embargo around each test block.',
              predictor='Existing reference-only linear and nonlinear ridge models, fixed feature map and penalty',
              safety_exclusion_px=7.,target_holdout_visits=[v for v,u in zip(visits,use,strict=True) if u],
              folds=dict(zip(visits,folds.tolist(),strict=True)), guard_h=GUARD_H,
              injected_amplitudes_pp=[100*a for a in DEPTHS],n_injection_trials=TRIALS,
              source_manifest=sha(PRIOR/'SHA256SUMS'),verification_manifest=sha(VERIFY/'SHA256SUMS'),
              ml_source_sha256=sha(Path(__file__).with_name('roman_lmc_night_validation.py')))
    write_json(OUT/'freeze.json',plan)
    with progress_run(OUT/'progress.sqlite3','roman-wfi04-reference-ml') as log:
        log('freeze','succeeded',sha256=sha(OUT/'freeze.json'))
        with resource_log(OUT/'resources.csv',working_set_guard=True) as resources:
            phot.OUT=Path('/acq/results')
            frames,xy,worlds,_=phot.read_scene(rows,target['sky'],FIELD,log)
            sky=phot.reference_stars(frames,xy,worlds)
            raw,error,coords,shifts=phot.measure_flux(frames,xy,worlds,sky)
            classical,formal,_,_,_,_=phot.compare_flux(raw[:,:,1],error[:,:,1])
            saved=np.array([float(previous[v]['relative_flux']) if previous[v]['relative_flux'] else np.nan for v in visits])
            saved_unc=np.array([float(previous[v]['relative_error']) if previous[v]['relative_error'] else np.nan for v in visits])
            assert np.allclose(classical,saved,rtol=0,atol=2e-12,equal_nan=True)
            assert np.allclose(formal,saved_unc,rtol=0,atol=2e-12,equal_nan=True)
            pos=np.concatenate(((xy+shifts)[:,None,:],coords),axis=1)
            features=detector_features(frames,pos,worlds,shifts)
            separation=np.nanmedian(np.linalg.norm(pos[:,1:]-pos[:,:1],axis=2),axis=0)
            refs=np.flatnonzero(separation>=plan['safety_exclusion_px'])
            assert len(refs)>=5
            catalog=[dict(id=str(j+1),ra_deg=float(sky[j,0]),dec_deg=float(sky[j,1]),
                          separation_px=float(separation[j])) for j in refs]
            write_json(OUT/'reference_stars.json',catalog)
            log('reference_geometry','succeeded',matched_classical_visits=int(use.sum()),n_reference_candidates=len(refs),
                sha256=sha(OUT/'reference_stars.json'))
            predictions,passing,median,selected,support=crossfit(t,folds,raw[:,refs+1,1],
                        features[:,refs+1],features[:,0],[c['id'] for c in catalog],log)
            assert all(np.all(np.isfinite(x[use])) for x in predictions.values())
            log('reference_validation','succeeded',eligible=len(passing),median_rms_pp=median,selected=selected)
            wave=design(t,trial,[1.])@np.asarray(target['coeff'])
            series={ARMS[0]:classical[use],**{ARMS[d]:classical[use]-p[use] for d,p in predictions.items()}}
            timing={k:observed(t[use],v,formal[use],wave[use],trial,dict(freeze,family_alpha=.01)) for k,v in series.items()}
            log('matched_observed_signal','succeeded',visits=int(use.sum()),arms=timing)
            recovery=injections(t[use],series,formal[use],trial)
            log('paired_injections','succeeded',trials_per_arm_per_depth=TRIALS,amplitudes=plan['injected_amplitudes_pp'])
            lc=[dict(visit=visits[i],bjd_hours_from_search_origin=t[i],fold=int(folds[i]),relative_error=formal[i],
                     locked_template=wave[i],**{label:vals[k] for label,vals in series.items()})
                for k,i in enumerate(np.flatnonzero(use))]
            csv_output(OUT/'matched_light_curves.csv',lc,fields=list(lc[0]))
        log('resources','succeeded',**resources)
        result=dict(candidate=plan['candidate'],period_h=trial,visits=int(use.sum()),reference_candidates=len(refs),
                    reference_folds=support,reference_validation=passing,median_reference_rms_pp=median,
                    reference_selected_model=selected,timing=timing,injections=recovery,resources=resources)
        write_json(OUT/'comparison.json',result)
        log('comparison_sealed','succeeded',sha256=sha(OUT/'comparison.json'))
        print(json.dumps(dict(references=len(passing),median_rms_pp=median,selected=selected,
                              timing={k:{'rms_pp':v['rms_locked_pp'],'p':v['null']['adjusted_p'],
                                         'amplitude_pp':v['amplitude_pp']} for k,v in timing.items()})),flush=True)
    with closing(sqlite3.connect((OUT/'progress.sqlite3').resolve().as_uri()+'?mode=ro',uri=True)) as db:
        assert db.execute('PRAGMA integrity_check').fetchall()==[('ok',)]
        assert not db.execute('PRAGMA foreign_key_check').fetchall()
    files=sorted(OUT.iterdir())
    (OUT/'SHA256SUMS').write_text(''.join(f'{sha(p)}  {p.name}\n' for p in files if p.is_file()))


if __name__=='__main__':
    main()
