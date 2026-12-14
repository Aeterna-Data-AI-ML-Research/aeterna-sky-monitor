"""WFI08 fixed native wing fit and v2026.2.2 verification replay for 180283."""
from contextlib import closing
from pathlib import Path
import math
import shutil
import sqlite3

import numpy as np
from scipy.stats import f as f_dist

import audit as prior
from roman_lmc_180283_history_diagnostics import explain
from progress import progress_run
import roman_verification_archive as archive
from roman_verification import POLICY_REVISION, STAGES, verify
from roman_verification_followup import write_staged_input
from roman_verification_timing import waves
from roman_block_null import block_sign_test

OUT = Path('/work/results')
PARENT = Path('outputs/roman-180283-verification/20261213T232155Z')
INPUT = PARENT/'input'
LABELS = ('target','near','far','outer_scene_peak')
METHODS = {'fixed_target_wings':1.6,'target_core_plus_neighbor_wings':0.}


def verify_ledger(base, name):
    path=archive.checked(base,name).resolve()
    with closing(sqlite3.connect(path.as_uri()+'?mode=ro&immutable=1',uri=True)) as db:
        assert db.execute('PRAGMA integrity_check').fetchall()==[('ok',)]
        assert not db.execute('PRAGMA foreign_key_check').fetchall()


def native_fit(data,centers,models,method,rmin):
    output=[]
    for i in range(len(data['visit'])):
        image,error,dq=(data[k][i] for k in ('data','err','dq'))
        xy=centers[i]
        cx,cy=np.rint(xy[0]).astype(int)
        region=np.s_[cy-16:cy+17,cx-16:cx+17]
        y,x=np.mgrid[region]
        r=np.hypot(x[:,:,None]-xy[:,0],y[:,:,None]-xy[:,1])
        a,e,q=image[region],error[region],dq[region]
        valid=~prior.frame(a,e,q)[3]
        geometric=(r[:,:,0]>=rmin)&(r[:,:,0]<=18)&(r[:,:,1]>=2.7)&(r[:,:,2]>=2.7)
        keep=valid&geometric
        if keep.sum()<150 or np.count_nonzero(keep&(r[:,:,0]<4.5))<20:
            continue
        x,y=x[keep],y[keep]
        noise=e[keep]
        rate=a[keep]
        sky=np.c_[np.ones(len(x)),(x-cx)/16,(y-cy)/16]
        planes=[np.column_stack([prior.plane(model,x,y,p) for p in xy]) for model in models]
        for split,profiles in enumerate(planes):
            design=np.c_[profiles,sky]
            design/=noise[:,None]
            norm=np.linalg.norm(design,axis=0)
            if np.any(norm<=0):
                continue
            cond=float(np.linalg.cond(design/norm))
            if cond>150:
                continue
            operator=np.linalg.pinv(design)/noise
            beta=operator@rate
            residual=rate/noise-design@beta
            scatter=max(1.,1.4826*np.median(abs(residual-np.median(residual))))
            cov=(operator*noise)@(operator*noise).T*scatter**2
            # Fit one independently trained ePSF and inject the other. With
            # an identical template the linear deblender has exactly zero
            # neighbor response, so that test would be uninformative.
            truth=planes[1-split]
            transfer=operator[:len(xy)]@truth
            if i%12==0:
                probes=(beta[0]*.0219,beta[1]*.1,beta[2]*.1)
                for j,amplitude in enumerate(probes):
                    injected=rate+amplitude*truth[:,j]
                    actual=(operator@injected-beta)[:len(xy)]
                    np.testing.assert_allclose(actual,amplitude*transfer[:,j],atol=2e-8)
            core=r[:,:,0]<=4.5
            wing=geometric&core
            fraction=float(profiles[:,0].sum()/prior.plane(models[split],*np.meshgrid(
                np.arange(cx-16,cx+17),np.arange(cy-16,cy+17)),xy[0]).sum())
            row=dict(visit=str(data['visit'][i]),used_in_aperture=bool(data['used'][i]),method=method,psf=split,
                time_hr=float(data['t'][i]),x_px=float(xy[0,0]),y_px=float(xy[0,1]),
                pixels=int(keep.sum()),target_wing_pixels=int(np.count_nonzero(keep&wing)),
                target_core_bad_pixels=int(np.count_nonzero(core&~valid)),design_condition=cond,
                fitted_throughput=fraction,plane_chi2_per_dof=float(residual@residual/(len(rate)-len(beta))))
            for j,label in enumerate(LABELS):
                row[label+'_flux']=float(beta[j])
                row[label+'_error']=float(np.sqrt(cov[j,j]))
            for j,label in enumerate(LABELS):
                row['target_response_to_'+label]=float(transfer[0,j])
            row.update(near_x=float(xy[1,0]),near_y=float(xy[1,1]),far_x=float(xy[2,0]),far_y=float(xy[2,1]))
            output.append(row)
    return output


def relative_xy(rows):
    xy=np.array([[r['x_px'],r['y_px']] for r in rows])
    return xy-np.rint(xy)+16.


def native_injection(data,period,label,groups):
    """Project the exact cross-ePSF native-pixel injection through photometry."""
    t=np.array([r['time_hr'] for r in data])
    f=np.array([r['target_flux'] for r in data])
    response=np.array([r['target_response_to_'+label] for r in data])
    prediction=waves(t,[period])
    norms={g:float(np.median(f[groups==g])) for g in np.unique(groups)}
    if min(norms.values())<=0:
        return None
    baseline=np.array([norms[g] for g in groups])
    if label=='target':
        norm=np.median(f)
    else:
        norm=np.median([r[label+'_flux'] for r in data])
        if norm<=0:
            return None
    design=np.c_[np.eye(len(norms))[np.searchsorted(np.unique(groups),groups)],
                 prior.nuisance(relative_xy(data)),prediction]
    fit=np.linalg.pinv(design)[-2:]
    leakage=fit@(prediction*(response*norm/baseline)[:,None])
    minimum,maximum=sorted(np.linalg.svd(leakage,compute_uv=False))
    return dict(minimum=float(minimum),maximum=float(maximum),n=len(t),matrix=leakage.tolist(),
        median_native_response=float(np.median(response)))


def fixed_wave(rows, periods, cutoff, flux):
    t=np.array([r['time_hr'] for r in rows])
    y=np.array(flux)
    train=t<cutoff-.5
    test=t>=cutoff
    if train.sum()<25 or test.sum()<20 or np.median(y[train])<=0:
        return None
    y=100*(y/np.median(y[train])-1)
    terms=prior.nuisance(relative_xy(rows))
    result=[]
    for p in periods:
        phase=waves(t,[p])
        design=np.c_[np.ones(len(t)),terms,phase]
        if np.linalg.matrix_rank(design[train])<design.shape[1]:
            return None
        beta=np.linalg.lstsq(design[train],y[train],rcond=None)[0]
        corrected=y[test]-design[test,1:-2]@beta[1:-2]
        predicted=phase[test]@beta[-2:]
        free,_,_=prior.signal_fit(t[test],corrected,p)
        predicted-=predicted.mean()
        corrected-=corrected.mean()
        scale=float(predicted@corrected/(predicted@predicted))
        null=block_sign_test(t[test],predicted*corrected)
        residual=corrected-predicted
        result.append(dict(period_hr=p,training_visits=int(train.sum()),holdout_visits=int(test.sum()),
             training_semiamplitude_pp=float(np.linalg.norm(beta[-2:])),
             holdout_semiamplitude_pp=float(np.linalg.norm(free)),
             signed_holdout_scale=scale,heldout_rms_pp=float(np.std(residual)),
             heldout_null_rms_pp=float(np.std(corrected)),block_test=null))
    return result


def uncertainty_limits(rows,period,label):
    """Compute a phase-free cluster confidence bound for the companion."""
    if len(rows)<35:
        return None
    t=np.array([r['time_hr'] for r in rows])
    f=np.array([r[label+'_flux'] for r in rows])
    err=np.array([r[label+'_error'] for r in rows])
    norm=np.median(f)
    if norm<=0:
        return None
    xy=np.array([[r[label+'_x'],r[label+'_y']] for r in rows])
    terms=prior.nuisance(xy-np.rint(xy)+16)
    x=np.c_[np.ones(len(t)),terms,waves(t,[period])]/err[:,None]
    if np.linalg.matrix_rank(x)<x.shape[1]:
        return None
    op=np.linalg.pinv(x)
    beta=op@(f/err)
    res=f/err-x@beta
    amp=float(np.linalg.norm(beta[-2:]))
    upper=[]
    for width in (.5,1.):
        block=np.floor((t-t.min())/width).astype(int)
        labels=np.unique(block)
        if len(labels)<6:
            continue
        correction=len(labels)/(len(labels)-1)
        influence=np.stack([op[-2:,block==j]@res[block==j] for j in labels])
        eig=np.linalg.eigvalsh((influence.T@influence)*correction)[-1]
        upper.append(dict(width_hr=width,blocks=len(labels),upper_pp=float(
            100*(amp+math.sqrt(max(0.,eig)*2*f_dist.ppf(.95,2,len(labels)-1)))/norm)))
    if not upper:
        return None
    return dict(upper_pp=max(r['upper_pp'] for r in upper),semiamplitude_pp=float(100*amp/norm),block_limits=upper)


def comparisons(fits, field, cutoff, periods, lock, budget):
    match=set(field['visit'][field['used']])
    by_visit={r['visit']:r for r in field['rows']}
    comparisons=[]
    new_limits=[]
    injections=[]
    for method in METHODS:
        for split in (0,1):
            rows=[r for r in fits if r['method']==method and r['psf']==split]
            matched=[r for r in rows if r['visit'] in match]
            assert matched
            arms={
                'aperture_matched':fixed_wave(matched,[lock],cutoff,[float(by_visit[r['visit']]['primary']) for r in matched]),
                'fit_matched':fixed_wave(matched,[lock],cutoff,[r['target_flux'] for r in matched]),
                'fit_all':fixed_wave(rows,[lock],cutoff,[r['target_flux'] for r in rows])}
            for p in periods:
                groups=np.array([r['time_hr']>=cutoff for r in rows],int)
                target_inj=native_injection(rows,p,'target',groups)
                injections.append(dict(method=method,psf=split,period_hr=p,recovery=target_inj))
                for label in prior.NEIGHBORS:
                    bound=uncertainty_limits(rows,p,label)
                    injection=native_injection(rows,p,label,groups)
                    target_connected=target_inj is not None and target_inj['minimum']>0
                    transfer=None if injection is None or not target_connected else injection['maximum']/target_inj['minimum']
                    leak=None if bound is None or transfer is None else bound['upper_pp']*transfer
                    new_limits.append(dict(method=method,psf=split,period_hr=p,neighbor=label,
                        bound=bound,injection=injection,transfer_coeff=transfer,induced_leakage_pp=leak,
                        clears_budget=leak is not None and leak<budget))
            comparisons.append(dict(method=method,psf=split,visits=len(rows),matched=len(matched),
                extra_visits=len(rows)-len(matched),median_throughput=float(np.median([r['fitted_throughput'] for r in rows])),
                median_chi2=float(np.median([r['plane_chi2_per_dof'] for r in rows])),period_tests=arms))
    return comparisons,new_limits,injections


def baseline_leakage(science):
    result=[]
    for row in science['neighbor_limits']:
        if row['period_hr'] not in (1.6844813076960223,):
            continue
        result.extend(dict(neighbor=row['neighbor_id'],period_hr=row['period_hr'],**arm)
                      for arm in row['arms'])
    return result


def classify(comparison, injections, limits, method):
    timing=[]
    for row in comparison:
        if row['method']!=method:
            continue
        aperture,fit=[row['period_tests'][k] for k in ('aperture_matched','fit_matched')]
        if aperture is None or fit is None:
            timing.append(False)
        else:
            a,b=aperture[0],fit[0]
            amp=b['holdout_semiamplitude_pp']/a['holdout_semiamplitude_pp']
            timing.append(b['heldout_rms_pp']<=a['heldout_rms_pp'] and b['signed_holdout_scale']>0
                          and .90<=amp<=1.10)
    injections_ok=all(r['recovery'] is not None and r['recovery']['minimum']>=.90 and r['recovery']['maximum']<=1.10
                      for r in injections if r['method']==method)
    limits_ok=all(r['clears_budget'] for r in limits if r['method']==method)
    return dict(matched_holdout_retained=bool(timing) and all(timing),cross_psf_injections_retained=injections_ok,
                neighbor_leakage_clears=limits_ok)


def main(log):
    verify_ledger(PARENT,'analysis.sqlite3')
    verify_ledger(PARENT/'receipt','progress.sqlite3')
    verify_ledger(INPUT,'progress.sqlite3')
    archive.checked(PARENT,'audit.py')
    parent_receipt=prior.read(PARENT/'receipt','gate_receipt.json')
    stage={k:prior.read(INPUT,k+'.json') for k in STAGES}
    for row in stage.values():
        row.pop('sqlite_run_id')
    plan=prior.read(INPUT,'run.json')
    assert plan['policy_revision']==POLICY_REVISION
    reference=prior.read(INPUT,'science.json')
    canonical=parent_receipt[STAGES[4]]['alias_periods_to_report_hr']
    periods=sorted({r['period_hr'] for r in reference['neighbor_limits']})
    lock=reference['timing']['tests']['components'][0]['period_h']
    budget=.10*stage[STAGES[3]]['target_semiamplitude_pp']
    plan.update(parent_receipt_sha256=archive.sha(PARENT/'receipt/gate_receipt.json'),
        wing_followup=dict(methods={k:{'target_inner_radius_px':v} for k,v in METHODS.items()},
        neighbor_inner_radius_px=2.7,stamp_half_size_px=16,heldout_fractions=[.60,.40],time_guard_hr=.5,
        injected_amplitude_pp=2.19,period_hr=lock,leakage_test_periods_hr=periods,leakage_budget_pp=budget,
        model_selection='Frozen photometry remains the protocol baseline. Evaluate both fixed experimental models on matched visits and both disjoint ePSF directions. No new morphology or holdout target selection.'))
    archive.dump(OUT/'input/run.json',plan)
    log('frozen_wing_test','succeeded',plan_sha256=archive.sha(OUT/'input/run.json'),periods_hr=periods)
    clock={r['visit']:r for r in archive.rows(archive.checked(prior.REVIEW,'clock.csv'))}
    visits=archive.rows(archive.checked(prior.JOINT,'visits.csv'))
    fields={d:prior.load_field(d,clock,visits) for d in prior.BANDS}
    histories=archive.rows(archive.checked(INPUT,'persistence_history.csv'))
    pairs=archive.rows(archive.checked(INPUT,'predecessor_pairs.csv'))
    failure_rows,diagnostic=[],{}
    for detector,data in fields.items():
        result,failed=explain(data,[r for r in histories if r['detector']==detector],
                              [r for r in pairs if r['detector']==detector])
        diagnostic[detector]=result
        failure_rows.extend(failed)
        log('predecessor_failure_attribution','succeeded',detector=detector,findings=result)
    prior.write_csv(OUT/'input/predecessor_failures.csv',failure_rows)
    d=fields['WFI08']
    sky=np.asarray(prior.read(prior.REVIEW,'q_positions.json')[:3])
    scene=prior.read(prior.REVIEW,'scene.json')
    centers=prior.positions_early(d,d['rows'],scene,sky)
    epsf=prior.pack(INPUT,'empirical_psf.npz')['WFI08']
    assert len(epsf)==2 and centers.shape[1]==len(LABELS)
    fit_rows=[]
    for name,radius in METHODS.items():
        result=native_fit(d,centers,epsf,name,radius)
        fit_rows.extend(result)
        log('native_joint_wing_fits','succeeded',arm=name,measurements=len(result))
    prior.write_csv(OUT/'input/wing_photometry.csv',fit_rows)
    base_time=d['t'][d['used']]
    cutoff=float(base_time[int(.60*len(base_time))])
    comparison,limits,injections=comparisons(fit_rows,d,cutoff,periods,lock,budget)
    judgments={method:classify(comparison,injections,limits,method) for method in METHODS}
    log('heldout_and_cross_psf_injections','succeeded',cutoff_bjd_tdb=2461374.5+cutoff/24,checks=judgments)
    table=[dict(method=r['method'],psf=r['psf'],period_hr=r['period_hr'],
        canonical_receipt_frequency=r['period_hr'] in canonical,neighbor=r['neighbor'],
        neighbor_95pct_ul_pp=None if r['bound'] is None else r['bound']['upper_pp'],
        transfer_coeff=r['transfer_coeff'],induced_leakage_pp=r['induced_leakage_pp'],clears_budget=r['clears_budget'])
        for r in limits]
    prior.write_csv(OUT/'input/wing_leakage_limits.csv',table)
    log('wing_leakage_limits','succeeded',trials=len(table),cleared=sum(r['clears_budget'] for r in table))
    stage[STAGES[1]]['reason']+=(
        ' The native DQ autopsy tallies the main WFI08 failure categories in science.json. '
        'The original fixed-coordinate history and coverage criteria were retained.')
    stage[STAGES[2]]['reason']+=(
        ' Both WFI08 joint fits were replayed in an auxiliary chronological comparison; the fixed '
        'WFI09 discovery and holdout test remains the receipt basis.')
    stage[STAGES[3]]['reason']+=(
        ' Experimental WFI08 target-wing and core-plus-neighbor-wing fits are recorded separately '
        'from the adopted aperture limits. The wing tests cannot replace the unresolved morphology and signed-DIA checks.')
    clean_truth_and_timing=any(all(v.values()) for v in judgments.values())
    amended=dict(old_gate_receipt=parent_receipt,history_failure_attribution=diagnostic,
        previous_aperture_leakage_breakdown=baseline_leakage(reference),
        matched_holdout_comparison=comparison, proposed_wing_leakage=limits, proposed_target_injections=injections,
        frozen_choice_checks=judgments,all_experimental_gates_clear_for_any_arm=clean_truth_and_timing,
        heldout_cut_bjd=2461374.5+cutoff/24, adopted_reduction='archived aperture',
        verified_source_hashes=dict(archive.seen))
    stage[STAGES[0]].update(peak_memory_mib=int(Path('/sys/fs/cgroup/memory.peak').read_text())/2**20,
                             archived_files_verified=len(archive.seen),sqlite_integrity_ok=True)
    archive.dump(OUT/'input/science.json',amended)
    write_staged_input(OUT/'input',stage)
    receipt=verify(OUT/'input',OUT/'receipt')
    log('validated_gate_comparison','succeeded',before={k:parent_receipt[k]['status'] for k in STAGES},
        after={k:receipt[k]['status'] for k in STAGES},tier=receipt['stage_7_decision']['tier'],
        receipt_sha256=archive.sha(OUT/'receipt/gate_receipt.json'))


if __name__=='__main__':
    (OUT/'input').mkdir(parents=True)
    with progress_run(OUT/'analysis.sqlite3','Roman-WFI08-180283-fixed-wing-v2026.2.2') as log:
        main(log)
    for name in (Path(__file__).name,'roman_lmc_180283_history_diagnostics.py'):
        shutil.copyfile(Path(__file__).with_name(name),OUT/name)
    (OUT/'SHA256SUMS').write_text(''.join(f'{archive.sha(p)}  {p.relative_to(OUT)}\n'
        for p in sorted(OUT.rglob('*')) if p.is_file()))
