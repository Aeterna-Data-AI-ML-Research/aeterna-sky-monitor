"""Targeted v2026.2 audit on the three archived WFI01-820 cohorts."""
import csv
import json
from pathlib import Path
import sys

import numpy as np
from progress import progress_run
from roman_820_audit_pixels import SOURCE, REPEAT, INDEPENDENT, products, cohorts, observations, barycentric
import roman_verification_archive as archive
import roman_verification_followup as follow

WORK=Path('/work/results')
LEDGER=WORK/'execution.sqlite3'


def extract():
    coordinates=archive.read(archive.checked(SOURCE,'provenance/build.json'))
    pos=[coordinates[k] for k in ('ra_deg','dec_deg')]
    c=cohorts()
    ids=[[r['visit'] for r in x] for x in c]
    assert len(set(sum(ids,[])))==sum(len(x) for x in ids)
    files=products()
    assert set(sum(ids,[]))<=set(files)
    r=archive.read(archive.checked(SOURCE,'data/derived/catalog_assessment.json'))
    lpv=next(n['record'] for n in r['surveys']['simbad']['neighbors'] if n['identifier']=='OGLE LMC-LPV-45339')
    sky,names=follow.point_geometry('820',pos)
    sky.append([float(lpv['ra']),float(lpv['dec'])])
    names.append('OGLE-LMC-LPV-45339')
    sealed=dict(ra_deg=pos[0],dec_deg=pos[1],visit_sets=ids,sky=sky,neighbors=names,
                lookback_minutes=[5,30],period_h=1.5909585440661265,
                subpixel_terms='first harmonics in x and y, train on one cohort and test on the other',
                alias_family_indices=list(range(-4,5)),frequency_grid_per_family=257,
                injection_depth=.10,centroid_limit_px=.15)
    archive.dump(WORK/'freeze.json',sealed)
    with progress_run(LEDGER,'820-pixels') as log:
        log('freeze','succeeded',sha256=archive.sha(WORK/'freeze.json'),cohort_counts=list(map(len,ids)))
        wanted=set(sum(ids,[]))
        rec=observations(*pos,sky,wanted,files,log,WORK)
        primary=np.isin([r['visit'] for r in rec],list(wanted))
        clock={r['visit']:r for r in archive.rows(archive.checked(archive.CLOCK,'clock.csv'))}
        ts=[barycentric(r['header'],*pos,clock[r['visit']],r['visit']) for r,keep in zip(rec,primary) if keep]
        np.savez_compressed(WORK/'pixels.npz',visits=[r['visit'] for r in rec],
            data=np.stack([r['data'] for r in rec]),dq=np.stack([r['dq'] for r in rec]),
            cover=np.stack([r['cover'] for r in rec]),origin=np.stack([r['origin'] for r in rec]),
            xy=np.stack([r['xy'] for r in rec]),err=np.stack([r['err'] for r,keep in zip(rec,primary) if keep]),
            science=primary,bjd_hours=ts,roll=np.asarray([r['header']['roll_deg'] for r,keep in zip(rec,primary) if keep],dtype=float))
        log('native_clock','succeeded',visits=len(ts),sha256=archive.sha(WORK/'pixels.npz'))
    archive.dump(WORK/'input_hashes.json',archive.seen)




def read_native(src):
    from contextlib import closing
    import sqlite3
    with closing(sqlite3.connect((src/'execution.sqlite3').resolve().as_uri()+'?mode=ro',uri=True)) as db:
        assert db.execute('PRAGMA integrity_check').fetchall()==[('ok',)]
        details,=db.execute("SELECT details FROM events WHERE stage='native_clock' AND status='succeeded'").fetchone()
    assert json.loads(details)['sha256']==archive.sha(src/'pixels.npz')
    with np.load(src/'pixels.npz') as z:
        return {k:z[k] for k in z.files}


def csv_table(path,rows):
    if not rows:
        return
    with path.open('w',newline='') as f:
        w=csv.DictWriter(f,fieldnames=list(dict.fromkeys(k for r in rows for k in r)))
        w.writeheader()
        w.writerows(rows)


def evidence_group(old_input,name):
    row=archive.read(archive.checked(old_input,name+'.json'))
    del row['sqlite_run_id']
    return row


def audit():
    from roman_820_audit_hygiene import preceding_history, purged_subpixel, shared_waveform, subpixel
    from roman_820_audit_psf import star_catalog, PSF_samples, injection_test
    from roman_820_audit_alias import aliases
    from roman_verification_timing import persistence, waves, fit_linear
    src=Path(sys.argv[2])
    a=read_native(src)
    plan=archive.read(src/'freeze.json')
    # Verify the archived freeze hash against the science execution ledger.
    import sqlite3
    from contextlib import closing
    with closing(sqlite3.connect((src/'execution.sqlite3').resolve().as_uri()+'?mode=ro',uri=True)) as db:
        proof,=db.execute("SELECT details FROM events WHERE stage='freeze' AND status='succeeded'").fetchone()
    assert json.loads(proof)['sha256']==archive.sha(src/'freeze.json')
    prior=Path('outputs/roman-verification-followup/20261212T163500Z/820/input')
    p=plan['period_h']
    pos=plan['sky'][0]
    data=cohorts()
    ids=[[r['visit'] for r in rows] for rows in data]
    assert ids==plan['visit_sets']
    group_map={v:g for g,rows in enumerate(ids) for v in rows}
    flux={}
    shift={}
    for k,rows in enumerate(data):
        for r in rows:
            v=r['visit']
            if k==0:
                y,e=1+float(r['relative_flux']),float(r['error'])
            elif k==1:
                y,e=float(r['relative_flux']),float(r['relative_error'])
                shift[v]=(float(r['dx_px']),float(r['dy_px']))
            else:
                y,e=float(r['target_flux']),float(r['target_error'])
            flux[v]=(y,e)
    science=np.flatnonzero(a['science'])
    visits=a['visits'][science]
    group=np.array([group_map[v] for v in visits])
    t=a['bjd_hours'].copy()
    t-=np.mean(t[group==0])
    y,e=np.array([flux[v] for v in visits]).T
    # Each archived extraction uses a separately normalized aperture method.
    norm=np.median(y[group==0])
    y,e=(y/norm-1)*100,e/norm*100
    coords=a['xy'][science,0]+a['origin'][science]
    plan.update(schema_version='2026.2',candidate_id='WFI01-820',icrs_coords=dict(ra_deg=pos[0],dec_deg=pos[1],epoch_year=2026.),
                key_color_filters=['F106','F213'],lookback_minutes=[5,30],
                psf_reference_radius_px=[45,260],empirical_psf_radius_px=36,psf_reference_min_SNR=40,
                leakage_budget_fraction=.10,clean_history_definition='current target core without saturation or persistence, immediate predecessor covered, no observed saturation in 30 min')
    dest=WORK/'820'
    dest.mkdir()
    archive.dump(dest/'run.json',plan)
    with progress_run(LEDGER,'820-hygiene-PSF-alias-audit') as log:
        log('freeze','succeeded',digest=archive.sha(dest/'run.json'),exposures=len(t))
        clock={r['visit']:r for r in archive.rows(archive.checked(archive.CLOCK,'clock.csv'))}
        history=preceding_history(a,clock,science)
        clean=np.array([r['previous_covered'] is True and r['prior_30_sat']==0 and r['saturation']==0
                        and r['persistence']==0 for r in history])
        for r,g in zip(history,group):
            r['cohort']=int(g)
        csv_table(dest/'history.csv',history)
        summary=[]
        for g in range(3):
            rows=[r for r in history if r['cohort']==g]
            item=dict(cohort=g,visits=len(rows),clean_history_visits=int((clean&(group==g)).sum()),
                      current_flagged={k:sum(r[k]>0 for r in rows) for k in ('saturation','persistence','jumps')},
                      immediate_predecessor_covered=sum(r['previous_covered'] is True for r in rows))
            for lag in (5,30):
                item[f'lookback_{lag}']=dict(expected=sum(r[f'prior_{lag}_expected'] for r in rows),
                   covered=sum(r[f'prior_{lag}_covered'] for r in rows),
                   any_saturation_visits=sum(r[f'prior_{lag}_sat']>0 for r in rows),
                   complete_histories=sum(r[f'prior_{lag}_expected']==r[f'prior_{lag}_covered'] and
                              r[f'prior_{lag}_expected']>0 for r in rows))
            summary.append(item)
        regress=subpixel(t,y,e,coords,p,group)
        purged,correction=purged_subpixel(t,y,e,coords,p,group)
        predecessor=np.array([r['prior_5_max_rate'] if r['prior_5_max_rate'] is not None else np.nan for r in history])
        finite=np.isfinite(predecessor)&(group>0)
        scale=np.median(predecessor[finite])
        delay=np.log1p(predecessor[finite]/scale)
        history_baseline=subpixel(t[finite],y[finite],e[finite],coords[finite],p,group[finite])
        history_regress=subpixel(t[finite],y[finite],e[finite],coords[finite],p,group[finite],delay)
        time={v:t1 for v,t1,g in zip(visits,t,group) if g==1}
        controls=shared_waveform(archive.rows(archive.checked(SOURCE,'data/timeseries/independent_neighbors_and_controls.csv')),time,p)
        log('persistence_and_subpixel','succeeded',groups=summary,subpixel=regress,history_regression=history_regress,
            control_tests=controls['trials'],shared_alerts=controls['adjusted_alerts'])
        filemap=products()
        psfinputs=[filemap[v] for v in ids[0] if v.startswith('0101802001001')]
        n=np.linspace(0,len(psfinputs)-1,12,dtype=int)
        psfinputs=[(psfinputs[i][0],psfinputs[i][2],psfinputs[i][3]) for i in n]
        ref,catalog,rs=star_catalog(Path('tmp/roman-lmc-discovery/wfi01-cadence_pixels.npz'),pos)
        catalogue=archive.read(archive.checked(archive.W,'wfi01-cadence_extraction.json'))
        assert archive.sha(Path('tmp/roman-lmc-discovery/wfi01-cadence_pixels.npz'))==catalogue['checkpoint_sha256']
        psfs,refstat=PSF_samples(psfinputs,ref,catalog,rs,log)
        np.savez_compressed(dest/'empirical_psf.npz',splits=psfs)
        # Prevent near-identical catalog positions of the LPV or other records
        # from competing for the same fitted flux.
        points=np.median(a['xy'][science[group==1]],axis=0)
        select=[0]
        for j in range(1,len(points)):
            if j!=len(points)-1 and np.linalg.norm(points[j]-points[-1])<1.2:
                continue
            if np.min(np.linalg.norm(points[select]-points[j],axis=1))>=1.2 and np.linalg.norm(points[j]-points[0])<38:
                select.append(j)
        names=[plan['neighbors'][k-1] for k in select[1:]]
        err=dict(zip(science,a['err']))
        adj={i:shift.get(str(a['visits'][i]),(0.,0.)) for i in science}
        injection=injection_test(dict(a,xy=a['xy'][:,select,:]),err,science[group==1],psfs,names,adj,log)
        csv_table(dest/'injections.csv',[dict(neighbor=k,**r) for k,v in injection.items() for r in v])
        inj=[]
        for k,r in injection.items():
            n=len(r)
            metrics={}
            if n:
                x=np.abs([q['bleed_pp'] for q in r])
                metrics=dict(median_pp=float(np.median(x)),p95_pp=float(np.quantile(x,.95)),max_pp=float(x.max()),
                             sat=sum(q['core_sat'] for q in r),distance_px=float(np.median([q['distance_px'] for q in r])),
                             core_normalized=sum(q['scale_method']=='neighbor_core_aperture' for q in r))
            inj.append(dict(neighbor=k,model_visits=n,**metrics))
        main=persistence(t[group!=2],y[group!=2],e[group!=2],group[group!=2]==0,[p])
        validation=persistence(t[group!=1],y[group!=1],e[group!=1],group[group!=1]==0,[p])
        phase=aliases(t,y,e,group,p,clean)
        phase_check=aliases(t,y-correction,e,group,p,clean)
        log('alias_propagation','succeeded',families=len(phase['variants'][0]['aliases']),
            groups=phase['variants'][0]['selected_counts'],strict_counts=phase['variants'][1]['selected_counts'])
        phases=phase['variants'][0]['aliases']
        gp=phase['profile']
        best=max(phases,key=lambda r:r['weights']['all'])
        compatible=[r for r in phases if r['weights']['all']>=.05]
        follow_measure=follow.gp_stage('WFI01',gp,t,y,e,group==0,[p],main['coefficients'])
        strict=phase['variants'][1]['aliases']
        follow_measure['alias_hypotheses']=[
           dict(period_hr=r['joint_peak_h'],alias_index_k=r['cycle'],primary_weight=r['weights']['all'],
                strict_mask_weight=s['weights']['all']) for r,s in zip(phases,strict)]
        c=best['training']['predictions'][0]['observed_minus_predicted']
        follow_measure['phase_consistency_cycles']=follow.value(c['center_cycles'],
            (c['delta_interval_68_cycles'][1]-c['delta_interval_68_cycles'][0])/2,'cycles')
        corrected=phase_check['variants'][0]['aliases']
        important=[r for r in corrected if r['weights']['all']>=.05]
        consistent=all(q['within_0p20_cycles']>=.95 for r in compatible+important for q in r['training']['predictions'])
        if gp['converged'] and consistent and not gp['rho_near_mode'] and follow_measure['binary_2p_odd_even_diff_pp'] is not None:
            follow_measure.update(status='PASS')
            follow_measure.pop('reason')
        else:
            follow_measure['reason']='Propagated branch-specific phases with a Matérn-3/2 model. Retained branches include phase-inconsistent or unresolved forecasts.'
        loc=evidence_group(prior,follow.S3)
        baseline_radius=loc['aperture_sweep_amplitude_range_pct']
        worst=max((r['max_pp'] for r in inj if r['model_visits']),default=None)
        near=[r for r in inj if r.get('distance_px',1e3)<=13. or r['neighbor']=='OGLE-LMC-LPV-45339']
        strong_coverage=bool(near and all(r['model_visits']>=len(ids[1]) for r in near)
                             and any(r['neighbor']=='OGLE-LMC-LPV-45339' for r in near))
        loc['neighbor_10pct_injection_bleed_pp']=worst
        loc['strict_mask_check'].update(performed=True,
              shifted_period_hr=max(strict,key=lambda r:r['weights']['all'])['joint_peak_h'],
              alias_cycle_offset=float(max(strict,key=lambda r:r['weights']['all'])['cycle']-best['cycle']))
        if strong_coverage and worst is not None and worst < .10*min(baseline_radius):
            loc.update(status='PASS')
            loc.pop('reason',None)
        else:
            loc['reason']='Empirical wing injections measured neighbor response. The leakage bound or close-neighbor support requirement remains open.'
        hygiene=dict(status='UNAVAILABLE',reason='Native DQ and fixed-pixel illumination were audited. Some predecessor images are missing, and the cross-cohort subpixel regression remains conditional.',
                     time_scale='BJD_TDB_MIDPOINT',bjd_converted_count=len(t),total_exposures_count=len(t),
                     min_edge_margin_px=float(np.min(np.minimum(coords,4096-1-coords))),
                     comparison_stars_shared_power_count=controls['adjusted_alerts'])
        stat0=evidence_group(prior,follow.S0)
        stat0.update(discovery_visit_ids=ids[0],holdout_visit_ids=ids[1]+ids[2],
                    archived_files_verified=len(a['visits']),peak_memory_mib=int(Path('/sys/fs/cgroup/memory.peak').read_text())/2**20)
        stage2=evidence_group(prior,follow.S2)
        # Retain the frozen v2026.2 timing gate on the two original samples.
        # Re-express it on both disjoint holdouts only if both individually pass.
        tests=[main['components'][0]['block_test'],validation['components'][0]['block_test']]
        stage2.update(holdout_exposures=len(ids[1])+len(ids[2]),block_null_tests=tests,
                      null_test_draws=max(q['draws'] for q in tests),null_test_exceedances=max(q['exceedances'] for q in tests))
        if any(q['outcome']!='PASS' for q in tests):
            stage2.update(status='WARN',reason='One of the two disjoint holdout cohorts misses the fixed-phase test.')
        stage2['per_detector_fits'][0]['usable_exposures']=len(t)
        stages={follow.S0:stat0,follow.S1:hygiene,follow.S2:stage2,follow.S3:loc,follow.S4:follow_measure,
                follow.S5:evidence_group(prior,follow.S5),follow.S6:evidence_group(prior,follow.S6)}
        led=dict(persistence=summary,subpixel=regress,purged_subpixel=purged,
                 matched_history_subpixel_baseline=history_baseline,
                 history_and_subpixel=history_regress,comparison_stars=controls,
                 psf_references=refstat,injection=inj,strict_definition=plan['clean_history_definition'],
                 timing=[main,validation],aliases=phase,subpixel_corrected_aliases=phase_check,
                 raw_inputs_sha256=archive.sha(src/'pixels.npz'),
                 timing_header_fallback_count=sum(bool(x.get('header',{}).get('source')) for x in
                    archive.read(src/'images.json') if x['header'] is not None),
                 psf_input_checksums=[dict(product=r['product'],sha256=h) for path,r,h in psfinputs])
        archive.dump(dest/'science.json',led)
        log('comparison','succeeded',sha256=archive.sha(dest/'science.json'),
             gate_stages={k:r['status'] for k,r in stages.items()})
    follow.write_staged_input(dest,stages)
    print('820 audit stages',[(k,v['status']) for k,v in stages.items()],flush=True)



if __name__=='__main__':
    WORK.mkdir(parents=True,exist_ok=True)
    globals()[sys.argv[1]]()
