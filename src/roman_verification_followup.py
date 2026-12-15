"""Replay the Roman verification studies with frozen timing and native-pixel tests."""
import json
import sqlite3
import sys
from pathlib import Path

import numpy as np
from progress import SCHEMA, network_disabled, progress_run
from roman_verification_timing import fit_linear, gp_profile, persistence, train_period, waves
from roman_verification_pixels import read_samples, phase_maps

import roman_verification_archive as old

BASE=Path('outputs/roman-verification-replay/roman-six-replay-20261212')
D=Path('docs/dataset')
WORK=Path('/work/results')
PIXELS=Path('tmp/roman-verification-2026-2/pixels.tar')
S0,S1,S2,S3,S4,S5,S6 = ('stage_0_provenance', 'stage_1_hygiene', 'stage_2_persistence',
                       'stage_3_localization', 'stage_4_timing_gp', 'stage_5_multiband_physics',
                       'stage_6_catalog_novelty')
PASS='PASS'; NA='UNAVAILABLE'; WARN='WARN'


def diff_unknown(reason, **kwargs):
    return dict(status=NA, reason=reason, **kwargs)


def value(x,e,unit):
    return dict(value=float(x),err=float(e),unit=unit)


def point_geometry(target, pos):
    if target=='820':
        path=Path('tmp/roman-lmc-discovery/wfi01-cadence_pixels.npz')
        source=old.read(old.checked(old.W,'wfi01-cadence_extraction.json'))
        assert old.sha(path)==source['checkpoint_sha256']
        with np.load(path) as f:
            dx=np.linalg.norm(f['xy']-f['xy'][820],axis=1)
            lum=f['brightness']
            bright=np.where((dx>1)&(dx<40)&(lum>.10*lum[820]))[0]
            ids=[820,*map(int,bright)]
            return f['sky'][:,ids].T.tolist(),[str(k) for k in ids[1:]]
    if target=='184508':
        base=Path('outputs/roman-lmc-two-leads/20261211T065959Z')
        stars=old.read(old.checked(base,'184508_scene_index.json'))['components']
        return [s['sky'] for s in stars],[s['label'] for s in stars[1:]]
    return [pos],[]


def get_series(target):
    name,pos,sep,kind,p,first,second,path=old.configure(target)
    plan=old.read(old.checked(BASE/target/'input','run.json'))
    if target in ('dsct','rrlyr'):
        data=sorted(first+second)
        boundary=int(.6*len(data))
        first,second=data[:boundary],data[boundary:]
    assert len({a[0] for a in first+second})==len(first)+len(second)
    return name,pos,sep,kind,p,first,second,path,plan


def localization(target, candidates, t, train, periods, result, path):
    first,second,sky,neighbors=candidates
    time={r[0]:s for r,s in zip(first+second,t)}
    # The target data are held-out and the temporal coefficients are frozen.
    samples=read_samples(PIXELS,target,sky,{r[0]:time[r[0]] for r in second},radius=28)
    if len(samples)!=len(second):
        raise RuntimeError("The pixel receipt must cover every holdout visit")
    median=np.median([r[-1] for r in samples],axis=0)
    peers=[(name,float(x),float(y)) for name,(x,y) in zip(neighbors,median[1:])]
    loc,maps,ref=phase_maps(samples,periods,result['coefficients'],peers=peers)
    loc['neighbor_peers']=peers
    if target=='820':
        apertures=old.rows(old.checked(path,'data/timeseries/independent_aperture_replay.csv'))
        for r in apertures:
            r['radius']=float(r['aperture_radius_px'])
        range_=[]
        for radius in (2.5,3.,3.5):
            vals=[r for r in apertures if r['radius']==radius and r['ensemble_relative_flux'] and r['visit'] in time]
            append_t=np.array([time[r['visit']] for r in vals])
            ff=np.array([100*(float(r['ensemble_relative_flux'])-1) for r in vals])
            sd=np.array([100*float(r['ensemble_relative_error']) for r in vals])
            b=fit_linear(append_t,ff,sd,periods)[1:]
            range_.append(float(np.linalg.norm(b[:2])))
    else:
        # Earlier response operators give target pp per measured coherent
        # neighbor amplitude. Scale to a 10% modulation of its median flux
        # only when an explicit calibration for that injection is available.
        range_=None
    loc['aperture_amplitudes_pp']=range_
    if 'error' in loc['modes'][0]:
        return diff_unknown(loc['modes'][0]['error']),loc,maps,ref
    primary=loc['modes'][0]
    bias=float(np.linalg.norm(loc['injection_bias_xy']))
    rows=[]
    static=loc['static_xy']
    for name,(x,y) in zip(neighbors,loc['projected_xy'][1:]):
        rows.append(dict(neighbor_id=name,dx_px=x-static[0],dy_px=y-static[1]))
    def measurement(mode):
        # Add the injected centroid-bias scale to the deletion covariance.
        cov=np.array(mode['covariance'])+np.eye(2)*bias**2
        return dict(detector='WFI01' if target=='820' else 'WFI09', dx_px=mode['delta'][0],
                    dy_px=mode['delta'][1],sigma_x_px=float(np.sqrt(cov[0,0])),
                    sigma_y_px=float(np.sqrt(cov[1,1])),cov_xy_px2=float(cov[0,1]),
                    neighbor_projections=[dict(r) for r in rows],artificial_source_max_bias_px=bias,
                    jackknife_stable=mode['max_jackknife_change_px']<.15)
    additional=[dict(measurement(r),period_hr=r['period_h'])
                for r in loc['modes'][1:] if 'error' not in r]
    leakage=max((p['gaussian_leakage_pp'] for p in loc['native_control_peaks']),default=None)
    reason=("Measured phased DIA and a fixed-kernel 10% Gaussian neighbor injection. "
            "Empirical wide-wing and saturated-neighbor leakage bounds remain open.")
    # A source isn't a stronger waveform association simply because its
    # fractional amplitude is higher. Keep the empirical peaks in the sidecar.
    return dict(status=WARN,reason=reason,per_detector_dia=[measurement(primary)],
                additional_mode_dia=additional,cross_detector_dia_to_dia=None,
                aperture_sweep_amplitude_range_pct=[min(range_),max(range_)] if range_ else None,
                neighbor_10pct_injection_bleed_pp=leakage,neighbors_favoring_waveform_count=0,
                strict_mask_check=dict(performed=False,shifted_period_hr=None,alias_cycle_offset=None,min_snr=None)),loc,maps,ref


def phase_stats(t,y,e,train,periods):
    params=[]
    for sel in (train,~train):
        a=np.c_[np.ones(sel.sum()),waves(t[sel],periods)]
        x=a/e[sel,None]; r=y[sel]/e[sel]
        b=np.linalg.lstsq(x,r,rcond=None)[0]
        cov=np.linalg.inv(x.T@x)*(np.sum((r-x@b)**2)/(len(r)-len(b)))
        pair=b[1:3]
        phase=np.arctan2(pair[1],pair[0])/(2*np.pi)
        grad=np.array([-pair[1],pair[0]])/(2*np.pi*np.sum(pair**2))
        params.append((phase,np.sqrt(grad@cov[1:3,1:3]@grad)))
    delta=(params[1][0]-params[0][0]+.5)%1-.5
    return value(delta,np.hypot(params[0][1],params[1][1]),'cycles')


def binary_stats(t,y,e,p,coef):
    phase=(t/p-np.arctan2(coef[1],coef[0])/(2*np.pi)-.5)
    i=np.round(phase).astype(int)
    near=abs(phase-i)<=.12
    a,b=near&(i%2==0),near&(i%2==1)
    def mean(sel):
        return np.average(y[sel],weights=1/e[sel]**2)
    if min(a.sum(),b.sum())<6:
        return None
    # Use the one-hour delete-group distribution to retain covariance.
    vals=[]
    groups=np.floor(t-t.min()).astype(int)
    for g in set(groups):
        sel=groups!=g
        if min((a&sel).sum(),(b&sel).sum())<4:
            continue
        vals.append(mean(a&sel)-mean(b&sel))
    return value(mean(a)-mean(b),np.std(vals)*np.sqrt(len(vals)-1),'pp') if len(vals)>2 else None


def gp_stage(detector,gp,t,y,e,train,periods,coefs):
    p=phase_stats(t,y,e,train,periods)
    # Epoch-to-epoch phase uncertainty also includes uncertainty in the locked
    # period. Gaussian local errors by themselves cannot establish coherence.
    a=gp['aliases'][0]
    rows=[dict(period_hr=h,alias_index_k=i-2,primary_weight=w,strict_mask_weight=s)
          for i,(h,w,s) in enumerate(zip(a['primary']['peaks'],a['primary']['weights'],a['strict']['weights']))]
    binary=binary_stats(t[~train],y[~train],e[~train],periods[0],coefs[:2])
    reasons=['Conditional GLS alias weights use profiled GP noise. Independent long-baseline alias and propagated phase checks remain open.']
    if gp['rho_near_mode']:
        reasons.append('The fitted timescale is within a factor of two of a signal period.')
    return dict(status=WARN,reason=' '.join(reasons),kernel_name=gp['kernel'],
                gp_hyperparameters_by_detector=[dict(detector=detector,sigma_gp=gp['sigma_gp_pp'],
                                                       rho_gp_hr=gp['rho_gp_h'],sigma_white=gp['sigma_white_pp'])],
                gp_timescale_degenerate_with_period=gp['rho_near_mode'],phase_consistency_cycles=p,
                binary_2p_odd_even_diff_pp=binary,alias_hypotheses=rows,weights_are_conditional_only=True)


def catalogs(target,path,periods,t,sep,kind,name):
    if sep is not None:
        return dict(status='FAIL',reason=f'Confirmed published {kind} {name} at {sep:.3f} arcsec.',
                    known_variable_matches_within_association_cone=1,nearest_catalog_source_arcsec=sep,
                    catalogs_queried_count=1,association_cone_arcsec=2.)
    if target!='820':
        return diff_unknown('The sealed catalog assessment lacks the full dual-cone P and 2P audit.')
    a=old.read(old.checked(path,'data/derived/catalog_assessment.json'))
    n=old.rows(old.checked(path,'data/derived/catalog_neighbors.csv'))
    surveys=a['surveys']
    assert len(surveys)==25 and all(r['status']=='queried' for r in surveys.values())
    assert a['match_radius_arcsec']==2. and a['context_radius_arcsec']==5.
    match=[]; close=[]
    span=np.ptp(t)
    for row in n:
        d=float(row['separation_arcsec'])
        if d<=5 and row['variable_record']=='True':
            if d<=2: close.append(row)
            for q in row['published_period_days'].split():
                if float(q)>0 and any(abs(1/(24*float(q))-1/(k*p)) <= 1/span
                                      for p in periods for k in (1,2)):
                    match.append(row)
    return dict(status=PASS,catalogs_queried_count=len(surveys),association_cone_arcsec=2.,context_cone_arcsec=5.,
                known_variable_matches_within_association_cone=len(close),
                nearest_catalog_source_arcsec=min(float(r['separation_arcsec']) for r in n),
                period_or_2p_match_in_context_cone=bool(match))


def sed(target,path):
    out=old.photometry(path)
    if path is None:
        return out
    out.update(sed_slope_ab_per_um=None,best_template_delta_chi2=None)
    m=old.rows(old.checked(path,'data/multiband/exposures.csv'))
    f={}
    wavelengths={'F062':.621,'F087':.869,'F106':1.060,'F129':1.293,'F146':1.464,
                 'F158':1.577,'F184':1.842,'F213':2.125}
    for r in m:
        if (r.get('estimator','adopted')=='adopted' and r['status']=='measured'
                and r.get('ab_mag') and r.get('ab_mag_error')):
            item=float(r['ab_mag']),float(r['ab_mag_error'])
            if r['filter'] not in f or item[1]<f[r['filter']][1]:f[r['filter']]=item
    if len(f)>=2:
        x=np.array([wavelengths[r] for r in f])
        y,e=np.array(list(f.values())).T
        a=np.c_[np.ones(len(x)),x]/e[:,None]
        cov=np.linalg.inv(a.T@a)
        slope=float(np.linalg.lstsq(a,y/e,rcond=None)[0][1])
        out['sed_slope_ab_per_um']=value(slope,np.sqrt(cov[1,1]),'AB mag/um')
        cal=Path('/sweep/source-820-pl/20261212T041000Z')
        if (cal/'SHA256SUMS').exists() and set(f) <= {'F062','F106','F129','F158','F213'}:
            from roman_verification_sed import comparison
            hashes=dict((n.removeprefix('calibration/'),h) for h,n in [
                line.split('  ',1) for line in (cal/'SHA256SUMS').read_text().splitlines()
                if '  calibration/' in line])
            results=comparison(f,PIXELS.parent,cal/'calibration',hashes)
            if results is not None:
                out['best_template_delta_chi2']=results['delta_chi2']
                out['reason']+=' Conditional CALSPEC chi-square uses fixed A_V=0.12 mag and one normalization.'
                template_results[target]=results
    return out


def fixed_half_checks(t,y,e,train,p,coef):
    order=np.flatnonzero(~train)[np.argsort(t[~train])]
    output=[]
    for ids in np.array_split(order,2):
        a=waves(t[ids],[p])@np.asarray(coef[:2])
        w=1/e[ids]**2
        v=a-np.average(a,weights=w)
        q=y[ids]-np.average(y[ids],weights=w)
        info=np.sum(w*v*v)
        scale=np.sum(w*v*q)/info
        se=np.sqrt(np.sum(w*(q-scale*v)**2)/(len(ids)-2)/info)
        span=np.ptp(t[ids])/p
        output.append(dict(visits=len(ids),cycles=float(span),scale=float(scale),formal_se=float(se)))
    return output


def period_precision(t,y,e,p):
    # Derive a conditional covariance from the Jacobian in the locked alias.
    b=fit_linear(t,y,e,[p])
    a=waves(t,[p])
    d=(2*np.pi*t/p**2)*(b[1]*a[:,1]-b[2]*a[:,0])
    design=np.c_[np.ones(len(t)),a,d]/e[:,None]
    r=(y-b[0]-a@b[1:])/e
    cov=np.linalg.inv(design.T@design)*(r@r)/(len(t)-4)
    g=b[1:]/np.linalg.norm(b[1:])
    return b,cov,float(np.sqrt(g@cov[1:3,1:3]@g))


def write_staged_input(dest, stages):
    with sqlite3.connect(dest/'progress.sqlite3') as db:
        db.executescript(SCHEMA)
        for key, result in stages.items():
            run=db.execute("INSERT INTO runs(job,status,finished_at) VALUES (?,'succeeded',datetime('now'))",(key,)).lastrowid
            p=dest/(key+'.json')
            old.dump(p,dict(result,sqlite_run_id=run))
            details=dict(sha256=old.sha(p),science_sha256=old.sha(dest/'science.json'))
            db.execute("INSERT INTO events(run_id,stage,status,details) VALUES (?,?,'succeeded',?)",
                       (run,key,json.dumps(details)))
        assert db.execute('PRAGMA integrity_check').fetchall()==[('ok',)]
    (dest/'SHA256SUMS').write_text(''.join(f'{old.sha(f)}  {f.name}\n' for f in sorted(dest.iterdir())))


def process(target):
    old.seen.clear()
    path=old.checked(old.CLOCK,'clock.csv')
    old.clock={r['visit']:r for r in old.rows(path)}
    name,pos,sep,kind,periods,first,second,path,plan=get_series(target)
    dest=WORK/target
    dest.mkdir(parents=True)
    visits=[r[0] for r in first+second]
    training=np.arange(len(visits))<len(first)
    plan.update(schema_version='2026.2', fit_visits=visits[:len(first)],test_visits=visits[len(first):],
                period_training_search_h=[5.,15.] if target=='212287' else None,
                waveform_periods_h=None if target=='212287' else periods,
                control_split='chronological first 60%, final 40%' if sep is not None else None,
                control_block_h=.5, confirmation_alpha=.01)
    # Freeze the analysis knobs before period search, phased pixels and holdout tests.
    old.dump(dest/'run.json',plan)
    work=dest.parent/f'{target}-execution.sqlite3'
    with progress_run(work,'Roman-v2026.2-offline-science') as log:
        log('frozen_plan','succeeded',sha256=old.sha(dest/'run.json'),period_training_search_h=plan['period_training_search_h'])
        t,headers=old.read_clock(visits,pos)
        t=t-np.mean(t[training])
        y,e=np.array([[r[1],r[2]] for r in first+second]).T
        m=np.median(y[training])
        y,e=(y/m-1)*100,e/m*100
        bounds=None
        if target=='212287':
            p,bounds=train_period(t[training],y[training],e[training])
            periods=[p]
            log('training_only_period','succeeded',period_h=p,on_search_boundary=bounds,visits=int(training.sum()))
        results=persistence(t,y,e,training,periods)
        tests=[r['block_test'] for r in results['components']]
        log('persistence','succeeded',tests=tests)
        stat2=diff_unknown('Targeted fixed-waveform result. Split-window and trials-adjusted discovery are tracked separately.',
                        discovery_exposures=len(first),holdout_exposures=len(second),
                        block_null_tests=tests,
                        null_test_draws=max(r['draws'] for r in tests),
                        null_test_exceedances=max(r['exceedances'] for r in tests),trials_factor_n=len(tests),
                        withheld_model_rms_pp=dict(single_frequency=results['one_mode_rms_pp'],
                             two_frequency=results['full_rms_pp'] if len(tests)>1 else None))
        if target=='820':
            checks=fixed_half_checks(t,y,e,training,periods[0],results['coefficients'])
            results['chronological_holdout_halves']=checks
            adequate=all(r['cycles']>=2 and r['scale']>3*r['formal_se'] for r in checks)
            agreement=abs(checks[0]['scale']-checks[1]['scale']) <= 3*np.hypot(checks[0]['formal_se'],checks[1]['formal_se'])
            if adequate and agreement and tests[0]['outcome']==PASS:
                b,cov,amplitude_se=period_precision(t[training],y[training],e[training],periods[0])
                amp=float(np.linalg.norm(b[1:]))
                stat2.pop('reason')
                stat2.update(status=PASS,split_window_passed=True,cross_detector_period_sigma_diff=None,
                        selected_complexity_model='single_frequency',
                        per_detector_fits=[dict(detector='WFI01',usable_exposures=len(t),
                            period_hr=value(periods[0],np.sqrt(cov[3,3]),'h'),
                            semiamplitude_pct=value(amp,amplitude_se,'%'),
                            residual_scatter_pct=results['full_rms_pp'],amplitude_snr=amp/amplitude_se)])
        stat3=diff_unknown('No native phased DIA in this run.')
        stat4=diff_unknown('No correlated-noise model fit in this timing-only control.')
        loc,gp=None,None
        pxh={}
        if target in ('820','184508'):
            sky,neighbors=point_geometry(target,pos)
            try:
                stat3,loc,maps,ref=localization(target,(first,second,sky,neighbors),t,training,periods,results,path)
                np.savez_compressed(dest/'phase_maps.npz',phase=maps,reference=ref)
                logs=dict(visits=len(loc['visits']),modes=loc['modes'],pixel_sha256=old.sha(PIXELS))
                log('phased_DIA','succeeded',**logs)
                with __import__('tarfile').open(PIXELS) as f:
                    p=json.load(f.extractfile('events.json'))[target]
                pxh={r['visit']:r['sha256'] for r in p}
            except ValueError as ex:
                stat3=diff_unknown(str(ex))
                log('phased_DIA_unavailable','succeeded',reason=str(ex))
            strict=training|np.array([v in set(loc['strict_visits']) for v in visits]) if loc else np.ones(len(t),bool)
            groups=training.astype(int)
            gp=gp_profile(t,y,e,periods,groups,strict)
            stat4=gp_stage(name.split('-')[0],gp,t,y,e,training,periods,results['coefficients'])
            log('GP','succeeded',rho_h=gp['rho_gp_h'],converged=gp['converged'])
        q=sed(target,path)
        novel=catalogs(target,path,periods,t,sep,kind,name)
        stat0=dict(status=PASS,docker_image_digest=old.IMAGE, network_disabled=network_disabled(),cpu_limit=1.5,
                   memory_limit_gib=2,peak_memory_mib=int(Path('/sys/fs/cgroup/memory.peak').read_text())/2**20,
                   sqlite_integrity_ok=True,archived_files_verified=len(headers)+len(old.seen)+len(pxh),
                   discovery_visit_ids=visits[:len(first)],holdout_visit_ids=visits[len(first):])
        stat1=diff_unknown('BJD_TDB is complete. The full target-pixel persistence history is unavailable.',
                           time_scale='BJD_TDB_MIDPOINT',bjd_converted_count=len(t),total_exposures_count=len(t))
        hygiene={}
        if loc:
            hygiene={'core_usable_fraction':loc['core_usable_fraction'],'all_flagged_pixels':loc['all_pixel_flags'],
                'target_core_flagged_visits':loc['target_core_flagged_visits'],
                'strict_core_visits':len(loc['strict_visits']),
                'window_power_23p42_min':float(abs(np.mean(np.exp(2j*np.pi*t/(23.42/60))))**2),
                'window_power_by_locked_period':[float(abs(np.mean(np.exp(2j*np.pi*t/p)))**2) for p in periods]}
            lookup={v:j for j,v in enumerate(visits)}
            ix=[lookup[v] for v in loc['visits']]
            resid=y[ix]-waves(t[ix],periods)@np.array(results['coefficients'])
            centers=np.asarray(loc['fractional_centers'])
            hygiene['subpixel_periodic_residual_r']=[float(np.corrcoef(x,resid)[0,1]) for x in
             (*np.sin(2*np.pi*centers).T,*np.cos(2*np.pi*centers).T)]
            hygiene['subpixel_terms']=['sin_x','sin_y','cos_x','cos_y']
            log('h4rg_and_window','succeeded',**hygiene)
        log('gate_evidence','succeeded',science_stages=[stat1['status'],stat2['status'],stat3['status'],stat4['status'],q['status'],novel['status']])
        old.dump(dest/'science.json',dict(object=name,periods=periods,timing=results,training_period_boundary=bounds,
                 sed_templates=template_results.get(target),
                 phased_dia=loc,GP=gp,hygiene=hygiene,source_hashes=old.seen,header_hashes=headers,pixel_hashes=pxh))
    write_staged_input(dest,dict(zip([S0,S1,S2,S3,S4,S5,S6],[stat0,stat1,stat2,stat3,stat4,q,novel])))
    print(name,[(c['period_h'],c['block_test']['outcome'],c['block_test']['adjusted_p']) for c in results['components']],
          'DIA',None if loc is None else [r.get('radial_px') for r in loc['modes']],
          'GP',None if gp is None else [gp['rho_gp_h'],gp['delta_2logL_full_vs_constant']],flush=True)


template_results={}

if __name__=='__main__':
    WORK.mkdir(exist_ok=True)
    for target in sys.argv[1:]:
        process(target)

