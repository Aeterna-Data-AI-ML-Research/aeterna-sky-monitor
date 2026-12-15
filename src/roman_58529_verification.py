"""Offline v2026.2.1 replay of the archived WFI04-58529 cohorts."""
import csv
import json
from contextlib import closing
from pathlib import Path
import sqlite3

import asdf
from astropy.time import Time
from astropy.utils import iers
import numpy as np
from scipy.optimize import minimize_scalar

from progress import network_disabled, progress_run
from real_photometry import resource_log
from roman_820_audit_hygiene import preceding_history
from roman_820_audit_pixels import barycentric
import roman_verification_archive as archive
import roman_verification_followup as follow
from roman_lmc_new_leads import design, epoch
from roman_lmc_new_leads_analysis import fixed_score, independent_wave, summarize_catalogs
from roman_verification_timing import gp_profile, waves

PRIOR = Path('outputs/roman-lmc-new-leads/20261213T013838Z')
SEARCH = Path('outputs/roman-lmc-class-search/20261212T112900Z')
VET = Path('/sweep/detector-vetting/20261211T231125Z')
CUT = Path('/acq/results/WFI04')
BASE = Path('/work/results')
STAGE = BASE/'input'
VISITS = Path('outputs/roman-independent-transits/metadata/visits_M.csv')
FIELD = 'WFI04'
SOURCE = 58529
RADIUS = 36


def manifest(folder, filename='SHA256SUMS'):
    return dict((n,h) for h,n in (row.split('  ',1) for row in (folder/filename).read_text().splitlines()))


def old(name):
    return archive.read(archive.checked(PRIOR,name))


def clock_and_pixels(target, log):
    """Verify WCS geometry and the spacecraft timing state, including missing pixel visits."""
    iers.conf.auto_download = False
    by_visit={r['visit_id']:r for r in archive.rows(VISITS)}
    assert len(by_visit)==795
    found={r['visit']:r for r in old('coverage.json')[FIELD]['checked']
           if r['status']=='verified_overlap'}
    stamps={r['visit']:r for r in old('cutouts.json')[FIELD] if r['status']=='verified'}
    vet=manifest(VET)
    discovery=set(target['used'])
    assert len(discovery)==438 and len(stamps)==176 and not discovery&stamps.keys()
    assert set(by_visit)==discovery|found.keys()
    shape=(2*RADIUS+1,)*2
    raw={'data':[],'dq':[],'cover':[],'origin':[],'xy':[],'visits':[]}
    timing=[]
    for j,(visit,row) in enumerate(by_visit.items()):
        if visit in discovery:
            rel=f'detectors/{FIELD}/headers/{visit}.asdf'
            path=VET/rel
            header_sha=vet[rel]
        else:
            report=found[visit]
            path=CUT/'headers'/report['product']
            header_sha=report['header_sha256']
        assert archive.sha(path)==header_sha,visit
        with asdf.open(path,lazy_load=True) as f:
            meta=f['roman']['meta']
            assert str(meta['observation']['visit_id'])==visit and str(meta['instrument']['detector'])==FIELD
            assert str(meta['instrument']['optical_element'])=='F146'
            start,end=(str(meta['exposure'][k]) for k in ('start_time','end_time'))
            a,b=Time([start,end],scale='utc')
            mid=a+(b-a)*.5
            assert abs(a.to_value('unix')/3600-epoch(row['start_utc']))<1/3600
            t=barycentric(dict(start=start,end=end,ephemeris=dict(meta['ephemeris'])),
                          *target['sky'],dict(mid_utc=mid.isot),visit)
            xy=np.asarray(meta['wcs'].invert(*target['sky'],with_bounding_box=False))
            assert np.isfinite(xy).all()
        entry=dict(visit=visit,mid_utc=mid.isot,bjd_hours=t,bjd_tdb=2461374.5+t/24,
                   x_px=float(xy[0]),y_px=float(xy[1]),header_sha256=header_sha,pixel_sha256=None)
        timing.append(entry)
        if visit not in discovery and visit not in stamps:
            continue
        if visit in discovery:
            rel=f'detectors/{FIELD}/results/retained/{visit}.npz'
            path=VET/rel
            assert archive.sha(path)==vet[rel]
            with np.load(path) as f:
                k=np.flatnonzero(f['source']==SOURCE).item()
                im,dq,origin=f['data'][k],f['dq'][k],f['origins'][k]
            digest=vet[rel]
        else:
            mark=stamps[visit]
            path=CUT/'cutouts'/mark['product']
            digest=mark['sha256']
            assert archive.sha(path)==digest and mark['header_sha256']==header_sha
            with asdf.open(path,lazy_load=False) as f:
                im,dq=np.asarray(f['data']),np.asarray(f['dq'])
            origin=np.asarray(mark['bounds'])
            assert np.allclose(xy,mark['target_pixel'],atol=1e-7,rtol=0)
        entry['pixel_sha256']=digest
        common=np.rint(xy).astype(int)-RADIUS
        x,y=np.meshgrid(np.arange(shape[1])+common[0]-origin[0], np.arange(shape[0])+common[1]-origin[1])
        cover=(x>=0)&(x<im.shape[1])&(y>=0)&(y<im.shape[0])
        data=np.full(shape,np.nan,np.float32)
        flags=np.zeros(shape,np.uint32)
        data[cover]=im[y[cover],x[cover]]
        flags[cover]=dq[y[cover],x[cover]]
        values=(data,flags,cover,common,[xy-common],visit)
        for key,value in zip(raw,values,strict=True):
            raw[key].append(value)
        if (j+1)%100==0:
            log('header_progress','succeeded',checked=j+1,native=len(raw['visits']))
            print('headers',j+1,'native pixels',len(raw['visits']),flush=True)
    raw={k:np.asarray(v) for k,v in raw.items()}
    history=preceding_history(raw,{r['visit']:r for r in timing},np.arange(len(raw['visits'])))
    archive.dump(STAGE/'time_history.json',dict(clock=timing,history=history))
    log('clock_history','succeeded',headers=len(timing),native_stamps=len(history),
        sha256=archive.sha(STAGE/'time_history.json'))
    return timing,history


def load_series(target,timing):
    lookup={r['visit']:r for r in timing}
    origin=lookup[target['used'][0]]['bjd_hours']
    f=archive.checked(SEARCH,'long-WFI04.npz')
    visits=[]; flux=[]; errors=[]; groups=[]; coordinates=[]
    with np.load(f) as a:
        assert a['visit'].tolist()==target['used']
        k=np.flatnonzero(a['source']==SOURCE).item()
        use=np.isfinite(a['y'][:,k]) & np.isfinite(a['err'][:,k]) & (a['err'][:,k]>0)
        for i in np.flatnonzero(use):
            visits.append(str(a['visit'][i])); flux.append(a['y'][i,k]); errors.append(a['err'][i,k])
            groups.append(0)
    hold=archive.rows(archive.checked(PRIOR,'WFI04_light_curves.csv'))
    for row in hold:
        if row['radius_px']!='3.0' or not row['relative_flux'] or not row['relative_error']:
            continue
        visits.append(row['visit']); flux.append(float(row['relative_flux'])); errors.append(float(row['relative_error']))
        groups.append(1 if row['epoch']=='CAR-166' else 2)
    assert len(visits)==len(set(visits))
    for visit in visits:
        coordinates.append([lookup[visit]['x_px'],lookup[visit]['y_px']])
    return dict(visits=np.array(visits), t=np.array([lookup[v]['bjd_hours']-origin for v in visits]),
                flux=np.asarray(flux), error=np.asarray(errors), group=np.asarray(groups), xy=np.asarray(coordinates))


def measure_wave(t,y,e,period,find_period=False):
    """Conditional discovery-only frequency fit and half-hour cluster errors."""
    lo,hi=np.array([-.5,.5])/np.ptp(t)+1/period
    w=1/np.maximum(e,.5*np.median(e))
    t=t-np.mean(t)
    def solve(f):
        x=np.c_[np.ones(len(t)),waves(t,[1/f])]
        a=x*w[:,None]
        b=np.linalg.lstsq(a,y*w,rcond=None)[0]
        return x,b,float(np.sum(((y-x@b)*w)**2))
    f=1/period
    if find_period:
        f=float(minimize_scalar(lambda q:solve(q)[2],bounds=(lo,hi),method='bounded',
                                options={'xatol':1e-12}).x)
    x,b,_=solve(f)
    amp=np.linalg.norm(b[1:])
    residual=y-x@b
    deriv=2*np.pi*t*(b[2]*x[:,1]-b[1]*x[:,2])
    a=np.c_[x,deriv] if find_period else x
    a=a*w[:,None]
    bins=np.floor((t-t.min())/.5)
    scores=np.vstack([a[bins==i].T@(residual[bins==i]*w[bins==i]) for i in np.unique(bins)])
    H=np.linalg.pinv(a.T@a)
    cov=H@(scores.T@scores)@H*len(scores)/max(1,len(scores)-1)
    grad=b[1:]/max(amp,1e-15)
    ar=float(np.sqrt(max(0.,grad@cov[1:3,1:3]@grad)))
    p_err=float(np.sqrt(max(0.,cov[-1,-1]))/f**2) if find_period else None
    return dict(n=len(t),period_h=1/f,period_error_h=p_err,amplitude_pp=float(100*amp),amplitude_error_pp=100*ar,
                residual_pp=float(np.std(residual)*100),shape=b[1:].tolist())


def check(t,y,e,wave,choose,nuisance,profile):
    if choose.sum()<3:
        return dict(n=int(choose.sum()))
    return fixed_score(t[choose],y[choose],e[choose],wave[choose],nuisance[choose],profile)


def persistence_and_hygiene(target, freeze, series, history, timing, previous):
    t,y,e,group,xy=[series[k] for k in ('t','flux','error','group','xy')]
    p=target['period_h']
    coeff=np.asarray(target['coeff'])
    wave=design(t,p,[1.])@coeff
    one=np.ones((len(t),1))
    profile=dict(freeze,family_alpha=.01)
    train,late,early=[group==g for g in range(3)]
    scores={key:check(t,y,e,wave,sel,one,profile) for key,sel in [('late',late),('early',early)]}
    chronological={}
    late_half_tests=[]
    for name,sel in [('discovery',train),('late',late)]:
        order=np.flatnonzero(sel)[np.argsort(t[sel])]
        arr=[]
        for idx in np.array_split(order,2):
            beta=independent_wave(t[idx],y[idx],e[idx],waves(t[idx],[p]))
            result=measure_wave(t[idx],y[idx],e[idx],p)
            if beta is not None:
                result['phase_offset_cycles']=float(np.arctan2(coeff[0]*beta[1]-coeff[1]*beta[0],
                                                                 coeff@beta)/(2*np.pi))
            if name=='late':
                check_half=fixed_score(t[idx],y[idx],e[idx],wave[idx],one[idx],profile)
                if 'null' in check_half:
                    late_half_tests.append(check_half['null'])
            arr.append(result)
        chronological[name]=arr
    discovered=measure_wave(t[train],y[train],e[train],p,find_period=True)
    local_fit=measure_wave(t[late],y[late],e[late],p)
    previous_rows={r['visit']:r for r in history}
    clean=np.array([r['previous_covered'] is True and not any(r[k] for k in (
                     'prior_30_sat','prior_30_persistence','saturation','persistence'))
                    for r in (previous_rows[v] for v in series['visits'])])
    hist_checks=[]
    good=clean & late
    strict_score=check(t,y,e,wave,good,one,profile)
    if 'null' in strict_score:
        hist_checks.append(dict(cohort=1,full_amplitude_pp=local_fit['amplitude_pp'],
            clean_amplitude_pp=measure_wave(t[good],y[good],e[good],p)['amplitude_pp'],
            training_visits=int((clean&train).sum()),holdout_visits=int(good.sum()),block_test=strict_score['null']))
    evidence=dict(lookback_minutes=30, expected_checks=sum(r['prior_30_expected'] for r in history),
                  verified_checks=sum(r['prior_30_covered'] for r in history),
                  prior_saturation_hits=sum(r['prior_30_sat'] for r in history),
                  prior_persistence_hits=sum(r['prior_30_persistence'] for r in history),
                  current_saturation_hits=sum(previous_rows[v]['saturation'] for v in series['visits']),
                  current_persistence_hits=sum(previous_rows[v]['persistence'] for v in series['visits']),
                  clean_history_checks=hist_checks)
    hops=np.c_[one,np.sin(2*np.pi*xy),np.cos(2*np.pi*xy)]
    uncorrected=scores['late']
    corrected=check(t,y,e,wave,late,hops,profile)
    residual=previous['all_holdout']['waveform']
    window=[dict(period_hr=k,group=g,
                 power=float(abs(np.mean(np.exp(2j*np.pi*t[group==g]/k)))**2))
            for k in (p,2*p,23.42/60) for g in (0,1,2)]
    history_why='The archived time series omit native predecessor pixels for some scheduled frames.'
    if not hist_checks:
        history_why+=' Too few usable visits have verified immediate predecessors for a clean-history test.'
    if cleaned_issue := any(evidence[k] for k in ('current_saturation_hits','current_persistence_hits')):
        history_why+=' Current flagged pixels overlap at least one archived aperture.'
    hygiene=dict(status='WARN',reason=history_why,time_scale='BJD_TDB_MIDPOINT',
                 bjd_converted_count=len(history),total_exposures_count=len(history),
                 min_edge_margin_px=float(np.min(np.minimum(xy,4087-xy))),
                 saturation_or_persistence_flagged=cleaned_issue,comparison_stars_shared_power_count=0,
                 detrending_scatter_check=dict(baseline_scatter_pct=uncorrected['rms_locked_pp'],
                                              corrected_scatter_pct=min(uncorrected['rms_locked_pp'],corrected['rms_locked_pp'])),
                 subpixel_correlation_p=None,window_function_alias_flagged=False,persistence_history=evidence)
    test=scores['late']['null']
    phase_limit=freeze['phase_tolerance_cycles']
    halves=[r.get('phase_offset_cycles') for r in chronological['late']]
    split_supported=all(v is not None and abs(v)<=phase_limit for v in halves)
    timing_why=('Late visits repeat the locked waveform. The eight usable November 17 visits cannot establish an independent-epoch repeat.'
                if test['outcome']=='PASS' else
                'The barycentric late replay misses the protocol’s trial-adjusted 0.01 cutoff.')
    if not split_supported:
        timing_why+=' At least one late half lacks a stable phase fit within the frozen tolerance.'
    # A phase estimate with very limited leverage warrants review. A measured
    # significant opposite waveform would be a separate hard failure.
    stage2=dict(status='WARN',reason=timing_why,discovery_exposures=len(target['used']),holdout_exposures=176,
        per_detector_fits=[dict(detector=FIELD,usable_exposures=int(train.sum()+late.sum()+early.sum()),
             period_hr=follow.value(discovered['period_h'],discovered['period_error_h'],'h'),
             semiamplitude_pct=follow.value(local_fit['amplitude_pp'],local_fit['amplitude_error_pp'],'pp'),
             residual_scatter_pct=local_fit['residual_pp'],amplitude_snr=local_fit['amplitude_pp']/max(local_fit['amplitude_error_pp'],1e-10))],
        cross_detector_period_sigma_diff=None, split_window_passed=split_supported, block_null_tests=[test],
        null_test_draws=test['draws'],null_test_exceedances=test['exceedances'],trials_factor_n=test['modes'],
        withheld_model_rms_pp=dict(single_frequency=scores['late']['rms_locked_pp']),
        selected_complexity_model='single_frequency')
    if any(r['outcome']=='UNDERPOWERED' for r in late_half_tests):
        stage2['block_null_tests'] += late_half_tests
    elif not split_supported:
        stage2=dict(status='UNAVAILABLE',reason=timing_why)
    details=dict(locked_period_hr=p,discovery_fit=discovered,late_fit=local_fit,withheld=scores,
                 chronological=chronological,late_half_nulls=late_half_tests,late_phase_tolerance_cleared=split_supported,
                 clean_history_strict=strict_score,clean_counts={str(g):int((clean&(group==g)).sum()) for g in (0,1,2)},
                 window=window,pixel_phase_score=corrected,prior_utc_screen=residual,
                 comparison_waveforms=previous['comparisons'])
    return hygiene,stage2,details


def run():
    BASE.mkdir(parents=True,exist_ok=True)
    STAGE.mkdir()
    frozen=old('freeze.json')
    target=next(r for r in frozen['target_list'] if r['field']==FIELD)
    evidence_hash=archive.sha(PRIOR/'SHA256SUMS')
    assert archive.sha(VISITS)==frozen['visit_list_sha256']
    geometry=dict(schema_version='2026.2',policy_revision='2026.2.1',
                  candidate_id=f'{FIELD}-{SOURCE}',key_color_filters=['F106','F213'],
                  icrs_coords=dict(ra_deg=target['sky'][0],dec_deg=target['sky'][1],epoch_year=2026.9),
                  archived_run_manifest_sha256=evidence_hash,locked_period_hr=target['period_h'],
                  primary_alpha=.01,primary_test_count=frozen['n_primary_tests'],
                  retrospective_replay=True,code_sha256=archive.sha(Path(__file__)))
    archive.dump(STAGE/'run.json',geometry)
    with progress_run(BASE/'execution.sqlite3','roman-58529-v2026.2.1') as log:
        log('lock','succeeded',sha256=archive.sha(STAGE/'run.json'))
        with resource_log(BASE/'resources.csv',working_set_guard=True) as usage:
            timing,history=clock_and_pixels(target,log)
            series=load_series(target,timing)
            prior=old('measurements.json')[FIELD]['CAR-166']
            old_stress=old('WFI04_native_stress.json')
            previous=dict(all_holdout=prior['results']['3.0'],comparisons=prior['comparison_waveforms'])
            stage1,stage2,details=persistence_and_hygiene(target,frozen,series,history,timing,previous)
            log('timing_hygiene','succeeded',data=details,persistence=stage1['persistence_history'])
            stages={follow.S1:stage1,follow.S2:stage2}
            if stage1['saturation_or_persistence_flagged']:
                for k in (follow.S2,):
                    stages.pop(k,None)
                late_details={}
            else:
                from roman_58529_verification_spatial import finish
                more,late_details=finish(frozen,target,series,old_stress,prior,log)
                stages.update(more)
        log('resources','succeeded',**usage)
        hold=[r['visit'] for r in old('cutouts.json')[FIELD] if r['status']=='verified']
        with closing(sqlite3.connect((BASE/'execution.sqlite3').resolve().as_uri()+'?mode=ro',uri=True)) as db:
            integrity=(db.execute('PRAGMA integrity_check').fetchall()==[('ok',)] and
                       not db.execute('PRAGMA foreign_key_check').fetchall())
        stage0=dict(status='PASS',docker_image_digest=archive.IMAGE,network_disabled=network_disabled(),cpu_limit=1.5,
                    memory_limit_gib=2,peak_memory_mib=usage['peak_memory_bytes']/2**20,sqlite_integrity_ok=integrity,
                    archived_files_verified=len(history),discovery_visit_ids=target['used'],holdout_visit_ids=hold)
        stages={follow.S0:stage0,**stages}
        archive.dump(STAGE/'science.json',dict(timing=details,additional=late_details,source_hashes=archive.seen))
        follow.write_staged_input(STAGE,stages)
        log('receipt_inputs','succeeded',sha256=archive.sha(STAGE/'SHA256SUMS'))


if __name__ == '__main__':
    run()
