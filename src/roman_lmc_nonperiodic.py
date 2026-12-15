"""Screen archived Roman LMC photometry for isolated peaks and flux-state changes."""
from collections import Counter, defaultdict
from pathlib import Path
import warnings
import csv
from functools import lru_cache
import json
import math

import numpy as np
from astropy.timeseries import LombScargle
from photutils.psf import ImagePSF
from scipy.spatial import cKDTree

from progress import progress_run
from roman_dense_cutouts import sha
from roman_lmc_class_io import write_json
from roman_lmc_class_v2_pixels import load_patch
from roman_lmc_confirmation import crop_stamp
from roman_lmc_discovery_pixels import load
from roman_lmc_offline_differences import localize
from roman_verification_archive import checked, rows

OUT = Path('/output')
ARCHIVE = Path('outputs/roman-lmc-class-search/20261212T112900Z')
PROVENANCE = Path('outputs/roman-lmc-class-search/20261213T174013Z')
REPAIRED_PSF = Path('outputs/roman-lmc-class-search/20261213T184714Z')
PATCHES = ('wfi01-cadence', 'wfi09-development', 'wfi09-holdout', 'wfi09-fresh')
KINDS = ('symmetric_brightening', 'flux_state_change')
SEED = 20261214
BIN_HOURS = .10
PEAK_WIDTH_HOURS = (.20, .34, .56, .82)
STEP_WIDTH_HOURS = (.18, .32)
MIN_DISCOVERY = 7.
MIN_VALIDATION = 5.
MAX_NATIVE = 12
MIN_SNR = 10.
MIN_WINDOW_BINS = 15
MIN_SHOULDER_BINS = 3
# Completely masked stars are excluded by the visit coverage rule.
warnings.filterwarnings('ignore',message='All-NaN slice encountered',category=RuntimeWarning)


def binned(t,y,e):
    visits = np.floor((t-t[0])/BIN_HOURS).astype(int)
    labels = np.unique(visits)
    time,flux,formal = [],[],[]
    for label in labels:
        take=visits==label
        weight=np.where(np.isfinite(y[take])&np.isfinite(e[take])&(e[take]>0),1/e[take]**2,0)
        total=weight.sum(axis=0)
        ok=total>0
        values=np.full(y.shape[1],np.nan)
        errors=values.copy()
        values[ok]=(np.nan_to_num(y[take])*weight).sum(axis=0)[ok]/total[ok]
        errors[ok]=total[ok]**-.5
        time.append(float(np.mean(t[take])))
        flux.append(values)
        formal.append(errors)
    return np.asarray(time),np.asarray(flux),np.asarray(formal),labels,visits


def lens_profile(t,width,center):
    """Normalize the blended point-source/point-lens excess to unit peak."""
    impact=.30
    def excess(u):
        # Stable form of (u²+2)/(u sqrt(u²+4)) - 1.
        u2=u*u
        d=u*np.sqrt(u2+4)
        return 4/(d*(u2+2+d))
    half=np.interp(excess(impact)/2,excess(np.linspace(8,impact,4000)),np.linspace(8,impact,4000))
    crossing=width/(2*math.sqrt(half**2-impact**2))
    u=np.sqrt(impact**2+((t-center)/crossing)**2)
    return excess(u)/excess(impact)


def family(t, kind):
    options=[]
    for center in np.arange(t[0]+.28,t[-1]-.27,.075):
        for width in PEAK_WIDTH_HOURS if kind==KINDS[0] else STEP_WIDTH_HOURS:
            d=t-center
            if kind==KINDS[0]:
                template=lens_profile(t,width,center)
                inside=abs(d)<=max(.10,width*.65)
                left=d < -width*.65
                right=d > width*.65
                if t[0]>center-width or t[-1]<center+width:
                    continue
            else:
                template=.5*(1+np.tanh(2.2*d/width))
                inside=d>width*.7
                left=d < -width*.7
                right=inside
            supports=np.array([left,right,inside])
            if np.count_nonzero(left)<5 or np.count_nonzero(right)<5:
                continue
            options.append((center,width,template,supports))
    if not options:
        return None
    c,w,x,s=zip(*options,strict=True)
    return np.asarray(c),np.asarray(w),np.asarray(x),np.asarray(s,dtype=float)


def normalize_error(y,e):
    """Use an empirical floor per star to limit underestimated formal errors."""
    with np.errstate(invalid='ignore'):
        adjacent=np.diff(y,axis=0)
        high=1.4826*np.nanmedian(abs(adjacent-np.nanmedian(adjacent,axis=0)),axis=0)/np.sqrt(2)
    floor=np.fmax(.003,high)
    return np.fmax(e,floor[None])


def scores(y,e,t,templates,mask):
    """Test unit-amplitude templates after profiling the constant and linear baseline."""
    y,e,x,t=y[mask],e[mask],templates[:,mask],t[mask]
    finite=np.isfinite(y)&np.isfinite(e)&(e>0)
    w=np.where(finite,1/e**2,0.)
    weighted=w*np.nan_to_num(y)
    total=np.maximum(w.sum(axis=0),1.e-12)
    tc=t[:,None]-np.sum(w*t[:,None],axis=0)/total
    power=np.maximum(np.sum(w*tc**2,axis=0),1.e-12)
    trend=np.sum(weighted*tc,axis=0)/power
    proj_weight=x@w
    proj_time=x@(w*tc)
    score=x@weighted-proj_weight*(weighted.sum(axis=0)/total)-proj_time*trend
    info=x**2@w-proj_weight**2/total-proj_time**2/power
    snr=score/np.sqrt(np.maximum(info,1.e-12))
    amp=score/np.maximum(info,1.e-12)
    snr[info<=1.e-12]=0
    amp[info<=1.e-12]=0
    return snr,amp,finite


def competing_models(t,y,e,train,test,shape):
    """Fit all rival hypotheses on discovery bins, then score the untouched bins."""
    good=np.isfinite(y)&np.isfinite(e)&(e>0)
    train=train&good
    test=test&good
    if min(int(train.sum()),int(test.sum()))<5:
        return None
    base=np.c_[np.ones(len(t)),t-t.mean()]
    def evaluate(x):
        beta=np.linalg.lstsq(x[train]/e[train,None],y[train]/e[train],rcond=None)[0]
        res=(y[test]-x[test]@beta)/e[test]
        return float(res@res),beta
    linear,beta=evaluate(base)
    residual=y-base@beta
    freq=np.linspace(1/(2*np.ptp(t)),4.,256)
    ls=LombScargle(t[train],residual[train],e[train])
    p=ls.power(freq,method='chi2')
    top=np.argsort(np.nan_to_num(p,nan=-np.inf))[-4:]
    rivals=[evaluate(np.c_[base,np.sin(2*np.pi*t*f),np.cos(2*np.pi*t*f)])[0] for f in freq[top]]
    event=evaluate(np.c_[base,shape])[0]
    return dict(holdout_improvement_vs_linear=linear-event,
                holdout_improvement_vs_periodic=min(rivals)-event,
                holdout_chi2_event=event,holdout_chi2_linear=linear,
                holdout_chi2_periodic=float(min(rivals)))


def scan(t,y,formal,labels,shape,kind):
    if shape is None:
        return []
    center,width,templates,windows=shape
    e=normalize_error(y,formal)
    train=labels%2==0
    test=~train
    nt,at,gt=scores(y,e,t,templates,train)
    valid_shape=np.ones(nt.shape,bool)
    for j,window in enumerate(windows.transpose(1,0,2)):
        threshold=2 if kind==KINDS[0] and j==2 else MIN_SHOULDER_BINS
        valid_shape &= (window[:,train]@gt >= threshold)
    score=nt if kind==KINDS[0] else abs(nt)
    choose=np.argmax(np.where(valid_shape,score,-np.inf),axis=0)
    columns=np.arange(y.shape[1])
    prelim=valid_shape[choose,columns]&(score[choose,columns]>=MIN_DISCOVERY)
    if not prelim.any():
        return []
    output=[]
    for j in columns[prelim]:
        i=choose[j]
        sign=1 if nt[i,j]>0 else -1
        n,a,g=scores(y[:,j:j+1],e[:,j:j+1],t,templates[i:i+1],test)
        validation=float(n[0,0]*sign)
        amplitude=float(a[0,0])
        target=float(at[i,j])
        coverage=[int((v[test]&g[:,0]).sum()) for v in windows[i].astype(bool)]
        reason='scored'
        if min(coverage[:2])<MIN_SHOULDER_BINS or coverage[2]<(2 if kind==KINDS[0] else 3):
            reason='holdout_coverage'
        elif validation<MIN_VALIDATION:
            reason='holdout_snr'
        elif not .5<=amplitude/target<=2.:
            reason='holdout_amplitude'
        models=None
        if reason=='scored':
            models=competing_models(t,y[:,j],e[:,j],train,test,templates[i])
            if models is None or models['holdout_improvement_vs_linear']<10:
                reason='linear_rival'
            elif models['holdout_improvement_vs_periodic']<4:
                reason='periodic_rival'
        output.append(dict(index=int(j),kind=kind,center_h=float(center[i]),width_h=float(width[i]),sign=sign,
            discovery_snr=float(abs(nt[i,j])),holdout_snr=validation,
            discovery_amplitude_pct=100*target,holdout_amplitude_pct=100*amplitude,
            holdout_coverage=coverage,models=models,screen=reason))
    return output


def controls(rng,t,y,e,labels,shape,kind,available):
    if shape is None or len(available)<12:
        return []
    rng.shuffle(available)
    count=min(36,len(available)//4)
    selection=available[:4*count]
    result=[]
    center,width,templates,windows=shape
    for trial in range(4):
        stems=selection[trial*count:(trial+1)*count]
        sample=y[:,stems].copy()
        errors=e[:,stems]
        frozen=[]
        for j in range(len(stems)):
            if trial==0:
                valid=np.flatnonzero(np.isfinite(sample[:,j]))
                # Rotate inferred residual segments while keeping each light
                # curve's coverage fixed. This is a diagnostic null, not
                # a measured alert rate for all Roman sources.
                curve=sample[valid,j]
                slope,offset=np.polyfit(t[valid]-t[0],curve,1)
                baseline=offset+slope*(t[valid]-t[0])
                chunks=np.array_split(curve-baseline,max(2,len(valid)//3))
                perm=np.concatenate([chunks[k] for k in rng.permutation(len(chunks))])
                sample[valid,j]=baseline+perm
                frozen.append(None)
                continue
            support=windows[:,0]@np.isfinite(sample[:,j])
            support2=windows[:,1]@np.isfinite(sample[:,j])
            choices=np.flatnonzero((support>=6)&(support2>=6))
            if not len(choices):
                frozen.append(None)
                continue
            k=int(rng.choice(choices))
            sign=1 if kind==KINDS[0] else int(rng.choice([-1,1]))
            frozen.append((center[k],width[k],sign))
            sample[:,j]+=sign*(.05,.10,.20)[trial-1]*templates[k]
        detect={r['index']:r for r in scan(t,sample,errors,labels,shape,kind)}
        for j,p in enumerate(frozen):
            found=detect.get(j)
            passed=found is not None and found['screen']=='scored'
            aligned=bool(passed and p is not None and found['sign']==p[2]
                        and abs(found['center_h']-p[0])<=max(.15,.5*p[1]))
            result.append(dict(kind=kind,trial='block_permuted' if trial==0 else 'injection',
                         depth_pct=None if trial==0 else (5,10,20)[trial-1],
                         usable=trial==0 or p is not None,passed=passed,recovered=aligned,
                         failure=None if found is None else found['screen']))
    return result


def native_checks(patch, selected, archive, log):
    if not selected:
        return
    pixels,manifest,paths,kind=load_patch(patch,log)
    if patch=='wfi01-cadence':
        with np.load(checked(REPAIRED_PSF,'wfi01-cadence_psf_support.npz')) as models:
            for arm in ('fitted','truth'):
                pixels[arm]=models[arm]
    models=[ImagePSF(pixels[k],oversampling=4) for k in ('fitted','truth')]
    assert np.array_equal(pixels['visit'],archive['visit'])
    positions=pixels['xy']
    tree=cKDTree(positions)
    actions=defaultdict(list)
    stamps=defaultdict(dict)
    for i,candidate in enumerate(selected):
        c,w=candidate['center_h'],candidate['width_h']
        j=candidate['array_index']
        indices=np.asarray(candidate.pop('indices'))
        t=archive['t'][indices]-c
        use=np.isfinite(archive['y'][indices,j])
        if candidate['kind']==KINDS[0]:
            high=indices[use&(abs(t)<=max(.13,.55*w))]
            left=indices[use&(t<=-max(.14,.85*w))]
            right=indices[use&(t>=max(.14,.85*w))]
            low=np.r_[left[-8:],right[:8]]
        else:
            high=indices[use&(t>=max(.10,w*.7))][:14]
            low=indices[use&(t<=-max(.10,w*.7))][-14:]
        high=high[np.argsort(abs(archive['t'][high]-c))[:16]]
        if candidate['kind']==KINDS[0] and min(len(left),len(right))<3:
            high=np.array([],dtype=int)
        high=np.sort(high)
        candidate['native_stack_sizes']=[len(high),len(low)]
        candidate['native']={}
        candidate['native_status']='insufficient_usable_stamps'
        if min(len(high),len(low))<6:
            continue
        candidate['native_groups']=[high.tolist(),low.tolist()]
        for k in np.r_[high,low]:
            actions[int(k)].append(i)
    for k,group in sorted(actions.items()):
        path=paths[k]
        if sha(path)!=manifest[k]['cutout_sha256']:
            raise ValueError(f'Native checksum changed: {path}')
        image,_,origin=load(path,manifest[k],kind)
        stamps_visit={}
        for i in group:
            source=selected[i]['source']
            if source not in stamps_visit:
                stamp=crop_stamp(image,pixels['centers'][k,source]-origin)
                stamps_visit[source]=None if stamp is None else (*stamp[:3],stamp[3]+origin)
            if stamps_visit[source] is not None:
                stamps[i][k]=stamps_visit[source]
    for i,r in enumerate(selected):
        if 'native_groups' not in r:
            continue
        source=r['source']
        neighbors=sorted((j for j in tree.query_ball_point(positions[source],9)
                          if j!=source and pixels['brightness'][j]>.015*pixels['brightness'][source]),
                         key=lambda j:-pixels['brightness'][j])[:5]
        a,b=r['native_groups']
        r['native_visit_ids']=[[str(archive['visit'][k]) for k in g] for g in (a,b)]
        for name,psf in zip(('fitted','truth'),models,strict=True):
            report,_=localize(stamps[i],a,b,r['sign'],pixels,source,neighbors,psf,audit_pixels=True)
            r['native'][name]=report
        r['native_status']='target_supported_two_psfs' if all(
            result['status']=='target_supported' for result in r['native'].values()) else 'pixel_veto_or_unresolved'
    log('native_localization','succeeded',patch=patch,tested=len(selected),
        counters=dict(Counter(r['native_status'] for r in selected)))


@lru_cache(maxsize=1)
def identities():
    info=rows(checked(PROVENANCE,'star_provenance.csv'))
    return {(r['field'],int(r['source'])):r['star_uid'] for r in info}


def scan_patch(patch,rng, log):
    with np.load(checked(ARCHIVE,f'{patch}.npz')) as f:
        archive={k:f[k] for k in f.files}
    with np.load(Path('/previous')/f'{patch}_pixels.npz') as p:
        meta=json.loads(Path('/evidence',f'{patch}_extraction.json').read_text())
        assert sha(Path('/previous')/f'{patch}_pixels.npz')==meta['checkpoint_sha256']
        assert np.array_equal(p['visit'],archive['visit'])
        source=archive['source'].astype(int)
        flags=p['flags'][:,source]
        saturation=p['saturated'][source]
        context=p['comparison_flags']
        ratio=p['ratio'][source]
    t,values,err=archive['t'],archive['y'],archive['err']
    assert np.all(np.isfinite(t)) and np.all(np.diff(t)>0)
    valid=(flags==0)&~saturation[None,:]&np.isfinite(values)&np.isfinite(err)&(err>0)
    valid &= (context[:,0]<.20)[:,None] & (context[:,1]<.20)[:,None]
    archive['y']=np.where(valid,values,np.nan)
    groups=np.split(np.arange(len(t)),np.flatnonzero(np.diff(t)>.20)+1)
    found,calibration=[],[]
    coverage=dict(patch=patch,stored_stars=len(source),usable_stars=0,windows=[],rated=0)
    eligible=np.zeros(len(source),bool)
    for indices in groups:
        if len(indices)<40 or np.ptp(t[indices])<1.45:
            continue
        this=archive['y'][indices]
        local_err=np.where(np.isfinite(this),err[indices],np.nan)
        time,y,e,labels,_=binned(t[indices],this,local_err)
        if len(time)<MIN_WINDOW_BINS:
            continue
        with np.errstate(invalid='ignore'):
            mederr=np.nanmedian(e,axis=0)
        use=(np.isfinite(y).sum(axis=0)>=.70*len(time))&np.isfinite(ratio)&(ratio<=1.)&(mederr<=1/MIN_SNR)
        keep=np.flatnonzero(use)
        if not len(keep):
            continue
        eligible|=use
        coverage['windows'].append(dict(start_hr=float(time[0]),end_hr=float(time[-1]),bins=len(time),stars=len(keep)))
        for kind in KINDS:
            shapes=family(time,kind)
            trials=scan(time,y[:,keep],e[:,keep],labels,shapes,kind)
            for r in trials:
                j=keep[r.pop('index')]
                r.update(patch=patch,source=int(source[j]),array_index=int(j),ra_deg=float(archive['sky'][j,0]),
                         dec_deg=float(archive['sky'][j,1]),star_uid=identities().get((patch,int(source[j]))),
                         indices=indices.tolist(),nearest_visit=str(archive['visit'][indices[np.argmin(
                             abs(archive['t'][indices]-r['center_h']))]]))
            found.extend(trials)
            # The WFI09 development field is the only calibration field.
            if patch=='wfi09-development':
                rms=normalize_error(y,e)[0]
                available=keep[np.argsort(np.nan_to_num(rms[keep],nan=np.inf))[:min(480,len(keep))]]
                group=controls(rng,time,y,e,labels,shapes,kind,available.copy())
                calibration.extend(group)
    coverage['usable_stars']=int(eligible.sum())
    coverage['rated']=len(found)
    log('archived_photometry_scan','succeeded',**coverage)
    candidates=[r for r in found if r['screen']=='scored']
    return archive,coverage,found,calibration,candidates


def write_csv(path, data):
    if not data:
        return
    with path.open('w',newline='') as f:
        w=csv.DictWriter(f,fieldnames=list(data[0]),lineterminator='\n')
        w.writeheader()
        w.writerows(data)


def summarize_controls(calibration):
    groups=defaultdict(list)
    for r in calibration:
        groups[r['kind'],r['trial'],r['depth_pct']].append(r)
    return [dict(kind=k,trial=trial,depth_pct=p,total=len(g),usable=sum(r['usable'] for r in g),
                 recovered=sum(r['recovered'] for r in g),passed=sum(r['passed'] for r in g))
            for (k,trial,p),g in groups.items()]


def run(log):
    plan=dict(patches=PATCHES,classes=KINDS,seed=SEED,time_bin_minutes=60*BIN_HOURS,
              peak_fwhm_hours=PEAK_WIDTH_HOURS,step_transition_hours=STEP_WIDTH_HOURS,
              min_discovery_snr=MIN_DISCOVERY,min_holdout_snr=MIN_VALIDATION,
              min_holdout_delta_chi2_vs_linear=10,min_holdout_delta_chi2_vs_periodic=4,
              min_bin_snr=MIN_SNR,native_candidate_cap_per_class=MAX_NATIVE)
    write_json(OUT/'search_plan.json',plan)
    log('frozen_plan','succeeded',sha256=sha(OUT/'search_plan.json'))
    rng=np.random.default_rng(SEED)
    cache,coverage,events,calibration,candidates={},[],[],[],[]
    for patch in PATCHES:
        cache[patch],field,rows_,injections,alerts=scan_patch(patch,rng,log)
        coverage.append(field)
        events.extend(rows_)
        calibration.extend(injections)
        candidates.extend(alerts)
    selected=[]
    for kind in KINDS:
        top=sorted((c for c in candidates if c['kind']==kind),
                   key=lambda c:(-min(c['discovery_snr'],c['holdout_snr']),c['patch'],c['source']))
        # One candidate per sky source per class when the archived IDs merge.
        seen=set()
        for row in top:
            key=row['star_uid'] or (row['patch'],row['source'])
            if key in seen:
                continue
            seen.add(key)
            if len(seen)>MAX_NATIVE:
                break
            selected.append(row)
    for patch,d in cache.items():
        native_checks(patch,[r for r in selected if r['patch']==patch],d,log)
    for r in events:
        r.pop('indices',None)
    cal=summarize_controls(calibration)
    write_json(OUT/'alerts.json',events)
    write_json(OUT/'native_vetting.json',selected)
    write_csv(OUT/'injection_and_null_trials.csv',calibration)
    report=dict(patches=coverage,screen_states=dict(Counter(r['screen'] for r in events)),
        kinds={k:dict(discovery_triggers=sum(r['kind']==k for r in events),
                photometric_passes=sum(r['kind']==k for r in candidates),
                shortlisted=sum(r['kind']==k for r in selected),
                localized=sum(r['kind']==k and r['native_status']=='target_supported_two_psfs' for r in selected))
               for k in KINDS},calibration=cal,external_catalog_novelty_verified=False)
    write_json(OUT/'summary.json',report)
    log('summary','succeeded',**report)


if __name__=='__main__':
    OUT.mkdir(exist_ok=True)
    with progress_run(OUT/'progress.sqlite3','Roman-LMC-nonperiodic-screen') as log:
        run(log)
    Path(OUT/'SHA256SUMS').write_text(''.join(f'{sha(p)}  {p.name}\n' for p in sorted(OUT.iterdir()) if p.is_file()))
