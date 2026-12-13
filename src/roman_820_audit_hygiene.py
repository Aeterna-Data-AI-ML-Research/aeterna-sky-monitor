"""Audit source 820 on fixed detector pixels and cross-validated subpixel models."""
import numpy as np
from roman_datamodels import dqflags
from roman_block_null import block_sign_test
from roman_verification_timing import waves


def preceding_history(raw,clock,science_which):
    t=np.array([clock[v]['bjd_tdb'] for v in raw['visits']],dtype=float)*1440
    order=np.argsort(t)
    occ={str(raw['visits'][i]):i for i in order}
    # Use the scheduled calibrated list for the denominator. Looking only at
    # cached images would hide missing exposures in the persistence history.
    rows=sorted((float(r['bjd_tdb'])*1440,v) for v,r in clock.items())
    sched=np.array([t for t,_ in rows])
    vis=[v for _,v in rows]
    yy,xx=np.indices(raw['data'][0].shape)
    sat=int(dqflags.pixel.SATURATED)
    pers=int(dqflags.pixel.PERSISTENCE)
    jump=int(dqflags.pixel.JUMP_DET)
    records=[]
    for i in science_which:
        center=raw['xy'][i,0]
        aperture=np.hypot(xx-center[0],yy-center[1])<=3
        full_x,full_y=xx[aperture]+raw['origin'][i,0],yy[aperture]+raw['origin'][i,1]
        kp=raw['dq'][i][aperture]
        item=dict(visit=str(raw['visits'][i]),pixels=len(kp),
                  saturation=int(np.sum((kp&sat)!=0)),persistence=int(np.sum((kp&pers)!=0)),
                  jumps=int(np.sum((kp&jump)!=0)))
        t0=t[i]
        a,b=np.searchsorted(sched,[t0-30,t0],side='left')
        lags=[];data=[]
        for j in range(a,b):
            lag=t0-sched[j]
            p=occ.get(vis[j])
            if p is None:
                lags.append(lag);data.append((False,False,False,None))
                continue
            x,y=full_x-raw['origin'][p,0],full_y-raw['origin'][p,1]
            contains=(0<=x)&(x<xx.shape[1])&(0<=y)&(y<xx.shape[0])
            if not contains.all() or not raw['cover'][p,y,x].all():
                lags.append(lag);data.append((False,False,False,None))
                continue
            flag=raw['dq'][p,y,x]
            f=raw['data'][p,y,x]
            measured=np.isfinite(f)&(flag==0)
            # Use valid exposure-rate sums as a prior-illumination proxy,
            # retaining saturated intersections independently of measured rates.
            level=float(np.maximum(f[measured],0.).sum()) if measured.any() else None
            lags.append(lag)
            data.append((True,bool((flag&sat).any()),bool((flag&pers).any()),level))
        for lookback in (5,30):
            q=[s for lag,s in zip(lags,data) if lag<=lookback]
            flux=[f for c,_,_,f in q if c and f is not None]
            item.update({f'prior_{lookback}_expected':len(q),
                        f'prior_{lookback}_covered':sum(s[0] for s in q),
                        f'prior_{lookback}_sat':sum(s[1] for s in q),
                        f'prior_{lookback}_persistence':sum(s[2] for s in q),
                        f'prior_{lookback}_max_rate':max(flux,default=None)})
        item['previous_covered']=bool(data[-1][0]) if data else None
        records.append(item)
    return records


def subpixel(t,y,e,xy,period,group,auxiliary=None):
    """Fit shared harmonics on one late cohort and evaluate the other."""
    phase=2*np.pi*xy
    terms=np.c_[np.sin(phase),np.cos(phase)]
    if auxiliary is not None:
        terms=np.c_[terms,auxiliary]
    phase_wave=waves(t,[period])
    results=[]
    for g,h in ((1,2),(2,1)):
        take=(group==g);test=(group==h)
        x=np.c_[np.ones(take.sum()),phase_wave[take],terms[take]]
        b=np.linalg.lstsq(x/e[take,None],y[take]/e[take],rcond=None)[0]
        q=terms[test]@b[-terms.shape[1]:]
        f=np.c_[np.ones(test.sum()),phase_wave[test]]
        v=y[test]
        w=e[test]
        f0=np.linalg.lstsq(f/w[:,None],v/w,rcond=None)[0]
        f1=np.linalg.lstsq(f/w[:,None],(v-q)/w,rcond=None)[0]
        r0=v-f@f0;r1=v-q-f@f1
        results.append(dict(training=g,validation=h,visits=int(test.sum()),coefficient_pp=b[-terms.shape[1]:].tolist(),
            rms_before_pp=float(np.std(r0)),rms_after_pp=float(np.std(r1)),
            amplitude_before_pp=float(np.linalg.norm(f0[1:])),amplitude_after_pp=float(np.linalg.norm(f1[1:])),
            nuisance_peak_to_peak_pp=float(np.ptp(q))))
    return results


def shared_waveform(rows,time,period):
    """Use chronological phase training, then test the reference stars."""
    result=[]
    for source in sorted({r['source'] for r in rows if r['role']=='comparison'}):
        group=sorted([r for r in rows if r['source']==source and r['visit'] in time and r['error'] and r['rate']],
                     key=lambda r:time[r['visit']])
        if len(group)<60:continue
        t=np.array([time[r['visit']] for r in group])
        y=np.array([float(r['rate']) for r in group])
        e=np.array([float(r['error']) for r in group])
        n=len(t)//2
        trials=[]
        for p in (period,2*period,23.42/60):
            w=waves(t,[p])
            x=np.c_[np.ones(n),w[:n]]
            fit=np.linalg.lstsq(x/e[:n,None],y[:n]/e[:n],rcond=None)[0]
            pred=w[n:]@fit[1:]
            wt=1/e[n:]**2
            score=wt*(pred-np.average(pred,weights=wt))*(y[n:]-np.average(y[n:],weights=wt))
            q=block_sign_test(t[n:],score)
            trials.append(dict(period_h=p,amplitude_pp=float(np.linalg.norm(fit[1:])/np.median(y[:n])*100),
                               test=q))
        result.append(dict(source=source,tests=trials))
    count=len(result)*3
    return dict(trials=count,adjusted_alerts=sum(t['test']['p']*count<.01 and
                 t['test']['minimum_adjusted_p']*count<.01 for r in result for t in r['tests']),
                evaluable=sum(t['test']['minimum_adjusted_p']*count<.01 for r in result for t in r['tests']),
                results=result)


def purged_subpixel(t,y,e,xy,period,group,guard_hours=.5):
    """Cross-fit on contiguous late windows with a non-adjacent training set."""
    order=np.argsort(t)
    late=order[group[order]>0]
    phase=2*np.pi*xy
    harmonics=np.c_[np.sin(phase),np.cos(phase)]
    design=np.eye(3)[group]
    wave=waves(t,[period])
    mean=np.c_[design[:,1:],wave*design[:,1,None],wave*design[:,2,None]]
    nuisance=np.c_[mean,harmonics]
    correction=np.zeros(len(t))
    details=[]
    for test in np.array_split(late,3):
        train=(group>0)&((t<t[test].min()-guard_hours)|(t>t[test].max()+guard_hours))
        x=nuisance[train]/e[train,None]
        assert np.linalg.matrix_rank(x)==x.shape[1]
        b=np.linalg.lstsq(x,y[train]/e[train],rcond=None)[0]
        correction[test]=harmonics[test]@b[-4:]
        details.append(dict(start_h=float(t[test].min()),end_h=float(t[test].max()),
                     fit_count=int(train.sum()),test_count=len(test),coefficients_pp=b[-4:].tolist()))
    result=[]
    for g in (1,2):
        indices=group==g
        q=np.c_[np.ones(indices.sum()),wave[indices]]
        ey=e[indices]
        records=[]
        for delta in (0.,correction[indices]):
            flux=y[indices]-delta
            b=np.linalg.lstsq(q/ey[:,None],flux/ey,rcond=None)[0]
            records.append(dict(rms_pp=float(np.std(flux-q@b)),amplitude_pp=float(np.linalg.norm(b[1:]))))
        result.append(dict(cohort=g,before=records[0],after=records[1]))
    return dict(guard_hours=guard_hours,windows=details,results=result), correction

