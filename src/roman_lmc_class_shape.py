"""Compare smooth and alternating stellar waveforms with the period fixed per target."""
from pathlib import Path
import numpy as np

from roman_lmc_stellar_search import OUT
from roman_lmc_class_review import load
from roman_lmc_class_io import write_json


def compare_shape(t,y,p):
    valid=np.isfinite(y)
    t,y=t[valid],y[valid]
    if len(t)<18:
        return None
    ph=2*np.pi*t/p
    def fit(freq):
        x=np.column_stack([np.ones(len(y))]+[f(ph*h) for h in freq for f in (np.cos,np.sin)])
        if np.linalg.cond(x)>1e4:
            return None,None
        coef=np.linalg.lstsq(x,y,rcond=None)[0]
        return float(len(y)*np.log(np.mean((y-x@coef)**2))+x.shape[1]*np.log(len(y))),coef
    bic,coef=fit([1,2])
    two,_=fit([1,2,.5,1.5])
    if bic is None or two is None:
        return None
    # Fit adjacent troughs around the minimum of the P waveform.
    grid=np.linspace(0,2*np.pi,501)
    wave=sum(coef[1+2*k]*np.cos(grid*(k+1))+coef[2+2*k]*np.sin(grid*(k+1)) for k in range(2))
    theta=grid[np.argmin(wave)]
    cyc=(ph-theta)/(2*np.pi)
    epoch=np.rint(cyc)
    minimum=abs(cyc-epoch)<.12
    odd=minimum&(epoch%2==1)
    even=minimum&~odd
    a,b=y[odd],y[even]
    delta=None
    if min(len(a),len(b))>=4:
        delta=float(np.mean(a)-np.mean(b))
    return dict(n=len(t),double_bic_gain=bic-two,amp=float(np.hypot(*coef[1:3])),
                odd_even_delta=delta,odd=len(a),even=len(b),cycles=float(np.ptp(t)/p))


def shape(record):
    results=[]
    for field in ('WFI09','WFI02','WFI03','WFI04','WFI05','WFI06','wfi09-holdout','wfi09-development','wfi01-cadence'):
        extended=field.startswith('W')
        rows=load('long.json') if extended else load(f'pixels-{field}.json')
        rows=[r for r in rows if r['field']==field and r['kind']=='periodic' and r['score']>3.0]
        with np.load(OUT/(('long-' if extended else '')+field+'.npz')) as f:
            y,t,raw,n,s=[f[k] for k in ('y','t','raw','noise','source')]
        for r in rows:
            i,p=r['i'],r['period']
            assert s[i]==r['source']
            folds=(t<20) if field=='wfi01-cadence' else np.arange(len(t))<len(t)//2
            fit=compare_shape(t,y[:,i],p)
            first=compare_shape(t[folds],y[folds,i],p)
            second=compare_shape(t[~folds],y[~folds,i],p)
            # Compare at a fixed frequency in stars with different positions on this detector.
            phase=t*2*np.pi/p
            design=np.stack([np.cos(phase),np.sin(phase)],axis=1)
            z=np.clip(y/n,-6.,6.)
            z-=np.nanmean(z,axis=0)
            count=np.isfinite(z).sum(0)
            coeff=np.nan_to_num(z).T@design/np.sqrt(np.maximum(1,count[:,None])/2.)
            power=np.linalg.norm(coeff,axis=1)
            other=(count>=.7*count[i])&(s!=s[i])
            matched=power[other]
            assess=dict(field=field,source=r['source'],period=p,combined=fit,first=first,second=second,
                        raw=compare_shape(t,raw[:,i],p),controls=int(other.sum()),
                        controls_as_strong=int(np.sum(matched>=power[i])))
            results.append(assess)
            if extended or r['source'] in (7613,2187,8959,1137):
                print(assess,flush=True)
    write_json(OUT/'shapes.json',results)
    record('waveform_comparison','succeeded',count=len(results))
