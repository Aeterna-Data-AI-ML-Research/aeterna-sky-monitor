"""Temporal split tests, alternate photometry and signed controls on 438-visit series."""
from pathlib import Path
import csv
import numpy as np
from astropy.timeseries import LombScargle
from roman_lmc_stellar_search import detector_curves, Curves
from roman_lmc_confirmation import archived, dataset_clock
from roman_lmc_discovery_pixels import save_npz
from roman_lmc_class_io import write_json


def sine(t, y, p):
    a = 2*np.pi*t/p
    x = np.column_stack([np.ones(len(t)),np.cos(a),np.sin(a)])
    return x @ np.linalg.lstsq(x,y,rcond=None)[0]


def permutation(t, y, model, seed, fixed=True):
    # Wild sign flips of half-hour chunks retain local correlation.
    _,g = np.unique(np.floor((t-t.min())*2),return_inverse=True)
    if g.max()<5:
        return None
    model = model-model.mean(axis=0)
    q = np.linalg.qr(model)[0]
    v = (y-np.median(y))[:,None]*q
    scores = np.zeros((g.max()+1,q.shape[1]))
    np.add.at(scores,g,v)
    rng=np.random.default_rng(seed)
    signs = rng.choice([-1,1],size=(4096,len(scores)))
    if fixed:
        null = (signs@scores)[:,0]*np.sign(np.dot(q[:,0],model[:,0]))
        real = scores[:,0].sum()*np.sign(np.dot(q[:,0],model[:,0]))
    else:
        null = np.linalg.norm(signs@scores,axis=1)
        real = np.linalg.norm(scores.sum(axis=0))
    return float((1+np.sum(null>=real-1e-10))/4097)


def test(t, y, noise, train, seed):
    valid=np.isfinite(y)
    a,b = train&valid,~train&valid
    if min(a.sum(),b.sum())<35 or np.ptp(t[a])<2.:
        return None
    val = np.clip(y,-6*noise,6*noise)
    freq = np.arange(1/min(6.,np.ptp(t[a])/1.7),1/.45,1/(30*np.ptp(t[a])))
    ls = LombScargle(t[a],val[a])
    f = freq[np.argmax(ls.power(freq,method='chi2'))]
    m = ls.model(t[b],f)
    m -= np.mean(m)
    beta = ls.model_parameters(f)
    amp = float(np.hypot(*beta[1:]))
    s1 = float(np.linalg.norm(ls.model(t[a],f)-np.mean(val[a]))/noise)
    s2 = float(val[b]@m/max(1.e-10,np.linalg.norm(m))/noise)
    if s1<4 or s2<2:
        return None
    second = LombScargle(t[b],val[b]).model_parameters(f)
    rawphase = np.angle(complex(beta[2],beta[1])/complex(second[2],second[1]))/(2*np.pi)
    prob = permutation(t[b],val[b],m[:,None],seed)
    return dict(period=float(1/f),amp=amp,amp2=float(np.hypot(*second[1:])),phase_delta=float(rawphase),
                train=s1,test=s2,score=min(s1,s2),p=prob)


def long(record):
    from roman_lmc_class_search import OUT, METADATA, get_field, prepare, events, box, LONG
    clock=dataset_clock(METADATA)
    result=[]
    for field in LONG:
        c = get_field(field)
        if field in ('WFI01','WFI02','WFI03'):
            c=detector_curves(field,clock)
        if field=='WFI09':
            # Verify the precomputed WCS-centered variant on disjoint star subsets.
            lookup={s:i for i,s in enumerate(c.sources)}
            flux,err=np.full((2,*c.flux.shape),np.nan)
            for role in ('develop','holdout'):
                with np.load(archived(Path(f'/followup/{role}_flux.npz'))) as f:
                    assert np.array_equal(c.visits,f['visits'])
                    idx = [lookup[s] for s in f['source']]
                    rates = f['rates'][list(f['arms']).index('wcs')]
                    flux[:,idx],err[:,idx] = rates[:,0,:],rates[:,1,:]
            c.flux,c.error=flux,err
        raw,err,y,noise,n,ok=prepare(c)
        save_npz(OUT/f'long-{field}.npz',y=y,raw=raw,err=err,noise=noise,t=c.time,source=c.sources,visit=c.visits,sky=c.sky)
        curves = events(c.time,y/noise)
        curves['periodic']=[]
        train = np.arange(len(y))<len(y)//2
        for i in np.flatnonzero(ok):
            r=test(c.time,y[:,i],noise[i],train,1018+int(c.sources[i]))
            if r:
                curves['periodic'].append(dict(i=int(i),**r))
        for kind,rows in curves.items():
            for r in rows:
                i=r['i']
                r.update(kind=kind,field=field,source=int(c.sources[i]),ra=float(c.sky[i,0]),dec=float(c.sky[i,1]),
                         count=int(n[i]),noise=float(noise[i]),crowd=float(c.crowding[i]))
                if kind!='periodic':
                    r.update(visit=str(c.visits[r['start']]),relative_peak=r['peak']*noise[i],
                             relative_mean=r['mean']*noise[i])
                if kind=='dip':
                    r.update(box(c.time,y[:,i]/noise[i],r['start'],r['end']))
                result.append(r)
        info=dict(field=field,usable=int(ok.sum()),noise=float(np.nanmedian(noise)),
                  events={k:len(v) for k,v in curves.items()})
        record('split_search','succeeded',**info)
        print(info)
    write_json(OUT/'long.json',sorted(result,key=lambda r:-r['score']))


def binary_metrics(t,y,p,epoch,width):
    """Compare two separate eclipse depths to one- and two-harmonic alternatives."""
    good = np.isfinite(y)
    t,y=t[good],y[good]
    phase = (t-epoch)/p
    k = np.rint(phase).astype(int)
    a = abs(phase-k)<width/(2*p)
    one=a&(k%2==0)
    two=a&~one
    if min(one.sum(),two.sum())<3:
        return {}
    def reduced(x):
        x = np.column_stack([np.ones(len(y)),*x])
        resid = y-x@np.linalg.lstsq(x,y,rcond=None)[0]
        return len(y)*np.log(np.mean(resid**2))+x.shape[1]*np.log(len(y))
    wave = 2*np.pi*phase
    alt = min(reduced([np.sin(wave),np.cos(wave)]),reduced([np.sin(wave),np.cos(wave),
              np.sin(2*wave),np.cos(2*wave)]))
    d1,d2 = [np.mean(y[~a])-np.mean(y[v]) for v in (one,two)]
    return dict(primary=float(d1),secondary=float(d2),n1=int(one.sum()),n2=int(two.sum()),
                box_adv=float(alt-reduced([one,two])),odd_even_gain=float(reduced([a])-reduced([one,two])))


def extra_visits(rows):
    from roman_lmc_class_search import OUT,METADATA
    clock = dataset_clock(METADATA)
    path=archived(Path('/phase/lead_independent_lightcurves.csv'))
    with path.open() as f:
        extra=list(csv.DictReader(f))
    with np.load(OUT/'long-WFI09.npz') as saved:
        visits=saved['visit']
    out=[]
    for r in rows:
        if r['field']!='WFI09' or r['kind'] not in ('periodic','dip'):
            continue
        period=r.get('period',r.get('box_h'))
        if not period:
            continue
        for detector in ('WFI08','WFI09'):
            records=[x for x in extra if int(x['source'])==r['source'] and x['detector']==detector and x['flux']]
            if len(records)<20:
                continue
            assert not set(visits).intersection(x['visit'] for x in records)
            t=np.array([(clock[x['visit']]['epoch']-clock[visits[0]]['epoch'])/3600 for x in records])
            y=np.array([float(x['flux']) for x in records])
            y=y/np.median(y)-1.
            phase=2*np.pi*t/period
            mat=np.column_stack([np.cos(phase),np.sin(phase)])
            p=permutation(t,y,mat,r['source'],fixed=False)
            coef=np.linalg.lstsq(mat-mat.mean(axis=0),y-y.mean(),rcond=None)[0]
            out.append(dict(source=r['source'],detector=detector,period=period,kind=r['kind'],n=len(y),
                            amp=float(np.linalg.norm(coef)),p=p))
    return out
