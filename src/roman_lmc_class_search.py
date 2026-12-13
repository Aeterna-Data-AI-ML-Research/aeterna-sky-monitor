"""Exploratory Roman stellar search. Scores are diagnostics, not discovery probabilities."""
import csv
import json
import sys
import warnings
from pathlib import Path

import numpy as np
from astropy.timeseries import BoxLeastSquares
from roman_lmc_class_report import report
from roman_lmc_class_shape import shape
from roman_lmc_class_flares import flare_check, pulse_pixels
from roman_lmc_class_supplement import supplement
from roman_lmc_class_apertures import aperture_check

from roman_lmc_class_io import write_json
from progress import progress_run
from roman_lmc_class_pixels import pixels
from roman_lmc_class_long import long
from roman_lmc_class_review import catalog, repeat, review
from real_photometry import resource_log
from roman_dense_cutouts import sha
from roman_lmc_confirmation import archived, dataset_clock
from roman_lmc_discovery_pixels import PATCHES, FRESH, save_npz
from roman_lmc_stellar_search import patch_curves, Curves, OUT, METADATA, PREVIOUS, DATA, EVIDENCE

PATCH = (*PATCHES, FRESH)
LONG = ('WFI09', 'WFI01', 'WFI02', 'WFI03', 'WFI04', 'WFI05', 'WFI06', 'WFI10')
warnings.filterwarnings('ignore', 'All-NaN slice encountered')
warnings.filterwarnings('ignore', 'Mean of empty slice')


def read(path):
    return json.loads(Path(path).read_text())


def get_field(field):
    if field in PATCH:
        return patch_curves(field)
    if field == 'WFI09':
        freeze = read(archived(Path('/original/holdout_freeze.json')))
        rows = freeze['stars']
        visits = [v['visit'] for v in freeze['visits']]
        with np.load(archived(Path('/original/holdout_flux.npz'))) as f:
            flux, err = f['rates'].transpose(1, 0, 2)
            flux[:, f['saturation'] > 0] = np.nan
    elif field == 'WFI06':
        freeze = read(archived(Path('/precision/precision_freeze.json')))
        rows, visits = freeze['targets'], freeze['search_visits']
        with np.load(archived(Path('/precision/search_photometry.npz'))) as f:
            assert [r['source'] for r in rows] == list(f['sources'])
            flux, err = f['flux'], f['error']
            flux[f['saturation'].astype(bool)] = np.nan
    else:
        root, sums = ('/vet', 'SHA256SUMS') if field in ('WFI04','WFI05') else ('/sweep','RUN_SHA256SUMS')
        folder = Path(root)/'detectors'/field
        lock = read(archived(folder/'cohort_freeze.json', Path(root)/sums))
        rows, visits = lock['targets'], lock['visits']
        flux = np.full((len(visits),len(rows)), np.nan)
        err = flux.copy()
        stars = {r['source']:j for j,r in enumerate(rows)}
        vi = {v:i for i,v in enumerate(visits)}
        path = archived(folder/'results/unmodified_light_curves.csv', Path(root)/sums)
        with path.open() as f:
            for r in csv.DictReader(f):
                if r['flux'] and r['quality_reason']=='accepted' and r['saturation']=='False':
                    i,j = vi[r['visit']],stars[int(r['source'])]
                    flux[i,j],err[i,j] = float(r['flux']),float(r['error'])
    clock = dataset_clock(METADATA)
    t = np.array([clock[v]['epoch'] for v in visits])
    assert np.all(np.diff(t)>0) and len(t)==len(flux)
    return Curves(field,np.array([r['source'] for r in rows]),np.array([r['sky_deg'][0] for r in rows]),
                  (t-t[0])/3600,np.array(visits),flux,err,np.array([r['crowding'] for r in rows]))


def mad(x):
    return 1.4826*np.nanmedian(abs(x-np.nanmedian(x,axis=0)),axis=0)


def prepare(c):
    t = c.time
    valid = np.isfinite(c.flux)&np.isfinite(c.error)&(c.error>0)
    f = np.where(valid,c.flux,np.nan)
    raw = np.full_like(f,np.nan)
    err = raw.copy()
    cleaned = raw.copy()
    groups = np.split(np.arange(len(t)),np.where(np.diff(t)>.5)[0]+1)
    for g in groups:
        if len(g)<8:
            continue
        m = np.nanmedian(f[g],axis=0)
        m[(m<=0)|(np.isfinite(f[g]).sum(0)<8)] = np.nan
        raw[g] = f[g]/m-1
        err[g] = c.error[g]/m
        # Subtract the per-exposure median of disjoint sources in the other parity.
        for k in (0,1):
            comparison = np.nanmedian(raw[g,1-k::2],axis=1)
            cleaned[g,k::2] = raw[g,k::2]-comparison[:,None]
    near = np.diff(t)<.08334
    noise = np.maximum(mad(np.diff(cleaned,axis=0)[near])/np.sqrt(2),.001)
    # Prevent a handful of valid point pairs from setting a tiny noise scale.
    n = np.isfinite(cleaned).sum(0)
    usable = (n>=24)&(np.isfinite(np.diff(cleaned,axis=0)[near]).sum(0)>=12)&np.isfinite(noise)
    noise = np.maximum(noise, .65*mad(cleaned))
    noise[~usable] = np.nan
    cleaned[:,~usable] = np.nan
    return raw,err,cleaned,noise,n,usable


def sine_matrix(t,z,active,omega):
    # Least squares with intercept on each star's own valid samples.
    ok = (np.isfinite(z)&active[:,None]).astype(float)
    w = np.maximum(1.,ok.sum(0))
    values = np.nan_to_num(z)*ok
    values -= ok*(values.sum(0)/w)
    x,y = np.cos(omega[:,None]*t),np.sin(omega[:,None]*t)
    sx,sy = x@ok,y@ok
    xx = (x*x)@ok-sx*sx/w
    yy = (y*y)@ok-sy*sy/w
    xy = (x*y)@ok-sx*sy/w
    det = xx*yy-xy*xy
    good = (det>.025*w*w)&(w>=10)
    a,b = x@values,y@values
    u = (yy*a-xy*b)/np.where(good,det,1.)
    v = (xx*b-xy*a)/np.where(good,det,1.)
    return np.where(good,np.sqrt(np.maximum(a*u+b*v,0)),0.),u,v,xx,yy,xy,a,b


def periodic(c,z,noise):
    t = c.time
    if c.field=='wfi01-cadence':
        train = t<20
    elif c.field in LONG:
        train = t < t[np.argmax(np.diff(t))+1]
    else:
        train = (np.floor((t-t[0])/.21).astype(int)%2)==0
    span = np.ptp(t[train])
    if span<.8:
        return []
    freq = np.arange(1/min(6.,span/1.45),1/.45,1/(10*span))
    out = []
    for start in range(0,len(noise),500):
        sub = np.clip(z[:,start:start+500],-6.,6.)
        a = sine_matrix(t,sub,train,2*np.pi*freq)
        b = sine_matrix(t,sub,~train,2*np.pi*freq)
        peak = np.argmax(a[0],axis=0)
        for i,j in enumerate(peak):
            k = i+start
            if a[0][j,i]<3 or b[0][j,i]<=0:
                continue
            u,v = a[1][j,i],a[2][j,i]
            w = np.sqrt(max(1e-8,u*u*b[3][j,i]+v*v*b[4][j,i]+2*u*v*b[5][j,i]))
            fixed = (u*b[6][j,i]+v*b[7][j,i])/w
            free = b[0][j,i]
            p = 1/freq[j]
            # Gaps of many days make an extrapolated phase ambiguous.
            second = free if c.field=='wfi01-cadence' else fixed
            if second<1.5:
                continue
            out.append(dict(i=k,period=p,train=a[0][j,i],test=second,fixed=fixed,free=free,
                            amp=np.hypot(u,v)*noise[k],amp2=np.hypot(b[1][j,i],b[2][j,i])*noise[k],
                            phi=np.arctan2(v,u),phi2=np.arctan2(b[2][j,i],b[1][j,i]),
                            score=min(a[0][j,i],second)))
    return out


def events(t,z):
    """Events with local baselines on both sides, in the original time order."""
    n,m = z.shape
    result = {}
    for kind,sign,windows in [('flare',1,[3,5]),('reverse',-1,[3,5]),('dip',-1,[5,9,15,24,36]),('bump',1,[5,9,15,24,36])]:
        best = np.zeros(m)
        chosen = {}
        for width in windows:
            if n<width+10:
                continue
            # Scan all possible windows, allowing partial coverage in long events.
            x = np.clip(sign*z,-15,15)
            count = np.vstack((np.zeros(m),np.cumsum(np.isfinite(x),axis=0)))
            sums = np.vstack((np.zeros(m),np.nancumsum(x,axis=0)))
            i = np.arange(5,n-width-4)
            j = i+width
            left,right = count[i]-count[i-5],count[j+5]-count[j]
            length = count[j]-count[i]
            l = (sums[i]-sums[i-5])/np.maximum(1,left)
            r = (sums[j+5]-sums[j])/np.maximum(1,right)
            baseline = (l+r)/2
            core = (sums[j]-sums[i])/np.maximum(1,length)
            allowed = ((t[j+4]-t[i-5])<(.046*(width+9)))[:,None]
            valid = allowed&(left>=3)&(right>=3)&(length>=max(3,.7*width))&(abs(l-r)<2.)
            if kind in ('flare','reverse'):
                valid &= (x[i]-baseline>=3.) & (x[i+1]-baseline>1.5)&(x[i+2]-baseline>.65)
                valid &= (x[i]>=x[i+1])&(x[i]>=x[i+2])&(x[i-1]-baseline<1.75)
            else:
                valid &= (core-np.maximum(l,r)>1.0)
            score = (core-baseline)/np.sqrt(1/np.maximum(length,1)+.25/np.maximum(left,1)+.25/np.maximum(right,1))
            scores = np.where(valid,score,0)
            ix = scores.argmax(0)
            high = scores[ix,np.arange(m)]
            for k in np.flatnonzero((high>best)&(high>2.5)):
                a,b = int(i[ix[k]]),int(j[ix[k]])
                base = float(baseline[ix[k],k])
                dev = sign*z[a:b,k]-base
                if kind in ('dip','bump') and np.sum(dev>1)<.55*np.isfinite(dev).sum():
                    continue
                best[k] = high[k]
                chosen[k]=dict(i=int(k),score=high[k],start=a,end=b,peak=float(np.nanmax(dev)),
                               mean=float(np.nanmean(dev)),n_core=int(np.isfinite(dev).sum()))
        result[kind]=list(chosen.values())
    return result


def box(t,y,start,end):
    good = np.isfinite(y)
    tt,yy = t[good],np.clip(y[good],-8,8)
    grid = np.arange(1.5,min(12.,np.ptp(tt)*.82),.015)
    if len(grid)<3:
        return {}
    b = BoxLeastSquares(tt,yy)
    fit = b.power(grid,[.14,.25,.4,.6],objective='snr',oversample=5)
    s = np.argmax(fit.power)
    p,mid,dur = map(float,(fit.period[s],fit.transit_time[s],fit.duration[s]))
    event = abs((tt-mid+.5*p)%p-.5*p)<.5*dur
    depth = []
    for k in np.unique(np.rint((tt[event]-mid)/p)):
        d = abs(tt-mid-k*p)
        inside = d<.5*dur
        outside = (d>=.6*dur)&(d<1.5*dur)
        if inside.sum()>=3 and outside.sum()>=4:
            delta = np.mean(yy[outside])-np.mean(yy[inside])
            depth.append(float(delta/np.sqrt(1/inside.sum()+1/outside.sum())))
    return dict(box_h=p,box_min=60*dur,box_snr=float(fit.power[s]),box_events=depth,
                includes_dip=bool(np.any(abs((t[start:end]-mid+.5*p)%p-.5*p)<.5*dur)))


def scan(record):
    for field in (*PATCH,*LONG):
        c = get_field(field)
        raw,err,y,noise,n,usable = prepare(c)
        z = y/noise
        batches = events(c.time,z)
        batches['periodic'] = periodic(c,z,noise)
        stats = dict(field=field,stars=len(noise),usable=int(usable.sum()),measurements=int(np.isfinite(y).sum()),
                     noise=float(np.nanmedian(noise)),visits=len(c.time))
        queue = []
        for kind,rows in batches.items():
            rows.sort(key=lambda r:-r['score'])
            stats[kind]=[len(rows),int(sum(r['score']>=4. for r in rows)),int(sum(r['score']>=5. for r in rows))]
            for rank,row in enumerate(rows):
                i = row['i']
                row.update(kind=kind,field=field,source=int(c.sources[i]),ra=float(c.sky[i,0]),dec=float(c.sky[i,1]),
                           count=int(n[i]),noise=float(noise[i]),crowd=float(c.crowding[i]))
                if kind!='periodic':
                    row.update(visit=str(c.visits[row['start']]),relative_peak=row['peak']*noise[i],
                               relative_mean=row['mean']*noise[i])
                    if kind=='dip' and rank<35:
                        row.update(box(c.time,z[:,i],row['start'],row['end']))
                queue.append(row)
        write_json(OUT/f'{field}.json',dict(stats=stats,queue=queue))
        save_npz(OUT/f'{field}.npz',source=c.sources,sky=c.sky,t=c.time,visit=c.visits,raw=raw,
                 y=y,noise=noise,err=err)
        record('class_scan','succeeded',**stats)
        print(stats,flush=True)


def main():
    stage = sys.argv[1]
    with progress_run(OUT/'progress.sqlite3', 'roman-class-'+stage) as record:
        record('inputs','started',code={p.name:sha(p) for p in Path(__file__).parent.glob('roman_lmc_class_*.py')},stage_name=stage)
        with resource_log(OUT/f'{stage}_resources.csv',working_set_guard=True) as resources:
            steps = {'scan':scan,'pixels':pixels,'long':long,'repeat':repeat,'catalog':catalog,'review':review,
                     'shape':shape,'aperture_check':aperture_check,'report':report,'supplement':supplement,'flare_check':flare_check,
                     'pulse_pixels':pulse_pixels}
            steps[stage](record)
        record('resources','succeeded',**resources)


if __name__ == '__main__':
    main()
