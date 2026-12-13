"""Frozen discovery/holdout scores and synthetic time-series signals for Sprint A."""
import math

import numpy as np
from scipy.optimize import brentq


MIN_PERIOD = .45
MIN_ECLIPSE_FRAMES = 5
MAX_CADENCE_HOURS = 5/60


def mad(y):
    return float(1.4826*np.median(np.abs(y-np.median(y))))


def red_noise(t, y):
    adjacent = np.diff(t) <= MAX_CADENCE_HOURS
    if not adjacent.any():
        return None
    ids, inverse, counts = np.unique(np.floor((t-t[0])*2).astype(int), return_inverse=True, return_counts=True)
    binned = np.bincount(inverse, weights=y)/counts
    diff = mad(np.diff(y)[adjacent])/np.sqrt(2)
    binned_scaled = mad(binned)*np.sqrt(np.median(counts))
    return dict(sigma_eff=max(diff, binned_scaled, .001), sigma_diff=diff,
                sigma_30m_scaled=binned_scaled, bins=len(ids), median_points_per_bin=float(np.median(counts)))


def centered_sines(t, f):
    angle = (2*np.pi*f[:, None])*t
    c,s = np.cos(angle),np.sin(angle)
    c -= c.mean(axis=1, keepdims=True)
    s -= s.mean(axis=1, keepdims=True)
    return c,s


def fit_sines(t, y, f):
    c,s = centered_sines(t, f)
    cc,ss,cs = (c*c).sum(1),(s*s).sum(1),(c*s).sum(1)
    det = cc*ss-cs**2
    target = y-y.mean()
    a,b = c@target,s@target
    valid = det > 1e-8
    div = np.where(valid, det, 1.)
    x,z = np.where(valid,(ss*a-cs*b)/div,0.), np.where(valid,(cc*b-cs*a)/div,0.)
    sn = np.sqrt(np.maximum(0.,x*a+z*b))
    return sn,x,z


def periodic_scan(t, z):
    span = float(t[-1]-t[0])
    upper = .45*span
    if upper <= MIN_PERIOD:
        return None
    low, high = 1/upper, 1/MIN_PERIOD
    grid = np.linspace(low, high, math.ceil((high-low)*span*8)+1)
    sn,x,y = fit_sines(t,z,grid)
    best = int(np.argmax(sn))
    return dict(period_h=float(1/grid[best]), train_snr=float(sn[best]), cos_coef=float(x[best]),
                sin_coef=float(y[best]), period_ceiling_h=upper, boundary_veto=(best==0 or best==len(grid)-1))


def periodic_holdout(t, z, model, epoch_gap):
    f = np.array([1/model['period_h']])
    a,b = centered_sines(t,f)
    pattern = a[0]*model['cos_coef']+b[0]*model['sin_coef']
    norm = np.linalg.norm(pattern)
    centered = z-z.mean()
    fixed = float(centered@pattern/norm) if norm > 0 else 0.
    sn = float(fit_sines(t,z,f)[0][0]) if epoch_gap else fixed
    passed = not model['boundary_veto'] and model['train_snr']>=5. and sn>=4.5
    return dict(**model, fixed_phase_holdout_snr=fixed, holdout_snr=sn, heldout_phase_free=epoch_gap,
                passed=passed, score=min(model['train_snr'], sn))


def eclipse_boxes(t, visits, z, *, widths=(MIN_ECLIPSE_FRAMES, 6, 8, 10, 12, 15)):
    """Score boxes bracketed by quieter shoulders in contiguous measurements."""
    events = []
    n = len(z)
    sums = np.r_[0., np.cumsum(z)]
    broken = np.r_[0, np.cumsum((np.diff(visits)!=1)|(np.diff(t)>MAX_CADENCE_HOURS))]
    for width in widths:
        i = np.arange(4,n-width-3)
        j = i+width
        if not len(i):
            continue
        left,right = (sums[i]-sums[i-4])/4, (sums[j+4]-sums[j])/4
        center = (sums[j]-sums[i])/width
        depth = (left+right)/2-center
        rms = np.sqrt(1/width+1/8)
        valid = (broken[j-1]==broken[i])&(t[j+3]-t[i-4] <= (width+8)*MAX_CADENCE_HOURS)
        valid &= (depth >= 1.5)&(np.minimum(left,right)-center>=.9)
        # A pulsation trough on a sawtooth often has strongly unequal shoulders.
        asymmetry = np.abs(left-right)/np.maximum(depth, 1e-12)
        merit = depth/rms/(1+asymmetry)
        for q in np.flatnonzero(valid & (merit>=4.5)):
            events.append(dict(start=int(i[q]), stop=int(j[q]), depth=float(depth[q]),
                               asymmetry=float(asymmetry[q]), snr=float(merit[q]),
                               time=float(np.mean(t[i[q]:j[q]])), duration_frames=width,
                               duration_h=float(t[j[q]-1]-t[i[q]]+np.median(np.diff(t[i[q]:j[q]])))))
    selected = []
    for item in sorted(events,key=lambda p:(-p['snr'],p['start'],p['stop'])):
        if all(item['stop']<=peer['start'] or peer['stop']<=item['start'] for peer in selected):
            selected.append(item)
    return selected


def eclipse_holdout(discovery, holdout, training_z):
    # Penalize broad bright-tail, sawtooth-like waveforms alongside shoulder asymmetry.
    centered = np.clip(training_z-np.median(training_z), -6,6)
    scale = max(1., float(np.sqrt(np.mean(centered**2))))
    skew = max(0.,float(np.mean((centered/scale)**3)))
    penalty = 1+.25*skew
    pairs = []
    for a in discovery:
        for b in holdout:
            gap = b['time']-a['time']
            if (gap<.5*(a['duration_h']+b['duration_h']) or min(a['depth'],b['depth']) < .35*max(a['depth'],b['depth'])
                    or min(a['duration_h'],b['duration_h']) < .33*max(a['duration_h'],b['duration_h'])):
                continue
            score = min(a['snr'],b['snr'])/penalty
            pairs.append(dict(discovery=a,holdout=b, event_spacing_h=gap, rr_asymmetry_penalty=penalty,
                              train_snr=a['snr'],holdout_snr=b['snr'],score=score,passed=score>=5.))
    return max(pairs,key=lambda p:p['score'],default=None)


def flare_scan(t, visits, z):
    """A five-frame event with a peak that survives deletion of any one frame."""
    above = np.flatnonzero(z>2.5)
    if len(above)<5:
        return None
    split = np.flatnonzero((np.diff(above)!=1)|(np.diff(visits[above])!=1)|(np.diff(t[above])>MAX_CADENCE_HOURS))+1
    choices = []
    for idx in np.split(above, split):
        if len(idx)<5 or idx[0]<3:
            continue
        values = z[idx]
        peak = int(np.argmax(values))
        second = float(np.partition(values,-2)[-2])
        if second<=5. or peak>len(idx)//2 or len(idx)-peak<3 or np.median(z[idx[0]-3:idx[0]])>2.5:
            continue
        if np.polyfit(t[idx[peak:]]-t[idx[peak]],values[peak:],1)[0]>=0:
            continue
        choices.append(dict(start=int(idx[0]),stop=int(idx[-1]+1),peak_index=int(idx[peak]),
                            peak_time=float(t[idx[peak]]),peak_snr=float(values[peak]),lofo_peak_snr=second,
                            score=second,passed=True,contiguous_frames=len(idx)))
    return max(choices,key=lambda p:p['score'],default=None)


def class_scan(t, visits, y, arms):
    view = model_view(t, visits, y, arms)
    t,visits,y,train = (view[key] for key in ('t','visits','centered','train_mask'))
    noise = red_noise(t[train],y[train])
    if noise is None:
        return dict(status='insufficient_discovery_noise_support')
    z = y/noise['sigma_eff']
    return dict(status='scored', noise=noise, train=periodic_scan(t[train],z[train]),
                discovery_boxes=eclipse_boxes(t[train],visits[train],z[train]))


def model_view(t, visits, y, arms):
    order = np.argsort(t,kind='stable')
    t,visits,y,arms = t[order],visits[order],y[order],arms[order]
    t = t-t[0]
    train, holdout = arms==0, arms==1
    return dict(t=t, centered=y-np.median(y[train]), visits=visits, train_mask=train, holdout_mask=holdout)


def holdout_gate(t, visits, y, arms, scanned):
    if scanned['status']!='scored':
        return scanned
    view = model_view(t,visits,y,arms)
    t,z,visits = view['t'],view['centered']/scanned['noise']['sigma_eff'],view['visits']
    train,holdout = view['train_mask'],view['holdout_mask']
    tt,vv,zz = t[holdout],visits[holdout],z[holdout]
    model = scanned['train']
    periodic = periodic_holdout(tt,zz,model,tt[0]-t[train][-1]>6.) if model else None
    dip = eclipse_holdout(scanned['discovery_boxes'],eclipse_boxes(tt,vv,zz),z[train])
    flare, reverse = (flare_scan(tt,vv,sign*zz) for sign in (1,-1))
    return dict(status='scored',periodic=periodic,dip=dip,flare=flare,reverse=reverse,noise=scanned['noise'])


def fred(t, peak, scale):
    """Davenport empirical fast-rise, two-component exponential decay."""
    u = (t-peak)/scale
    a = u.clip(-1.,0.)
    rise = 1+1.941*a-.175*a**2-2.246*a**3-1.125*a**4
    decay = .6890*np.exp(-1.600*u.clip(0,None))+.3030*np.exp(-.2783*u.clip(0,None))
    return np.where(u>=0,decay,np.where(u>=-1,np.maximum(0,rise),0.))


FRED_FWHM = brentq(lambda x: fred(np.array(x),0.,1.)-.5, .001,4.)-brentq(
    lambda x: fred(np.array(x),0.,1.)-.5, -.99,-.001)


def synthesize(t, arm, kind, rng):
    t = t-t[0]
    if kind=='periodic':
        period,amp,phase = rng.uniform(.8,5.),rng.uniform(.015,.06),rng.uniform(0,2*np.pi)
        return amp*np.sin(2*np.pi*t/period+phase),dict(period_h=period,semiamplitude=amp,phase_rad=phase)
    if kind=='dip':
        period,depth = rng.uniform(2.5,10.),rng.uniform(.02,.10)
        frames,epoch = int(rng.integers(6,16)),rng.uniform(0,period)
        cadence = np.median(np.diff(t)[np.diff(t)<=MAX_CADENCE_HOURS])
        duration = float(frames*cadence)
        distance = abs((t-epoch+.5*period)%period-.5*period)
        return np.where(distance<=.5*duration,-depth,0.),dict(period_h=period,depth=depth,frames=frames,
                                                            epoch_h=epoch,duration_h=duration)
    amp,width = rng.uniform(.05,.30),rng.uniform(.3,2.5)
    t2 = t[arm==1]
    peak = float(rng.choice(t2[3:-5]))
    return amp*fred(t,peak,width/FRED_FWHM),dict(amplitude=amp,fwhm_h=width,peak_h=peak)
