"""Sprint A2 signal-free noise calibration and chronological holdout tests."""
import math

import numpy as np
from scipy.spatial import cKDTree

from roman_lmc_class_scoring import (
    MAX_CADENCE_HOURS, MIN_PERIOD, eclipse_boxes, eclipse_holdout,
    fit_sines, mad, model_view,
)


FLOOR = .001
FLARE_HALF_WIDTHS = (.10, .20, .35, .55, .80, 1.25)


def binned_scatter(t, y):
    labels = np.floor((t-t[0])*2).astype(int)
    _, indices, samples = np.unique(labels, return_inverse=True, return_counts=True)
    if len(samples)<2:
        return None
    return mad(np.bincount(indices, weights=y)/samples), float(np.median(samples))


def adjacent_scatter(t, y):
    adjacent = np.diff(t)<=MAX_CADENCE_HOURS
    return mad(np.diff(y)[adjacent])/np.sqrt(2) if adjacent.any() else None


def residual_beta(t, residual):
    """Use the two noise scales only after removing the tested sinusoid."""
    diff = adjacent_scatter(t, residual)
    binned = binned_scatter(t, residual)
    if diff is None or binned is None:
        return None
    sigma_30m, n_bin = binned
    correlated = sigma_30m*np.sqrt(n_bin)
    # A zero MAD cannot identify the ratio. Preserve it as unresolved.
    if diff == 0:
        return None
    beta = max(1.,correlated/diff)
    return dict(beta_red=beta, residual_sigma_diff=diff, residual_sigma_30m=sigma_30m,
                median_points_per_bin=n_bin, calibrated_noise=max(FLOOR,diff)*beta)


def bic_gain(t, y, residual, extra_parameters):
    linear = np.column_stack((np.ones(len(t)),t-t.mean()))
    null = y-linear@np.linalg.lstsq(linear,y,rcond=None)[0]
    numerator = max(float(null@null), np.finfo(float).tiny)
    denominator = max(float(residual@residual), np.finfo(float).tiny)
    return len(y)*(math.log(numerator)-math.log(denominator))-extra_parameters*math.log(len(y))


def periodic_scan(t,y,noise):
    span=float(t[-1]-t[0])
    upper=min(6.,.80*span)
    if upper <= MIN_PERIOD:
        return None
    low,high=1/upper,1/MIN_PERIOD
    grid=np.linspace(low,high,math.ceil((high-low)*span*8)+1)
    sn,x,z=fit_sines(t,y/max(FLOOR,noise),grid)
    best=int(np.argmax(sn))
    p=float(1/grid[best]); cosine=x[best]*max(FLOOR,noise); sine=z[best]*max(FLOOR,noise)
    wave=cosine*np.cos(2*np.pi*t/p)+sine*np.sin(2*np.pi*t/p)
    centered=wave-wave.mean()
    residual=y-y.mean()-centered
    beta=residual_beta(t,residual)
    return dict(period_h=p,cos_coef=cosine,sin_coef=sine,period_ceiling_h=upper,
                upper_boundary_flag=p>=.98*upper, boundary_veto=False,
                raw_scan_snr=float(sn[best]),train_snr=float(np.linalg.norm(centered)/beta['calibrated_noise']) if beta else None,
                discovery_noise=beta,discovery_trend_delta_bic=bic_gain(t,y,residual,2))


def signed_sums(rows):
    sums=np.zeros((1,rows.shape[1]))
    for row in rows:
        sums=np.vstack((sums+row,sums-row))
    return sums


def exact_vector_null(t, centered, design):
    """Count all sign assignments against the free-phase sine/cosine norm."""
    q, _=np.linalg.qr(design,mode='reduced')
    _,groups=np.unique(np.floor((t-t[0])*2),return_inverse=True)
    totals=np.zeros((groups.max()+1,2))
    np.add.at(totals,groups,q*centered[:,None])
    totals=totals[np.linalg.norm(totals,axis=1)>0]
    n=len(totals)
    denominator=1<<n
    if n<8:
        return dict(method='EXACT_BLOCK_SIGN_FLIP',blocks=n,permutations=denominator,p=None,status='UNDERPOWERED')
    observed=float(np.linalg.norm(totals.sum(0)))
    # Use exact meet-in-the-middle counts. Global sign reversal is redundant.
    # Treat floating-point ties conservatively and include them in the tail.
    threshold=np.nextafter(observed-1e-12*np.linalg.norm(totals,axis=1).sum(),-np.inf)
    if threshold<=0:
        below=0
    else:
        r=min(19,n//2)
        right=cKDTree(-signed_sums(totals[-r:]))
        split=min(16,n-r-1)
        left=signed_sums(totals[1:1+split])+totals[0]
        outer=totals[1+split:-r]
        below=2*sum(int(cKDTree(left+offset).count_neighbors(right,threshold)) for offset in signed_sums(outer))
    if not 0<=below<denominator:
        raise ValueError('Invalid exact sign-flip count')
    return dict(method='EXACT_BLOCK_SIGN_FLIP',blocks=n,permutations=denominator,
                exceedances=denominator-below,p=(denominator-below)/denominator,status='EVALUATED')


def periodic_holdout(t,y,model,multi_epoch):
    angle=2*np.pi*t/model['period_h']
    design=np.column_stack((np.cos(angle),np.sin(angle)))
    design-=design.mean(axis=0)
    centered=y-y.mean()
    prediction=design@np.array([model['cos_coef'],model['sin_coef']])
    norm=np.linalg.norm(prediction)
    if norm==0:
        return dict(**model,score=None,holdout_snr=None,passed=False,reason='zero_discovery_projection')
    scale=centered@prediction/(norm*norm)
    fitted=design@np.linalg.lstsq(design,centered,rcond=None)[0] if multi_epoch else scale*prediction
    residual=centered-fitted
    beta=residual_beta(t,residual)
    trend=bic_gain(t,y,residual,1 if multi_epoch else 0)
    signed_scale=1. if multi_epoch else np.sign(scale)
    snr=float(signed_scale*np.linalg.norm(fitted)/beta['calibrated_noise']) if beta else None
    fixed=float(centered@prediction/norm/beta['calibrated_noise']) if beta else None
    train=model['train_snr']
    passed=(train is not None and snr is not None and train>=5 and snr>=4.5
            and model['discovery_trend_delta_bic']>10 and trend>10)
    null=None
    if multi_epoch and passed:
        null=exact_vector_null(t,centered,design)
        passed=null['p'] is not None and null['p']<.01
    return dict(**model,score=min(train,snr) if train is not None and snr is not None else None,
                heldout_phase_free=multi_epoch, holdout_frequency_retuned=False,
                fixed_phase_holdout_snr=fixed,holdout_snr=snr,holdout_noise=beta,
                holdout_trend_delta_bic=trend,exact_holdout_null=null,passed=bool(passed))


def continuous_groups(t, visits, selected):
    rows=np.flatnonzero(selected)
    if len(rows)==0:
        return []
    breaks=(np.diff(rows)!=1)|(np.diff(visits[rows])!=1)|(np.diff(t[rows])>MAX_CADENCE_HOURS)
    return np.split(rows,np.flatnonzero(breaks)+1)


def quiet_flare_noise(t,y,peak,width):
    outside=abs(t-peak)>2.5*width
    if outside.sum()<8:
        return None
    q,qt=y[outside],t[outside]
    binned=binned_scatter(qt,q)
    if binned is None:
        return None
    center=np.median(q)
    sigma=mad(q)
    if sigma<=0:
        return None
    return float(center),sigma,binned[0]


def flare_scan(t, visits, flux):
    """Evaluate signed peaks against event-excluded, per-frame quiet noise."""
    maximum=np.flatnonzero((flux[1:-1]>=flux[:-2])&(flux[1:-1]>=flux[2:]))+1
    maxima=maximum[flux[maximum]>np.median(flux)]
    best=None
    for peak in maxima:
        for width in FLARE_HALF_WIDTHS:
            near=abs(t-t[peak])<=width
            if near.sum()<4 or len(t)-np.count_nonzero(abs(t-t[peak])<=2.5*width)<8:
                continue
            quiet=quiet_flare_noise(t,flux,t[peak],width)
            if quiet is None:
                continue
            center,sigma,scatter=quiet
            contrast=flux[peak]-center
            if contrast<=max(4.5*sigma,3*scatter):
                continue
            for group in continuous_groups(t,visits,near&(flux-center>2.5*sigma)):
                if len(group)<4 or peak not in group:
                    continue
                lofo=float(np.partition((flux[group]-center)/sigma,-2)[-2])
                if lofo<=4.5 or (best is not None and lofo<=best['score']):
                    continue
                best=dict(start=int(group[0]),stop=int(group[-1]+1),peak_index=int(peak),peak_time=float(t[peak]),
                          peak_snr=contrast/sigma,lofo_peak_snr=lofo,contiguous_frames=len(group),
                          sigma_quiet=sigma,quiet_binned_scatter=scatter,window_half_width_h=width,score=lofo,passed=True)
    return best


def class_scan(t,visits,y,arms):
    view=model_view(t,visits,y,arms)
    td,vd,yd=(view[k][view['train_mask']] for k in ('t','visits','centered'))
    diff=adjacent_scatter(td,yd)
    periodic=periodic_scan(td,yd,diff) if diff is not None else None
    dips=eclipse_boxes(td,vd,yd/max(diff,FLOOR)) if diff is not None else []
    return dict(status='scored',train=periodic,discovery_boxes=dips,noise=dict(sigma_diff=diff))


def holdout_gate(t,visits,y,arms,scanned,*,flares_enabled=True):
    view=model_view(t,visits,y,arms)
    train,held=view['train_mask'],view['holdout_mask']
    td,yd=view['t'][train],view['centered'][train]
    th,vh,yh=(view[k][held] for k in ('t','visits','centered'))
    periodic=periodic_holdout(th,yh,scanned['train'],th[0]-td[-1]>24.) if scanned['train'] else None
    diff=scanned['noise']['sigma_diff']
    if scanned['discovery_boxes'] and diff is not None:
        n=max(diff,FLOOR)
        dip=eclipse_holdout(scanned['discovery_boxes'],eclipse_boxes(th,vh,yh/n),yd/n)
    else:
        dip=None
    flare,reverse=tuple(flare_scan(th,vh,sign*yh) for sign in (1,-1)) if flares_enabled else (None,None)
    return dict(status='scored',periodic=periodic,dip=dip,flare=flare,reverse=reverse,noise=scanned['noise'])
