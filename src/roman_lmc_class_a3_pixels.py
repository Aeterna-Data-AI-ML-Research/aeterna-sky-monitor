"""Per-epoch contrast selection and empirical PSF support for Sprint A3."""
from itertools import zip_longest

import numpy as np
from photutils.psf import ImagePSF
from scipy.ndimage import gaussian_filter
from scipy.stats import binned_statistic_2d

from roman_lmc_class_scoring import fit_sines


def phase_groups(t, y, visits, available, period):
    epochs = np.split(np.arange(len(t)),np.flatnonzero(np.diff(t)>24.)+1)
    high,low,diagnostics = [],[],[]
    for epoch in epochs:
        keep = epoch[np.isin(visits[epoch],list(available))]
        n = min(24,len(keep)//3)
        if not n or len(epoch)<6:
            continue
        f = 1/period
        _,cos,sin = fit_sines(t[epoch],y[epoch],np.array([f]))
        if np.hypot(cos[0],sin[0])<=0:
            continue
        angle = 2*np.pi*f*t[keep]
        order = keep[np.argsort(cos[0]*np.cos(angle)+sin[0]*np.sin(angle),kind='stable')]
        high.append(visits[order[-n:][::-1]].tolist())
        low.append(visits[order[:n]].tolist())
        diagnostics.append(dict(first_visit=str(visits[epoch[0]]),last_visit=str(visits[epoch[-1]]),
                                visits=len(epoch),available=len(keep),cos_coef=cos[0],sin_coef=sin[0]))
    result = [[v for pair in zip_longest(*group) for v in pair if v is not None][:24] for group in (high,low)]
    return (*result,diagnostics)


def supported_epsf(samples, stars, record, label):
    """Reject extrapolated sparse bins near the reference-stamp boundary."""
    if len(samples)<25 or len(stars)<5:
        raise ValueError(f'Insufficient independent ePSF stamps for {label}')
    over,limit = 4,34
    edges = np.arange(-limit-.5,limit+1.5)/over
    y,x,value = np.concatenate(samples).T
    grid,_,_,_ = binned_statistic_2d(y,x,value,statistic='median',bins=(edges,edges))
    counts,_,_ = np.histogram2d(y,x,bins=(edges,edges))
    valid = (counts>=5)&np.isfinite(grid)
    weight = gaussian_filter(valid.astype(float),.85)
    yy,xx = np.mgrid[-limit:limit+1,-limit:limit+1]/over
    radius = np.hypot(xx,yy)
    support = (weight>=.25)&(radius<=8.4)
    smooth = gaussian_filter(np.where(valid,grid,0),.85)
    model = np.divide(smooth,weight,out=np.zeros_like(smooth),where=support)
    model = np.maximum(model,0.)
    peak = float(radius.ravel()[np.argmax(model)])
    if not np.isfinite(model).all() or model.sum()<=0 or peak>2.2:
        raise ValueError(f'Unsupported ePSF core in {label}: peak offset {peak:.3f} px')
    record('train_readiness_psf','succeeded',group=label,stamps=len(samples),stars=len(stars),
           algorithm='masked_training_support_median',peak_radius_pixels=peak,
           supported_bin_fraction=float(support.mean()),oversampling=over)
    return ImagePSF(model*over**2/model.sum(),oversampling=over)
