"""Independent native-pixel calibration for a Roman detector patch."""
import hashlib

from astropy.stats import sigma_clipped_stats
import numpy as np
from scipy.optimize import least_squares
from scipy.spatial import cKDTree

from real_photometry import sources
from roman_dense_photometry import median_epsf, psf_samples


def clean_references(frame, target, *, exclusion=9., limit=24):
    image,_,_,bad,_ = frame
    _,sky,scatter = sigma_clipped_stats(image,mask=bad)
    if not np.isfinite(scatter) or scatter <= 0:
        return np.empty((0,2))
    try:
        catalog,xy = sources(np.where(bad,0.,image-sky),bad,scatter)
    except ValueError as error:
        if str(error)!='No detected sources in the selected patch':
            raise
        return np.empty((0,2))
    nearest = cKDTree(xy).query(xy,k=2)[0][:,1]
    radius = np.linalg.norm(xy-target,axis=1)
    ordered = np.argsort(-np.asarray(catalog['flux']),kind='stable')
    selected = [i for i in ordered if radius[i]>exclusion and nearest[i]>9. and psf_samples(frame,xy[i]) is not None]
    return xy[selected[:limit]]


def reference_sample(frame, predicted):
    """Refine the reference position within its own stamp using only its direct image."""
    image,_,_,bad,_ = frame
    _,sky,scatter = sigma_clipped_stats(image,mask=bad)
    if not np.isfinite(scatter) or scatter<=0:
        return None
    try:
        _,xy = sources(np.where(bad,0.,image-sky),bad,scatter)
    except ValueError as error:
        if str(error)!='No detected sources in the selected patch':
            raise
        return None
    distances = np.linalg.norm(xy-predicted,axis=1)
    nearest = np.argmin(distances)
    if distances[nearest]>1.5 or np.count_nonzero(distances<7.)!=1:
        return None
    return psf_samples(frame,xy[nearest])


def build_patch_psfs(reference_count, samples, record, label):
    """Assign a reference star to exactly one PSF and track its distinct visits."""
    groups = [dict(stars=set(),visits=set(),values=[]) for _ in range(2)]
    for star,visit,values in samples:
        if not 0<=star<reference_count:
            raise ValueError('Reference star does not belong to the frozen patch roster')
        group = groups[star%2]
        group['stars'].add(star)
        group['visits'].add(visit)
        group['values'].append(values)
    assert not groups[0]['stars'] & groups[1]['stars']
    reports = [dict(stars=sorted(g['stars']),visits=sorted(g['visits']),stamps=len(g['values'])) for g in groups]
    if any(len(g['stars'])<5 or len(g['visits'])<2 or len(g['values'])<25 for g in groups):
        return (),reports
    models = [median_epsf(g['values'],g['stars'],record,f'{label}_psf{i}')
              for i,g in enumerate(groups,1)]
    for model,report in zip(models,reports,strict=True):
        report['array_sha256'] = hashlib.sha256(np.ascontiguousarray(model.data).tobytes()).hexdigest()
    return models,reports


def static_offset(stamp, scene, psf):
    image,error,dq,origin = stamp
    target,*neighbors = scene-origin
    if not np.isfinite(scene).all():
        return None
    yy,xx = np.indices(image.shape)
    valid = (dq==0)&np.isfinite(image)&np.isfinite(error)&(error>0)&(np.hypot(xx-target[0],yy-target[1])<=10.)
    if valid.sum()<70 or not valid[np.hypot(xx-target[0],yy-target[1])<=2.].all():
        return None
    x,y = xx[valid],yy[valid]
    weight = 1/error[valid]
    measured = image[valid]*weight
    fixed = np.column_stack([psf.evaluate(x,y,1.,*p) for p in neighbors] +
                            [np.ones(len(x)),(x-target[0])/10.,(y-target[1])/10.])*weight[:,None]

    def fit(offset):
        model = psf.evaluate(x,y,1.,*(target+offset))*weight
        matrix = np.column_stack((model,fixed))
        coefficients = np.linalg.lstsq(matrix,measured,rcond=None)[0]
        return measured-matrix@coefficients,coefficients[0]

    trial = least_squares(lambda shift:fit(shift)[0],[0.,0.],bounds=(-1.5,1.5),max_nfev=36)
    return trial.x if trial.success and fit(trial.x)[1]>0 else None


def register_static_scene(stamps, scenes, training, psf):
    """Locate the fixed native target on calibration visits without variable-phase information."""
    if len(training):
        sample = np.unique(np.linspace(0,len(training)-1,min(len(training),32),dtype=int))
        offsets = [v for i in np.asarray(training)[sample] if (v:=static_offset(stamps[i],scenes[i],psf)) is not None]
    else:
        offsets = []
    if not offsets:
        return dict(status='no_static_support',visits=0,applied_offset_px=[0.,0.])
    shift = np.median(offsets,axis=0)
    scatter = 1.4826*np.median(np.abs(offsets-shift),axis=0)
    valid = (len(offsets)>=8 and np.linalg.norm(shift)<1.45 and np.max(scatter)<.2)
    return dict(status='registered' if valid else 'ambiguous_static_centroid',
                visits=len(offsets),median_offset_px=shift.tolist(),mad_px=scatter.tolist(),
                boundary_fits=int(sum(np.max(np.abs(offset))>=1.45 for offset in offsets)),
                applied_offset_px=shift.tolist() if valid else [0.,0.])
