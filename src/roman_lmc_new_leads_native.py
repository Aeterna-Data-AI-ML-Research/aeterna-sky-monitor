"""Native-pixel localization stress test for the WFI04 late-epoch repeat."""
from pathlib import Path

import numpy as np

from roman_lmc_new_leads import OUT, design, seal, sealed
from roman_lmc_new_leads_analysis import (
    compare_flux, fixed_score, measure_flux, read_scene, reference_psf, reference_stars, residual,
)


def fit_data(frames, xy, times, template, gain, model, offsets, mask, label, plan):
    """Fit all static and variable PSF terms directly on valid detector pixels."""
    grid_x,grid_y=np.meshgrid(np.arange(-1.5,1.51,.25),np.arange(-1.5,1.51,.25))
    grid=np.c_[grid_x.ravel(),grid_y.ravel()]
    static=np.flatnonzero(np.all(grid==0,axis=1)).item()
    pix_y,pix_x=np.indices(frames[0][0].shape)
    observations,shapes,base,tags=[],[],[],[]
    raw_flux=np.full(len(times),np.nan)
    error=raw_flux.copy()
    for i,((image,noise,_,bad,_),(x,y)) in enumerate(zip(frames,xy)):
        if not mask[i]:
            continue
        dx,dy=pix_x-x,pix_y-y
        radius=np.hypot(dx,dy)
        ok=(radius<=6.5)&~bad
        if ok.sum()<65:
            continue
        w=gain[i]/noise[ok]
        sky=np.c_[np.ones(ok.sum()), dx[ok]/6.5, dy[ok]/6.5]*w[:,None]
        light=residual(sky,image[ok]*w/gain[i])
        psfs=model.evaluate(pix_x[ok,None],pix_y[ok,None],1.,x+grid[:,0],y+grid[:,1])*w[:,None]
        psfs=residual(sky,psfs)
        profile=psfs[:,static]
        den=profile@profile
        if den<=0:
            continue
        raw_flux[i]=profile@light/den
        error[i]=1/np.sqrt(den)
        observations.append(light)
        shapes.append(psfs * template[i])
        base.append(profile[:,None]*offsets[i,:])
        tags.append(np.full(len(light),i))
    valid=np.isfinite(raw_flux)&(error>0)
    n=int(valid.sum())
    if n<16 or np.median(raw_flux[valid])<=0:
        return dict(label=label,n=n,status='unusable_positive_flux_scale')
    scale=float(np.median(raw_flux[valid]))
    y=raw_flux/scale-1
    temporal=fixed_score(times,y,error/scale,template,offsets,plan)
    y0=np.concatenate(observations)
    m=np.vstack(shapes)
    nuisance=np.vstack(base)
    vi=np.concatenate(tags)
    # Per-visit sky planes and shared static source terms are removed before
    # comparing candidate locations for the frozen waveform coefficient.
    def search(take):
        yy=residual(nuisance[take],y0[take])
        x=residual(nuisance[take],m[take])
        z=(yy@x)/np.sqrt(np.maximum(1.e-20,np.sum(x*x,axis=0)))
        best=int(np.argmax(z))
        return grid[best],z
    dxdy,z=search(np.ones(len(y0),bool))
    blocks=np.floor(times-times.min()).astype(int)
    jack=np.array([search(blocks[vi]!=block)[0] for block in np.unique(blocks[valid])])
    return dict(label=label,n=n,rate_scale=scale,timing=temporal,
                delta_xy_px=dxdy.tolist(),target_score=float(z[static]),peak_score=float(np.max(z)),
                leave_one_hour_out_min_px=jack.min(axis=0).tolist(),
                leave_one_hour_out_max_px=jack.max(axis=0).tolist(),
                peak_on_grid_edge=bool(np.max(abs(dxdy))>=1.5))


def run(record):
    plan=sealed('freeze.json','preregistered')
    coverage=sealed('coverage.json','coverage_sealed')
    acq=sealed('cutouts.json','stamps_sealed')
    target=next(r for r in plan['target_list'] if r['field']=='WFI04')
    field=target['field']
    rows=sorted((r for r in acq[field] if r['status']=='verified' and r['epoch']=='CAR-166'),
                key=lambda r:r['utc'])
    frames,xy,worlds,t=read_scene(rows,target['sky'],field,record)
    times=t-coverage[field]['origin']
    refs=reference_stars(frames,xy,worlds)
    flux,err,scene,shifts=measure_flux(frames,xy,worlds,refs)
    aperture,aperture_err,_,_,_,gain=compare_flux(flux[:,:,1],err[:,:,1])
    xy+=shifts
    model,support=reference_psf(frames,scene,field+'-native',record)
    if model is None:
        raise ValueError('The reference-star PSF is unsupported in native pixels')
    wave=design(times,target['period_h'],target['harmonics'])@np.array(target['coeff'])
    one=np.ones((len(times),1))
    fraction=2*np.pi*xy
    phase=np.c_[one,np.sin(fraction),np.cos(fraction)]
    clean=np.isfinite(flux[:,0,1])
    all_visits=np.ones(len(times),bool)
    tests=[
        fit_data(frames,xy,times,wave,gain,model,one,clean,'clean_aperture_visits',plan),
        fit_data(frames,xy,times,wave,gain,model,phase,clean,'clean_pixel_phase_adjusted',plan),
        fit_data(frames,xy,times,wave,gain,model,phase,all_visits,'all_valid_pixels_phase_adjusted',plan),
    ]
    result=dict(field=field,source=target['source'],psf=support,tests=tests,
                phase_adjusted_aperture=fixed_score(times,aperture,aperture_err,wave,phase,plan),
                note='Post-hoc native-pixel localization test on the same late-epoch scans.')
    print(result,flush=True)
    seal('WFI04_native_stress.json','native_stress_sealed',result,record)
