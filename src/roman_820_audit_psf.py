"""Wide local F146 ePSF and native aperture injection for WFI01-820."""
from hashlib import sha256
import io
from pathlib import Path

import asdf
import numpy as np
from scipy.ndimage import binary_dilation, gaussian_filter, map_coordinates, spline_filter
from scipy.stats import binned_statistic_2d
from scipy.spatial import cKDTree

from real_photometry import sources
from roman_visit_precision import aperture_geometry, aperture_weights

WING=36
OS=4


def star_catalog(path,pos):
    with np.load(path) as a:
        coords=a['sky'].T
        delta=(coords-pos)*[np.cos(np.deg2rad(pos[1])),1.]
        dist=np.linalg.norm(delta,axis=1)*3600/.11
        keep=(dist>45)&(dist<260)&(a['ratio']<=.20)&(~a['saturated'])&np.isfinite(a['brightness'])&(a['brightness']>0)
        refs=np.flatnonzero(keep)[np.argsort(a['brightness'][keep])[-48:]]
        bright=np.isfinite(coords).all(1)&(a['brightness']>0)
    return coords[refs],coords[bright],refs


def PSF_samples(paths,ref,catalog,ids,log):
    take=[{},{}]
    used=[set(),set()]
    radius=WING
    yy,xx=np.mgrid[-radius:radius+1,-radius:radius+1]
    px=np.hypot(xx,yy)
    for path,row,digest in paths:
        raw=path.read_bytes()
        assert sha256(raw).hexdigest()==digest
        with asdf.open(io.BytesIO(raw),lazy_load=True) as f:
            a,e,q=(np.asarray(f[k]) for k in ('data','err','dq'))
            pos,others=[np.asarray(f['wcs'].invert(*x.T,with_bounding_box=False)).T-row['bounds'] for x in (ref,catalog)]
        mask=(q!=0)|~np.isfinite(a)|~np.isfinite(e)|(e<=0)
        good=a[~mask]
        bg=np.median(good); sigma=1.4826*np.median(abs(good-bg))
        detcat,det=sources(np.where(mask,0.,a-bg),mask,sigma)
        fluxes=np.asarray(detcat['flux'])
        dis,idx=cKDTree(det).query(pos)
        middle=np.median(det[idx[dis<1.3]]-pos[dis<1.3],axis=0)
        if not np.isfinite(middle).all():
            continue
        others=np.vstack([others+middle,det])
        saturated_halo=binary_dilation((q&2)!=0,iterations=5)
        for j,(p,dist) in enumerate(zip(pos,dis)):
            if dist>1.5:
                continue
            p=det[idx[j]]
            i,k=np.rint(p).astype(int)
            if not (radius<=i<a.shape[1]-radius and radius<=k<a.shape[0]-radius):
                continue
            x,y=i+xx,k+yy
            frame=a[y,x]
            fit=(~mask[y,x])&(~saturated_halo[y,x])&(px<=radius)
            core=np.hypot(x-p[0],y-p[1])<=3
            local=np.linalg.norm(det-p,axis=1)
            if np.any((local>1.4)&(local<7.)&(fluxes>.1*fluxes[idx[j]])):
                continue
            for nei in others[np.linalg.norm(others-p,axis=1)<radius+4]:
                dist=np.linalg.norm(nei-p)
                if dist>1.4:
                    fit &= (np.hypot(x-nei[0],y-nei[1])>3)|core
            ring=fit&(px>=radius-5)
            if not fit[core].all() or ring.sum()<120:
                continue
            err=np.linalg.norm(e[y[core],x[core]])
            sub=frame-np.median(frame[ring])
            flux=sub[core].sum()
            if flux<=40*err:
                continue
            take[j%2].setdefault(int(ids[j]),[]).append(np.c_[x[fit]-p[0],y[fit]-p[1],sub[fit]/flux])
            used[j%2].add(int(ids[j]))
    edges=(np.arange(-radius*OS,radius*OS+2)-.5)/OS
    model=[]
    before=[]
    for j in range(2):
        stamps=sum(len(a) for a in take[j].values())
        if len(used[j])<4 or stamps<25:
            raise ValueError(f'Insufficient extended ePSF references in split {j}: {len(used[j])} stars, {stamps} samples')
        x,y,a=np.concatenate([m for ls in take[j].values() for m in ls]).T
        med=binned_statistic_2d(y,x,a,statistic='median',bins=[edges,edges])[0]
        # Estimate extended wings in radial and angular bins, giving one
        # contribution per reference star. The oversampled core alone cannot
        # distinguish sparse outer bins from an unresolved field source.
        r_edges=np.arange(0,WING+2,1.)
        phi_edges=np.linspace(0,2*np.pi,25)
        star_wings=[]
        for ls in take[j].values():
            xx,yy,v=np.concatenate(ls).T
            r=np.hypot(xx,yy)
            phi=np.arctan2(yy,xx)%(2*np.pi)
            star_wings.append(binned_statistic_2d(r,phi,v,statistic='median',bins=[r_edges,phi_edges])[0])
        stack=np.asarray(star_wings)
        import warnings
        with warnings.catch_warnings():
            warnings.simplefilter('ignore',RuntimeWarning)
            sector=np.nanmedian(stack,axis=0)
            radial_baseline=np.nanmedian(sector,axis=1)
        under=(np.isfinite(stack).sum(0)<max(3,len(stack)//2))
        wing=np.where(~under&np.isfinite(sector),sector,np.nan_to_num(radial_baseline)[:,None])
        wing=gaussian_filter(wing,(.65,.5),mode=('nearest','wrap'))
        m=np.isfinite(med)
        y,x=(np.indices(med.shape)-radius*OS)/OS
        radial=np.hypot(y,x)
        angle=np.arctan2(y,x)%(2*np.pi)
        wing=np.pad(wing,((0,0),(1,1)),mode='wrap')
        sampled=map_coordinates(wing,[np.maximum(0,radial-.5),angle*24/(2*np.pi)+.5],order=1,mode='nearest')
        def smooth(width):
            return gaussian_filter(np.where(m,med,0),width)/np.maximum(gaussian_filter(m.astype(float),width),1e-5)
        blend=np.clip((radial-3.)/4.,0,1)
        img=(1-blend)*smooth(.75)+blend*sampled
        img*=np.clip((radius-radial)/2.,0,1)
        model.append(img)
        before.append(dict(reference_samples=stamps,stars=sorted(used[j]),grid_support=float(m.mean()),
                           wing_support=float((~under[7:WING]).mean()),
                           peak_radius_px=float(radial.flat[np.argmax(img)])))
    log('empirical_psf','succeeded',splits=before,oversampling=OS,wing_radius_px=WING)
    return np.array(model),before


def field_psf(psf,x,y):
    return map_coordinates(psf,[WING*OS+y*OS,WING*OS+x*OS],order=3,prefilter=False)


def injection_test(raw,err_by_index,indices,psfs,names,adjust,log):
    result={k:[] for k in names}
    psfs=[spline_filter(psf,order=3) for psf in psfs]
    for i in indices:
        image,err,dq=raw['data'][i],err_by_index[i],raw['dq'][i]
        mask=(dq!=0)|~np.isfinite(image)|~np.isfinite(err)|(err<=0)
        xy=raw['xy'][i]+adjust[i]
        target=xy[0]
        if not (np.isfinite(target).all()):
            continue
        frame=image,err,dq,mask,0.
        s=aperture_geometry(image.shape,target,3.)
        if s is None:
            continue
        _,xx,yy,_,_=s
        blocked=np.zeros(xx.shape,bool)
        for near in xy[1:]:
            if 1.4<np.linalg.norm(near-target)<13.:
                blocked |= np.hypot(xx-near[0],yy-near[1])<2.7
        ap=aperture_weights(frame,target,3.,sky_exclude=blocked,allow_masked_wings=True)
        if ap is None:
            continue
        region,x,y,_,weight,_=ap
        m=weight!=0
        flux=float(weight[m]@image[region][m])
        if flux<=0:
            continue
        sy,sx=np.indices(image.shape)
        aperture_rates={}
        sat={}
        for j,z in enumerate(xy[1:],1):
            gs=aperture_geometry(image.shape,z,3.)
            if gs is None:
                continue
            _,xr,yr,_,_=gs
            exclude=np.zeros(xr.shape,bool)
            for k in np.where((np.linalg.norm(xy-z,axis=1)>1.4)&(np.linalg.norm(xy-z,axis=1)<13.))[0]:
                exclude |= np.hypot(xr-xy[k,0],yr-xy[k,1])<2.7
            sat[j]=bool(np.any((dq&2!=0)&(np.hypot(sx-z[0],sy-z[1])<2.4)))
            peer=aperture_weights(frame,z,3.,sky_exclude=exclude,allow_masked_wings=True)
            if peer is not None:
                rg,xx,yy,_,pw,_=peer
                used=pw!=0
                f=float(pw[used]@image[rg][used])
                se=float(np.linalg.norm(pw[used]*err[rg][used]))
                if f>8*se:
                    aperture_rates[j]=(rg,xx,yy,pw,used,f)
        for split,psf in enumerate(psfs):
            for j,name in enumerate(names,1):
                offset=xy[j]-target
                if np.linalg.norm(offset)>38:
                    continue
                if j in aperture_rates:
                    _,xx,yy,pw,used,f=aperture_rates[j]
                    response=float(pw[used]@field_psf(psf,xx[used]-xy[j,0],yy[used]-xy[j,1]))
                    if response<=.20:
                        continue
                    amplitude=f/response
                    method='neighbor_core_aperture'
                else:
                    # Local wing-only estimate when the core is saturated or
                    # unusable. A global crowded-field solution can extrapolate
                    # enormous fluxes for sources outside its fitting window.
                    dx=sx-xy[j,0]; dy=sy-xy[j,1]
                    radius=np.hypot(dx,dy)
                    use=(radius<=12)&~mask
                    if sat.get(j,False):
                        use &= radius>=2.5
                    for k,z in enumerate(xy):
                        if k!=j and np.linalg.norm(z-xy[j])<16:
                            use &= np.hypot(sx-z[0],sy-z[1])>3.7
                    if use.sum()<90:
                        continue
                    template=field_psf(psf,dx[use],dy[use])
                    X=np.c_[template,np.ones(use.sum()),dx[use]/12.,dy[use]/12.]
                    xw=X/err[use][:,None]
                    col=np.linalg.norm(xw,axis=0)
                    if col[0]<=0 or np.linalg.cond(xw/col)>100:
                        continue
                    ext=np.linalg.pinv(xw)
                    amplitude=(ext@(image[use]/err[use]))[0]
                    residual=image[use]/err[use]-xw@(ext@(image[use]/err[use]))
                    error=np.linalg.norm(ext[0])*max(1.,np.std(residual))
                    if amplitude<5*error:
                        continue
                    method='local_wing_fit'
                if amplitude<=0:
                    continue
                shape=field_psf(psf,x[m]-xy[j,0],y[m]-xy[j,1])
                added=.1*amplitude*shape
                before=float(weight[m]@image[region][m])
                after=float(weight[m]@(image[region][m]+added))
                bleed=100*(after-before)/flux
                result[name].append(dict(index=int(i),psf=split,flux=float(amplitude),scale_method=method,
                    bleed_pp=float(bleed),distance_px=float(np.linalg.norm(offset)),
                    core_sat=sat.get(j,False)))
    log('empirical_psf_neighbor_injection','succeeded',usable_source_models=sum(len(v)>0 for v in result.values()),
        measurements=sum(len(v) for v in result.values()),input_visits=len(indices))
    return result

