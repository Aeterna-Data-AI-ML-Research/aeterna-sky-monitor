"""Native-pixel phase localization and matched injection diagnostics."""
import hashlib
import io
import json
import tarfile
import warnings

import asdf
import numpy as np
from scipy.ndimage import gaussian_filter, maximum_filter
from scipy.optimize import least_squares
from roman_verification_timing import waves


def gauss_center(image, origin=(0.,0.)):
    yy,xx=np.indices(image.shape)-np.array(image.shape)[:,None,None]//2
    x,y=xx-origin[0], yy-origin[1]
    m=(np.hypot(x,y)<3.2)&np.isfinite(image)
    if m.sum()<17:
        raise ValueError("Unsupported difference-image core")
    v=image[m]
    def f(b):
        a,bg,dx,dy,sx,sy=b
        return a*np.exp(-.5*((x[m]-dx)**2/sx**2+(y[m]-dy)**2/sy**2))+bg-v
    start=[max(1e-10,v.max()-np.median(v)),np.median(v),0.,0.,.8,.8]
    result=least_squares(f,start,bounds=([0,-np.inf,-1.8,-1.8,.35,.35],
                                        [np.inf,np.inf,1.8,1.8,2,2]))
    if result.x[0] <= 0 or np.any(np.abs(result.x[2:4])>=1.79):
        raise ValueError("No supported Gaussian peak in the phase map")
    return result.x


def read_samples(archive, target, sky, visit_time, radius=16):
    with tarfile.open(archive) as tar:
        rows=json.load(tar.extractfile('events.json'))[target]
        result=[]
        for row in rows:
            v=row['visit']
            if v not in visit_time:
                continue
            content=tar.extractfile(row['member']).read()
            if hashlib.sha256(content).hexdigest()!=row['sha256']:
                raise ValueError(f"Cutout checksum changed for {v}")
            with asdf.open(io.BytesIO(content),lazy_load=False) as f:
                xy=np.array(f['wcs'].invert(*np.asarray(sky).T,with_bounding_box=False)).T-row['bounds']
                cx,cy=np.rint(xy[0]).astype(int)
                # Pad only unsupported margins. No interpolation or image warping.
                data=[]; shape=(2*radius+1,)*2
                xx,yy=np.arange(cx-radius,cx+radius+1),np.arange(cy-radius,cy+radius+1)
                for name in ('data','err','dq'):
                    a=np.asarray(f[name])
                    xb, yb = (xx>=0)&(xx<a.shape[1]), (yy>=0)&(yy<a.shape[0])
                    out=np.full(shape,np.nan if name!='dq' else 1.)
                    out[np.ix_(yb,xb)]=a[np.ix_(yy[yb],xx[xb])]
                    data.append(out)
                result.append((v,visit_time[v],*data,xy-[cx,cy]))
    result.sort(key=lambda r:r[1])
    return result


def phase_maps(samples, periods, coefficients, inject=True, peers=()):
    visits,t,im,err,dq,xy=zip(*samples)
    t=np.asarray(t)
    im,err,dq,xy=map(np.asarray,(im,err,dq,xy))
    size=im.shape[-1]
    h=size//2
    gy,gx=np.mgrid[-h:h+1,-h:h+1]
    radius=np.hypot(gx,gy)
    good=(dq==0)&np.isfinite(im)&np.isfinite(err)&(err>0)
    seen_core=(radius<2.4)
    strict=good[:,seen_core].all(1)
    im=im-np.nanmedian(np.where(good,im,np.nan),axis=(1,2))[:,None,None]
    with warnings.catch_warnings():
        warnings.filterwarnings("ignore",message="All-NaN slice encountered",category=RuntimeWarning)
        ref=np.nanmedian(np.where(good,im,np.nan),axis=0)
    static=gauss_center(ref)
    smooth=gaussian_filter(np.nan_to_num(ref),.55)
    grad=np.gradient(smooth)
    k=np.stack([np.ones_like(gx),smooth,*grad,gaussian_filter(smooth,1)-smooth],axis=-1)
    annulus=(radius>4.7)&(radius<h-1)
    for cx,cy in np.median(xy[:,1:,:],axis=0):
        annulus &= np.hypot(gx-cx,gy-cy)>3.5
    kernels=[]
    for i,u in enumerate(im):
        use=annulus&good[i]&np.isfinite(ref)
        e=err[i,use]
        kernels.append(np.linalg.lstsq(k[use]/e[:,None],(u[use]-ref[use])/e,rcond=None)[0])
    sub=xy[:,0,:]
    x,y=sub.T
    phase=waves(t,periods)
    for j,v in enumerate(np.array(coefficients).reshape(-1,2)):
        u=v/np.linalg.norm(v)
        phase[:,2*j:2*j+2]= phase[:,2*j:2*j+2] @ np.array([u,[-u[1],u[0]]]).T
    design=np.c_[np.ones(len(x)),x,y,x*x,y*y,x*y,np.asarray(kernels)[:,1:],phase]
    mask,index=np.unique(good.reshape(len(x),-1).T,axis=0,return_inverse=True)
    flat=im.reshape(len(x),-1)-ref.ravel()
    groups=np.floor(t-t.min()).astype(int)
    subrel=(sub-np.median(sub,axis=0))
    # The injected response is evaluated on the actual pixel centers as phases
    # change. Target injection leaves the off-target kernel masks unchanged.
    phi=phase[:,0]
    model=static[0]*np.exp(-.5*(((gx[None]-static[2]-subrel[:,0,None,None])/static[4])**2+
                                ((gy[None]-static[3]-subrel[:,1,None,None])/static[5])**2))
    injected=.03*phi[:,None]*model.reshape(len(x),-1)
    def maps(take,simulation=None):
        out=np.full((2*len(periods),size*size),np.nan)
        for m,j in zip(mask,range(len(mask))):
            use=take&m
            if use.sum()<max(.45*len(x),design.shape[1]+4):
                continue
            select=np.flatnonzero(index==j)
            yy=(flat if simulation is None else simulation)[use][:,select]
            out[:,select]=np.linalg.pinv(design[use])[-len(out):]@yy
        return out.reshape(len(out),size,size)
    full=maps(np.ones(len(x),bool))
    ctrl=[]
    for label,px,py in peers:
        xx,yy=gx-px,gy-py
        use=(np.hypot(xx,yy)<2.5)&np.isfinite(full[0])&np.isfinite(ref)
        if use.sum()<13:
            continue
        # Estimate a fixed-frequency fractional peak with a local wing/sky fit.
        w=np.exp(-.5*((xx[use]/static[4])**2+(yy[use]/static[5])**2))
        a=np.c_[w,np.ones(len(w)),xx[use],yy[use]]
        if np.linalg.cond(a)<1000:
            peak=np.linalg.lstsq(a,ref[use],rcond=None)[0][0]
            if peak>0:
                co=np.linalg.lstsq(a,full[:,use].T,rcond=None)[0][0]
                ctrl.append(dict(source=label, peak=float(peak), fractional_pp=(100*co/peak).tolist(),
                                 coefficients=co.tolist(),dx=float(px),dy=float(py)))
    est=[]
    omitted=[]
    for b in np.unique(groups):
        if (groups==b).sum()>2:
            omitted.append(maps(groups!=b))
    if len(omitted)<5:
        raise ValueError("Insufficient one-hour deletion groups")
    bias=(gauss_center(maps(np.ones(len(x),bool),injected)[0])[2:4]-static[2:4]).tolist()
    # Reuse the measured masks and kernel design for each injected neighbor.
    # Hold the off-target kernel fixed to isolate direct template leakage.
    core=(radius<3.2)&np.isfinite(full[0])
    target_shape=np.exp(-.5*(((gx-static[2])/static[4])**2+((gy-static[3])/static[5])**2))
    a=np.c_[target_shape[core],np.ones(core.sum()),gx[core],gy[core]]
    for peer in ctrl:
        idx=[row[0] for row in peers].index(peer['source'])
        dx=xy[:,idx+1,0]-np.median(xy[:,idx+1,0])
        dy=xy[:,idx+1,1]-np.median(xy[:,idx+1,1])
        # A Gaussian core is an explicit linear leakage test. Wide wings and
        # saturation structure require a separate empirical template check.
        signal=.1*phi[:,None,None]*peer['peak']*np.exp(-.5*(
           ((gx-peer['dx']-dx[:,None,None])/static[4])**2+
           ((gy-peer['dy']-dy[:,None,None])/static[5])**2))
        simulated=maps(np.ones(len(x),bool),signal.reshape(len(x),-1))[0]
        coeff=np.linalg.lstsq(a,simulated[core],rcond=None)[0][0]
        peer['gaussian_leakage_pp']=float(100*abs(coeff)/static[0])
        matrices=[]
        near=np.hypot(gx-peer['dx'],gy-peer['dy'])<2.5
        good_cores=near&np.isfinite(full[0])&np.isfinite(omitted).all(axis=(0,1))
        if good_cores.sum()>=13:
            h=np.exp(-.5*(((gx[good_cores]-peer['dx'])/static[4])**2+
                            ((gy[good_cores]-peer['dy'])/static[5])**2))
            b=np.c_[h,np.ones(len(h)),gx[good_cores],gy[good_cores]]
            for j in range(0,len(full),2):
                amp=np.linalg.lstsq(b,full[j,good_cores],rcond=None)[0][0]
                vals=np.asarray(omitted)[:,j,good_cores]@np.linalg.pinv(b)[0]
                e=np.std(vals)*np.sqrt(len(vals)-1)
                matrices.append(dict(amplitude=float(amp),block_se=float(e)))
        peer['phase_amplitudes']=matrices
    for j,p in enumerate(periods):
        try:
            center=gauss_center(full[2*j])
            arr=np.array([gauss_center(a[2*j])[2:4] for a in omitted])
            cov=np.cov(arr.T,bias=True)*(len(arr)-1)
            if np.linalg.det(cov)<=0:
                raise ValueError("Singular deletion covariance")
            displacement=center[2:4]-static[2:4]
            est.append(dict(period_h=p,delta=displacement.tolist(),covariance=cov.tolist(),
                     radial_px=float(np.linalg.norm(displacement)),peak_pp=float(100*center[0]/static[0]),
                     max_jackknife_change_px=float(np.linalg.norm(arr-center[2:4],axis=1).max()),
                     jackknife_xy=arr.tolist()))
        except ValueError as e:
            est.append(dict(period_h=p,error=str(e)))
    projected=np.median(xy,axis=0)
    quality=dq.astype(np.uint32)
    from roman_datamodels import dqflags
    flags={name:int(np.sum(np.any((quality[:,seen_core]&int(getattr(dqflags.pixel,name)))!=0,axis=1)))
           for name in ('SATURATED','JUMP_DET','PERSISTENCE')}
    return dict(visits=list(visits), strict_visits=[v for v,k in zip(visits,strict) if k],
                all_pixel_flags=int((dq!=0).sum()), core_usable_fraction=float(good[:,seen_core].mean()),
                target_core_flagged_visits=flags, fractional_centers=sub.tolist(),
                projected_xy=projected.tolist(),static_xy=static[2:4].tolist(),injection_bias_xy=bias,
                modes=est,native_control_peaks=ctrl, deletion_blocks=len(omitted)), full, ref

