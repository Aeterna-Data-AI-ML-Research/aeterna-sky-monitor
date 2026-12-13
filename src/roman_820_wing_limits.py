"""Upper limits on coherent WFI01-820 companion contamination using unsaturated pixels."""
import numpy as np
from scipy.ndimage import spline_filter
from scipy.stats import f as f_dist
from roman_datamodels import dqflags

from roman_820_audit_psf import field_psf
from roman_verification_timing import waves
from roman_visit_precision import aperture_geometry, aperture_weights


def source_indices(a, science, names):
    """Merge duplicate coordinates and prioritize the named catalog giant."""
    xy=np.median(a['xy'][science],axis=0)
    # The extraction's predeclared scene includes all >10%-brightness
    # candidates inside 40 px from the reference catalogue.
    order=[len(xy)-1,*range(1,len(xy)-1)]
    selected=[0]
    merged={}
    for j in order:
        previous=np.linalg.norm(xy[selected]-xy[j],axis=1)
        if np.min(previous)<1.2:
            merged[names[j-1]]=selected[int(np.argmin(previous))]
        else:
            selected.append(j)
    return selected, merged


def sky_mask(shape,xy,target):
    geom=aperture_geometry(shape,xy[target],3.)
    if geom is None:
        return None
    _,x,y,_,_=geom
    offset=np.linalg.norm(xy-xy[target],axis=1)
    other=np.flatnonzero((offset>1.4)&(offset<13))
    return np.any(np.hypot(x[None]-xy[other,0,None,None],y[None]-xy[other,1,None,None])<2.7,
                  axis=0)


def measure(image,err,dq,xy,psf,rmin,wrapped):
    y,x=np.indices(image.shape)
    sat=int(dqflags.pixel.SATURATED)
    flag=(dq!=0)|~np.isfinite(image)|~np.isfinite(err)|(err<=0)
    frame=image,err,dq,flag,0.
    exclusion=sky_mask(image.shape,xy,0)
    if exclusion is None:
        return []
    target=aperture_weights(frame,xy[0],3.,sky_exclude=exclusion,allow_masked_wings=True)
    if target is None:
        return []
    region,tx,ty,_,tw,_=target
    take=tw!=0
    source=float(tw[take]@image[region][take])
    if source<=0:
        return []
    output=[]
    for j,p in enumerate(xy[1:],1):
        dx=x-p[0];dy=y-p[1]
        r=np.hypot(dx,dy)
        masked_core=np.any((dq&sat!=0)&(r<=2.5))
        use=(r<=10)&~flag
        if wrapped[j] or masked_core:
            use &= r>=rmin
        separation=np.linalg.norm(xy-p,axis=1)
        for k in np.where((np.arange(len(xy))!=j)&(separation<13.5))[0]:
            use &= np.hypot(x-xy[k,0],y-xy[k,1])>2.7
        if use.sum()<65:
            continue
        v=field_psf(psf,dx[use],dy[use])
        x0=np.c_[v,np.ones(use.sum()),dx[use]/10,dy[use]/10]/err[use][:,None]
        norm=np.linalg.norm(x0,axis=0)
        if np.any(norm<=0) or np.linalg.cond(x0/norm)>150:
            continue
        operator=np.linalg.pinv(x0)
        y0=image[use]/err[use]
        b=operator@y0
        residual=y0-x0@b
        unc=np.linalg.norm(operator[0])*max(1.,1.4826*np.median(abs(residual-np.median(residual))))
        if not np.isfinite(unc) or unc<=0:
            continue
        shape=field_psf(psf,tx[take]-p[0],ty[take]-p[1])
        transfer_per_rate=float(abs(tw[take]@shape)/source)
        # Keep signed rates. A positivity/SNR cut on individual visits would
        # truncate the modulation precisely where the wings are faint.
        output.append((j,float(b[0]),float(unc),transfer_per_rate,int(use.sum()),bool(masked_core)))
    return output


def upper_bound(rows,t,centers,period):
    if len(rows)<30:
        return None
    time=t[[r['i'] for r in rows]]
    group=np.array([r['cohort'] for r in rows])
    rate=np.array([r['rate'] for r in rows])
    e=np.array([r['error'] for r in rows])
    pos=centers[[r['i'] for r in rows]]
    weights=1/e**2
    # Separate zero points by extraction cohort. Include the same subpixel
    # harmonics as the target test to reduce pointing-induced false power.
    terms=np.c_[np.sin(2*np.pi*pos),np.cos(2*np.pi*pos)]
    x=np.c_[np.eye(2)[group],terms,waves(time-time.mean(),[period])]
    used=x.any(0)
    x=x[:,used]
    if np.linalg.matrix_rank(x)<x.shape[1]:
        return None
    inv=np.linalg.inv((x.T*weights)@x)
    parms=inv@(x.T@(weights*rate))
    resid=rate-x@parms
    blocks=np.floor(time-time.min()).astype(int)
    labels=np.unique(blocks)
    if len(labels)<8:
        return None
    sums=np.vstack([x[blocks==k].T@(weights[blocks==k]*resid[blocks==k]) for k in labels])
    cov=(len(labels)/(len(labels)-1))*inv@(sums.T@sums)@inv
    cov=cov[-2:,-2:]
    # A confidence ellipse in two quadratures covers unknown companion phase.
    # Use its longest radius as a conservative bound on vector amplitude.
    semiamplitude=np.linalg.norm(parms[-2:])
    err=max(0.,float(np.linalg.eigvalsh(cov).max()))
    upper=semiamplitude+np.sqrt(err*2*f_dist.ppf(.95,2,len(labels)-1))
    median=float(np.median(rate))
    if median<=0 or not np.isfinite(upper):
        return None
    coeff=max(r['response'] for r in rows)*median
    scaled=100*upper/median
    return dict(visits=len(rows),one_hour_blocks=len(labels),median_rate=median,
                best_fit_semiamplitude_pp=float(100*semiamplitude/median),
                neighbor_95pct_ul_pp=float(scaled),transfer_coeff=float(coeff),
                actual_induced_leakage_pp=float(coeff*scaled))


def experiment(raw,science,visit_group,shifts,names,psf_models,periods,log):
    science_xy=raw['xy'][science]
    selected,merge=source_indices(raw,science,names)
    labels=[names[j-1] for j in selected[1:]]
    centers=science_xy[:,selected].copy()
    for i,v in enumerate(raw['visits'][science]):
        centers[i]+=shifts.get(str(v),(0.,0.))
    audited=(visit_group>0)
    # Fix the wing mask for the full series if the catalog source has any
    # saturated core in its used visits. Also apply it to both sparse targets.
    wrapped=np.zeros(len(selected),bool)
    y,x=np.indices(raw['data'][0].shape)
    saturated=int(dqflags.pixel.SATURATED)
    for j,k in enumerate(selected[1:],1):
        label=names[k-1]
        for i in np.flatnonzero(audited):
            m=np.hypot(x-centers[i,j,0],y-centers[i,j,1])<=2.5
            if np.any((raw['dq'][science[i]][m]&saturated)!=0):
                wrapped[j]=True
                break
        if label in ('OGLE-LMC-LPV-45339','931'):
            wrapped[j]=True
    data=[]
    for j,img in enumerate(psf_models):
        model=spline_filter(img,order=3)
        for i in np.flatnonzero(audited):
            idx=science[i]
            xy=centers[i]
            marks=measure(raw['data'][idx],raw['err'][i],raw['dq'][idx],xy,model,2.7,wrapped)
            for src,rate,error,response,pixels,sat in marks:
                data.append(dict(i=int(i),visit=str(raw['visits'][idx]),cohort=int(visit_group[i]-1),psf=j,
                           neighbor=labels[src-1],rate=rate,error=error,response=response,pixels=pixels,
                           saturated_core=sat,wing_only=bool(wrapped[src])))
        log('empirical_wing_timeseries','succeeded',psf_split=j,rows=len(data))
    limits=[]
    for j,label in enumerate(labels,1):
        for p in periods:
            # Each independent ePSF model gets its own measurement and bound.
            split=[upper_bound([r for r in data if r['psf']==k and r['neighbor']==label],
                               raw['bjd_hours'],centers[:,j]+raw['origin'][science],p) for k in range(len(psf_models))]
            keep=[r for r in split if r is not None]
            if len(keep)==len(psf_models):
                worst=max(keep,key=lambda r:r['actual_induced_leakage_pp'])
                limit=dict(neighbor_id=label,period_hr=p,transfer_coeff=worst['transfer_coeff'],
                           neighbor_95pct_ul_pp=worst['neighbor_95pct_ul_pp'],
                           actual_induced_leakage_pp=worst['actual_induced_leakage_pp'])
            else:
                limit=dict(neighbor_id=label,period_hr=p,transfer_coeff=None,
                           neighbor_95pct_ul_pp=None,actual_induced_leakage_pp=None)
            limits.append(dict(**limit,split_measurements=split,wing_only=bool(wrapped[j])))
    merges={label:'820' if k==0 else names[k-1] for label,k in merge.items()}
    return limits,data,merges

