"""Offline phased images and competing light-curve models for wfi09-fresh-2986."""
import csv
import json
import os
import sqlite3
import sys
from contextlib import closing
from datetime import datetime
from pathlib import Path

import numpy as np
from progress import progress_run, network_disabled, file_sha256 as sha
from roman_lmc_sprint7 import check, read, rows, BATCH, SEED

OUT=Path("sprint9")
DB=OUT/"progress.sqlite3"
S8=Path("sprint8")
S7=Path("result")
LOCK="7bda33ac70ee7ab27f4088ca0807b8c7c9dfb679b22c853ac01321a616befdf5"
S6=Path("outputs/roman-verification/20261218T111021Z-sprint6")
UID="wfi09-fresh-2986"


def save(name,x):
    (OUT/name).write_text(json.dumps(x,indent=2,allow_nan=False,default=lambda v:v.tolist())+"\n")


def table(name,records):
    with (OUT/name).open("w",newline="") as f:
        w=csv.DictWriter(f,fieldnames=list(records[0]))
        w.writeheader()
        w.writerows(records)


def hours(rs):
    epoch=datetime.fromisoformat(read(S8/"timing.json")["origin_utc"])
    return np.array([(datetime.fromisoformat(r["utc"])-epoch).total_seconds()/3600 for r in rs])


def prepare(log):
    from roman_lmc_microstamps import header_tree,source_key
    from roman_lmc_microstamps_science import frame_for,reference_shift
    from roman_lmc_sprint7 import checked,ROOT as s6_lock
    root=Path("outputs/roman-lmc-discovery/repeat-audit")
    meta=read(S8/"M_inputs.json")
    path=root/"repeat-micro-acquire_report.json"
    scene=Path("tmp/roman-lmc-discovery/wfi09-fresh_pixels.npz")
    check(sha(path)==meta["manifest"] and sha(scene)==meta["scene"],"M digests")
    check(sha(S6/"SHA256SUMS")==s6_lock,"S6 digest")
    neighbors=next(x for x in read(checked(S6,"leakage.json")) if x["source"]=="2986")
    with np.load(scene) as d:
        psfs=[d[k] for k in ("fitted","truth")]
    report=read(path)
    points={source_key(r):r for r in report["points"] if r["patch"]=="wfi09-fresh"}
    ids=points[UID]["scene"]+["extra_peak"]
    catalog={r["visit"]:r for r in report["results"]}
    m=rows(S8/"M_native.csv")
    with np.load(S8/"M_measurements.npz") as z:
        check(z["source"][0]==UID,"target")
        rates=z["rates"][:,0,0]
    frames=[]
    visits=[]
    for i,row in enumerate(m):
        if row["arm"] not in ("0","1") or row["valid"]!="True":
            continue
        v=row["visit"]
        r=catalog[v]
        check(row["utc"]==r["utc"] and r["status"]=="verified",v)
        stamp=Path("native")/(v+".npz")
        header=Path("tmp/roman-lmc-discovery/repeat-audit/micro-headers")/(v+".asdf")
        check([sha(header),sha(stamp)]==meta["stamps"][v],v)
        _,w,identity=header_tree(header.read_bytes())
        check(identity==(v,"WFI09","F146"),v)
        keys=[k for k in r["keys"] if k in points]
        sky=[points[k]["sky_deg"] for k in keys]
        xy=np.array(w.invert(*np.concatenate(sky).T,with_bounding_box=False)).T
        pos=np.split(xy,np.cumsum(list(map(len,sky)))[:-1])
        with np.load(stamp) as z:
            shifts=[]
            for j,k in enumerate(keys):
                a=r["keys"].index(k)
                origin=z["origins"][a]
                frame=frame_for(z,a)
                if k==UID:
                    center=pos[j]-origin
                    target=frame[:3]
                elif points[k]["role"]=="reference":
                    d=reference_shift(frame,pos[j][0]-origin)
                    if d is not None:
                        shifts.append(d)
        check(len(shifts)>=3,v)
        center+=np.median(shifts,axis=0)
        center=np.vstack([center,center[0]+neighbors["offsets"][-1]])
        gain=rates[i]/(float(row["flux"])*meta["level"])
        check(gain>0 and len(center)==len(ids),v)
        visits.append(row)
        frames.append((*target,center,gain,rates[i]))
    arm=np.array([int(r["arm"]) for r in visits])
    t=hours(visits)
    check(len({r["visit"] for r in visits})==402 and sum(arm==0)==208 and
          min(t[arm==1])-max(t[arm==0])>=.5,"split")
    data,err,dq,centers,gain,rate=map(np.asarray,zip(*frames))
    np.savez_compressed(OUT/"frames.npz",data=data,err=err,dq=dq,centers=centers,
                        gain=gain,psfs=psfs,arm=arm,t=t,rate=rate,ids=np.array(ids,dtype=str))
    table("visits.csv",visits)
    save("inputs.json",dict(batch=BATCH,prior=LOCK,scene=meta["scene"],image=os.environ["IMAGE"],
        seed=SEED,uid=UID,neighbors=neighbors["offsets"],ids=ids,periods_h=[4.2,8.4]))
    print("Prepared",len(frames),ids,np.percentile(gain,[0,50,100]),np.shape(psfs))
    log("verified_native","succeeded",batch=BATCH,visits=len(frames),digest=sha(OUT/"frames.npz"))


def extract(log):
    from photutils.psf import ImagePSF
    from scipy.ndimage import map_coordinates
    from roman_lmc_offline_colors import profile
    from roman_visit_precision import aperture_weights
    with np.load(OUT/"frames.npz") as z:
        models=[ImagePSF(p,oversampling=4) for p in z["psfs"]]
        t,arm,ids=[z[k] for k in ("t","arm","ids")]
        frames=[z[k] for k in ("data","err","dq","centers","gain","rate")]
    estimates=[]
    images=[]
    for im,err,dq,c,gain,original in zip(*frames,strict=True):
        mask=(dq!=0)|~np.isfinite(im+err)|(err<=0)
        aperture=aperture_weights((im,err,dq,mask,0.),c[0],3.,allow_masked_wings=True)
        check(aperture is not None,"native aperture")
        box,x,y,_,weights,_=aperture
        good=~mask[box]
        sky=np.stack([np.ones_like(x),(x-c[0,0])/10,(y-c[0,1])/10],axis=-1)
        p=np.stack([[profile(m,x,y,a) for a in c] for m in models])
        e=err[box][good].astype(float)
        a=im[box][good].astype(float)
        per=[]
        for j,m in enumerate(models):
            # Reconstruct the exact Sprint 8 aperture operator, including the three
            # subtracted sources. The fourth peak was absent in that extraction.
            scene=p[j,:,good]
            basis=np.column_stack([scene[:,:4],sky[good]])
            op=np.linalg.pinv(basis/e[:,None])/e
            w=weights[good]
            aperture_op=(w-(w@scene[:,1:4])@op[1:4])/(w@scene[:,0])
            raw=aperture_op@a
            if j==0:
                check(np.isclose(raw,original,rtol=1e-5,atol=1e-6),"S8 replay mismatch")
            # Differential PSF fit on native pixels. Coefficients of the two
            # derivatives are the target's first moments in flux times pixels.
            d=np.eye(2)*.02
            deriv=np.stack([(profile(m,x,y,c[0]+v)-profile(m,x,y,c[0]-v))/.04 for v in d])
            full=np.column_stack([scene,deriv[:,good].T,sky[good]])
            check(np.linalg.matrix_rank(full)==10,"singular scene")
            operator=np.linalg.pinv(full/e[:,None])/e
            pars=operator@a/gain
            alt=p[1-j,:,good]
            # Unit perturbations are exact linear injections with the fixed
            # masks and weights. Include same-PSF and mismatched-PSF transfer.
            responses=np.stack([aperture_op@scene,aperture_op@alt])
            moment_response=(operator@alt[:,0])[[0,5,6]]
            per.append((pars[:7],responses,moment_response,raw/gain))
            if j==0:
                # Retain neighbors in the aligned diagnostic images.
                residual=im[box]/gain-sky@pars[-3:]
                yy,xx=np.mgrid[-9:10,-9:10]
                images.append(map_coordinates(np.where(good,residual,np.nan),
                    [yy+c[0,1]-y[0,0],xx+c[0,0]-x[0,0]],order=1,cval=np.nan))
        estimates.append(per)
    rates,transfer,inject,aper=[np.array([[e[k] for e in visit] for visit in estimates]) for k in range(4)]
    np.savez_compressed(OUT/"projection.npz",rates=rates,transfer=transfer,inject=inject,aper=aper,
        images=images,t=t,arm=arm,ids=ids,delta=np.median(frames[3]-frames[3][:,:1],axis=0))
    print("Native aperture matched",len(t),"visits, PSF scene medians",np.median(rates,axis=0))
    log("aperture_replay","succeeded",batch=BATCH,n=len(t),sha256=sha(OUT/"projection.npz"))


def design(t,p=8.4):
    phase=2*np.pi*t/p
    return np.column_stack([np.ones(len(t))]+[f(k*phase) for k in (1,2,4) for f in (np.cos,np.sin)])


def jack(v):
    return np.cov(v.T,ddof=0)*(len(v)-1)


def envelope(c,cov):
    return np.linalg.norm(c)+np.sqrt(5.991465*max(0,np.linalg.eigvalsh(cov)[-1]))


def location(beta,ix):
    variable=beta[ix][:,[0,5,6]]
    return (variable[:,0]@variable[:,1:])/(variable[:,0]@variable[:,0])-beta[0,5:7]/beta[0,0]


def phased(log):
    with np.load(OUT/"projection.npz") as z:
        t,arm,ids,delta,images,rates,tr,inject,aper=[z[k] for k in
            ("t","arm","ids","delta","images","rates","transfer","inject","aper")]
    details=[]
    leakage=[]
    maps={}
    for split,i in [("discovery",arm==0),("holdout",arm==1),("combined",arm>=0)]:
        x=design(t[i])
        op=np.linalg.pinv(x)
        blocks=np.floor((t[i]-t[i].min())*2).astype(int)
        omit=[blocks!=k for k in np.unique(blocks)]
        leave=[np.linalg.pinv(x[k]) for k in omit]
        # Harmonic image coefficients in registered detector axes. Skip pixels
        # lacking coverage. Native estimates below avoid interpolation bias.
        maps[split]=np.full((7,19,19),np.nan)
        for a,b in np.ndindex(19,19):
            y=images[i,a,b]
            ok=np.isfinite(y)
            if ok.sum()>=.65*len(y) and np.linalg.matrix_rank(x[ok])==7:
                maps[split][:,a,b]=np.linalg.lstsq(x[ok],y[ok],rcond=None)[0]
        for j in (0,1):
            f=rates[i,j]
            beta=op@f
            jk=np.array([o@f[k] for k,o in zip(omit,leave)])
            ap=op@aper[i,j]
            for period,ix in [(4.2,slice(3,5)),(8.4,slice(1,3))]:
                amp=np.linalg.norm(beta[ix,0])
                scov=jack(jk[:,ix,0])
                noise=np.sqrt(np.linalg.eigvalsh(scov)[-1])
                snr=amp/noise
                target=np.linalg.norm(ap[ix])
                offset=location(beta,ix)
                cuts=np.array([location(b,ix) for b in jk])
                cov=jack(cuts)
                se=np.sqrt(np.diag(cov))
                p=np.exp(-.5*np.sum((offset/se)**2))
                # Inject a known centered modulation via the other PSF at each
                # native pointing. Use the measured static and harmonic terms.
                synthetic=np.zeros_like(f)
                synthetic[:,[0,5,6]]=inject[i,j]*(x@beta[:,0])[:,None]
                bias=location(op@synthetic,ix)
                directions=delta[1:]/np.linalg.norm(delta[1:],axis=1)[:,None]
                projections=directions@offset
                sigmas=np.sqrt(np.diag(directions@cov@directions.T))
                directed=(projections>.15)&(projections>2*sigmas)
                total=0.
                for k in range(1,len(ids)):
                    ul=envelope(beta[ix,k],jack(jk[:,ix,k]))
                    responses=tr[i,j,:,k]
                    # Transfer any phase through varying masks, including
                    # static offsets and leakage from the other harmonics.
                    bound=0.
                    terms=[]
                    for response in responses.T:
                        mix=op[ix]@(x*response[:,None])
                        coeff=max(np.linalg.norm(mix[:,ix],ord=2),np.max(abs(response)))
                        drift=np.linalg.norm(mix[:,0]*beta[0,k])
                        other=sum(np.linalg.norm(mix[:,s:s+2],ord=2)*
                            envelope(beta[s:s+2,k],jack(jk[:,s:s+2,k]))
                            for s in [1,3,5] if s!=ix.start)
                        bound=max(bound,ul*coeff+drift+other)
                        terms.append([coeff,drift,other])
                    total+=bound
                    leakage.append(dict(split=split,psf=j+1,period_h=period,neighbor=ids[k],
                        separation_px=np.linalg.norm(delta[k]),mean_rate=beta[0,k],amplitude=np.linalg.norm(beta[ix,k]),
                        upper95=ul,max_transfer=max(q[0] for q in terms),max_static=max(q[1] for q in terms),
                        max_cross=max(q[2] for q in terms),bound=bound,target_amp=target,fraction=bound/target,
                        projection_px=projections[k-1],projection_se=sigmas[k-1]))
                result=dict(split=split,n=int(i.sum()),psf=j+1,period_h=period,blocks=len(omit),snr=snr,
                    semiamplitude_pp=100*amp/beta[0,0],dx=offset[0],dy=offset[1],se_x=se[0],se_y=se[1],
                    cov_xy=cov[0,1],radius=np.linalg.norm(offset),p_2d=p,projected_flags=int(directed.sum()),
                    max_block_radius=np.linalg.norm(cuts,axis=1).max(),bias_px=np.linalg.norm(bias),
                    leakage_fraction=total/target,centroid_supported=bool(snr>=4))
                details.append(result)
                print(split,j+1,period,"snr,dx,dy,seX,seY,r,p,bias,leak%",*[round(float(v),4)
                    for v in [snr,*offset,*se,np.linalg.norm(offset),p,np.linalg.norm(bias),100*total/target]])
    table("localization.csv",details)
    table("leakage.csv",leakage)
    np.savez_compressed(OUT/"phased_images.npz",**maps)
    log("phased_dia","succeeded",batch=BATCH,tests=len(details),sha256=sha(OUT/"localization.csv"))
    log("leakage","succeeded",batch=BATCH,tests=len(leakage),sha256=sha(OUT/"leakage.csv"))


def surfaces(q,n):
    """First-contact equipotential. Unit separation and synchronous rotation."""
    from scipy.optimize import brentq
    cm=q/(1+q)
    saddle=brentq(lambda x:-1/x**2+q/(1-x)**2+(1+q)*(x-cm),.001,.999)
    level=1/saddle+q/(1-saddle)+(1+q)*(saddle-cm)**2/2
    u,weight=np.polynomial.legendre.leggauss(n)
    phi=np.arange(n*2)*np.pi/n
    a,b=np.meshgrid(u,phi,indexing="ij")
    s=np.sqrt(1-a*a)
    rays=np.column_stack([v.ravel() for v in (a,s*np.sin(b),s*np.cos(b))])
    solid=np.repeat(weight,n*2)*np.pi/n
    bodies=[]
    for star in (0,1):
        lo=np.zeros(len(rays))
        hi=lo+abs(saddle-star)
        def omega(r):
            x,y,z=(rays*r[:,None]).T
            x=x+star
            return 1/np.sqrt(x*x+y*y+z*z)+q/np.sqrt((x-1)**2+y*y+z*z)+(1+q)*((x-cm)**2+y*y)/2
        check(np.all(omega(hi)<=level),"unbounded equipotential")
        for _ in range(40):
            r=(lo+hi)/2
            inside=omega(r)>level
            lo=np.where(inside,r,lo)
            hi=np.where(inside,hi,r)
        pos=rays*r[:,None]+[star,0,0]
        x,y,z=pos.T
        grad=pos/np.linalg.norm(pos,axis=1)[:,None]**3
        d=pos-[1,0,0]
        grad+=q*d/np.linalg.norm(d,axis=1)[:,None]**3
        grad-=(1+q)*np.column_stack((x-cm,y,z*0))
        gravity=np.linalg.norm(grad,axis=1)
        normal=grad/gravity[:,None]
        area=solid*r*r/(normal*rays).sum(1)
        check(min(area)>0 and np.max(abs(omega(r)-level))<1e-7,"surface")
        bodies.append((pos,normal,area,gravity/np.median(gravity)))
    return bodies


def occulted(fore,back):
    from scipy.spatial import ConvexHull
    ring=fore[ConvexHull(fore).vertices]
    ring=np.roll(ring,-np.argmin(ring[:,0]),axis=0)
    ring=np.vstack([ring,ring[0]])
    k=np.argmax(ring[:,0])
    x,y=back.T
    lower=np.interp(x,*ring[:k+1].T)
    upper=np.interp(x,*ring[k:][::-1].T)
    return (x>=ring[0,0])&(x<=ring[k,0])&(lower<=y)&(y<=upper)


def contact_curve(bodies,inclination,nphase):
    """Projected flux for the two surfaces. Convex-hull silhouette approximation."""
    si,ci=np.sin(np.deg2rad(inclination)),np.cos(np.deg2rad(inclination))
    curve=[]
    for angle in np.linspace(0,np.pi,nphase+1):
        c,s=np.cos(angle),np.sin(angle)
        eye=np.array([si*c,si*s,ci])
        projection=np.array([[-s,c,0],[ci*c,ci*s,-si]]).T
        front=int(c>0)
        cover=occulted(bodies[front][0]@projection,bodies[1-front][0]@projection)
        obs=[]
        for j,(_,normal,area,g) in enumerate(bodies):
            mu=np.maximum(normal@eye,0)
            if j!=front:
                mu[cover]=0
            flux=area*mu*(.6+.4*mu)
            obs.append([flux.sum(),flux@g**.25])
        curve.append(obs)
    return np.array(curve+curve[-2:0:-1])


def grid(log):
    ratios=[.15,.25,.4,.6,.8,1.]
    inclinations=np.arange(42,91,4)
    library=[]
    for q in ratios:
        shapes=surfaces(q,32)
        curves=np.stack([contact_curve(shapes,i,80) for i in inclinations])
        check(np.allclose(curves[0,1],curves[0,-1]),"symmetry")
        if q==1:
            check(np.max(abs(curves[:,:,0]-np.roll(curves[:,:,1],80,axis=1)))<1e-4,"equal components")
        library.append(curves)
        print("contact templates",q,curves.shape,flush=True)
    np.savez_compressed(OUT/"contact.npz",curves=library,q=ratios,inc=inclinations)
    log("contact_grid","succeeded",batch=BATCH,sha256=sha(OUT/"contact.npz"))

def center(x):
    return x-x.mean(axis=0)


def predict_contact(t,curve,phase,ratio,dilution):
    y=curve[:,0]+ratio*curve[:,1]
    return (1-dilution)*(np.interp(t/8.4-phase,np.arange(len(y))/len(y),y,period=1)/y.mean()-1)


def contact_fit(t,y,variant='primary'):
    limits={'primary':(.65,1.35),'wide':(.45,1.8),'twins':(1.,1.)}[variant]
    from scipy.optimize import minimize
    yy=center(y)
    def refine(curve,start):
        def residual(theta):
            return center(predict_contact(t,curve,*theta))-yy
        def cost(theta):
            r=residual(theta)
            return r@r
        fit=minimize(cost,start,method="Powell",bounds=[(start[0]-.08,start[0]+.08),limits,(0,.2)],
            options={"xtol":1e-7,"ftol":1e-9})
        check(fit.success,"local optimizer")
        return fit.x,fit.fun
    with np.load(OUT/"contact.npz") as z:
        grid,qs,inc=z["curves"],z["q"],z["inc"]
    candidates=[]
    for iq,q in enumerate(qs):
        if variant=='twins' and q!=1:
            continue
        for ii,i in enumerate(inc):
            for ig in (0,1):
                curve=grid[iq,ii,:,:,ig]
                n=len(curve)
                for ratio in (np.linspace(*limits,10) if variant=='wide' else [1] if variant=='twins' else [.65,.82,1,1.18,1.35]):
                    ref=curve[:,0]+ratio*curve[:,1]
                    trials=np.interp(t[:,None]/8.4-np.arange(n)/n,np.arange(n)/n,ref,period=1)
                    a=center(trials)/ref.mean()
                    scale=np.clip(yy@a/(a*a).sum(axis=0),.8,1.)
                    loss=np.sum((a*scale-yy[:,None])**2,axis=0)
                    k=loss.argmin()
                    candidates.append((loss[k],float(q),float(i),ig,[k/n,ratio,1-scale[k]]))
    _,q,i,ig,start=min(candidates,key=lambda a:a[0])
    shapes=surfaces(q,48)
    local=[]
    for angle in np.arange(max(38,i-4),min(90,i+4)+.1,.5):
        curve=contact_curve(shapes,angle,120)[:,:,ig]
        theta,sse=refine(curve,start)
        local.append((sse,angle,curve,theta))
    _,angle,curve,theta=min(local,key=lambda a:a[0])
    fine=contact_curve(surfaces(q,72),angle,160)[:,:,ig]
    diff=predict_contact(t,curve,*theta)-predict_contact(t,fine,*theta)
    params=dict(q=q,inclination=angle,gravity_exponent=ig*.25,phase=theta[0],brightness_ratio=theta[1],
        dilution=theta[2],mesh_change_pp=100*np.std(diff))
    return lambda u:predict_contact(u,curve,*theta),params


def pulsation(t,y,n):
    def basis(u):
        a=2*np.pi*u/4.2
        return np.column_stack([f(k*a) for k in range(1,n+1) for f in (np.cos,np.sin)])
    c=np.linalg.lstsq(center(basis(t)),center(y),rcond=None)[0]
    return lambda u:basis(u)@c,dict(coefficients=c)


def compare(log):
    rs=rows(OUT/"visits.csv")
    data={}
    for arm in ("0","1"):
        sub=[r for r in rs if r["arm"]==arm]
        data["M"+arm]=hours(sub),np.array([float(r["flux"]) for r in sub])
    q=rows(S8/"photometry.csv")
    for band in sorted({r["band"] for r in q}):
        sub=[r for r in q if r["band"]==band and r["flux3_uJy"]]
        f=np.array([float(r["flux3_uJy"]) for r in sub])
        data[band]=hours(sub),f/np.median(f)
    t,y=data["M0"]
    contact,params=contact_fit(t,y)
    print("contact",params,flush=True)
    funcs={"constant":lambda u:np.zeros_like(u),"contact":contact}
    info={"contact":params}
    for k in (1,2,3):
        key="wave"+str(k)
        funcs[key],info[key]=pulsation(t,y,k)
    rng=np.random.default_rng(SEED)
    output=[]
    predicted=[]
    delta={}
    for name,(time,obs) in data.items():
        predictions={k:center(f(time)) for k,f in funcs.items()}
        for i in range(len(time)):
            predicted.append(dict(window=name,time_hr=time[i],flux=center(obs)[i],
                                  **{k:p[i] for k,p in predictions.items()}))
        item=dict(window=name,n=len(time))
        for key,p in predictions.items():
            item[key]=100*np.std(obs-p)
        output.append(item)
        if name=="M1":
            blocks=np.floor(2*(time-time.min())).astype(int)
            draw=rng.integers(len(np.unique(blocks)),size=(10000,len(np.unique(blocks))))
            for key in ("wave2","wave3"):
                errors=[]
                for k in (key,"contact"):
                    diff=center(obs)-predictions[k]
                    stats=np.array([[sum(blocks==b),sum(diff[blocks==b]),sum(diff[blocks==b]**2)]
                                    for b in np.unique(blocks)])
                    n,s,ss=stats[draw].sum(axis=1).T
                    errors.append(100*np.sqrt(np.maximum(0,ss/n-(s/n)**2)))
                delta[key]=np.percentile(errors[0]-errors[1],[2.5,50,97.5])
    extra=[r for r in output if r["window"].startswith("F") and r["window"]!="F146"]
    output.append(dict(window="Q_seven",n=sum(r["n"] for r in extra),
        **{k:np.sqrt(np.average([r[k]**2 for r in extra],weights=[r["n"] for r in extra])) for k in funcs}))
    for r in output:
        print(r["window"],*[round(float(x),4) for x in list(r.values())[1:]])
    print("30-minute bootstrap, waveform minus contact",delta)
    table("model_rms.csv",output)
    table("predictions.csv",predicted)
    save("parameters.json",dict(fit=info,paired_delta_pp=delta))
    log("models","succeeded",batch=BATCH,rows=len(predicted),sha256=sha(OUT/"model_rms.csv"))

def sensitivity(log):
    data=rows(OUT/"predictions.csv")
    def sample(key):
        r=[v for v in data if v["window"]==key]
        return np.array([float(a["time_hr"]) for a in r]),np.array([float(a["flux"]) for a in r])
    train,y=sample("M0")
    hold,z=sample("M1")
    report={}
    for variant in ("twins","wide"):
        fun,params=contact_fit(train,y,variant)
        report[variant]=dict(params=params)
        for window in ("M0","M1","F146"):
            t,obs=sample(window)
            report[variant][window]=100*np.std(obs-fun(t))
        print(variant,report[variant],flush=True)
    # A data-driven check for alternating minima in the full 8.4 h fold.
    # Find phase of minimum from discovery only. Contrast the holdout cycles
    # using the odd harmonics of a 6-harmonic expansion.
    template,_=pulsation(train,y,3)
    grid=np.arange(4096)*4.2/4096
    anchor=grid[np.argmin(template(grid))]
    def features(t):
        arg=2*np.pi*(t-anchor)/8.4
        return np.column_stack([np.ones(len(t))]+[f(k*arg) for k in range(1,7) for f in (np.cos,np.sin)])
    h=np.zeros(13)
    h[[1,5,9]]=2
    for label,tt,yy in (("train",train,y),("hold",hold,z)):
        x=features(tt)
        c=np.linalg.lstsq(x,yy,rcond=None)[0]
        odd=h@c
        support=[int((abs(((tt-anchor)/8.4-k+.5)%1-.5)<.06).sum()) for k in (0,.5)]
        info=dict(signed_pp=100*odd,support=support,condition=np.linalg.cond(x))
        for minutes in (30,60):
            labels=np.floor((tt-min(tt))*60/minutes)
            vec=(yy-x@c)*(x@np.linalg.solve(x.T@x,h))
            info["cluster_se_"+str(minutes)]=100*np.linalg.norm([sum(vec[labels==k]) for k in np.unique(labels)])
        report[label]=info
        print(label,info)
    save("sensitivity.json",report)
    log("sensitivity","succeeded",batch=BATCH,sha256=sha(OUT/"sensitivity.json"))

def summary(log):
    import xml.etree.ElementTree as ET
    diagnostics=rows(OUT/"localization.csv")
    strong=[r for r in diagnostics if float(r["period_h"])==4.2]
    check(len(strong)==6 and len(diagnostics)==12,"DIA completeness")
    leak=rows(OUT/"leakage.csv")
    check(len(leak)==48,"neighbor tests")
    print("max per neighbor",[(k,max(float(r["fraction"]) for r in leak
          if float(r["period_h"])==4.2 and r["neighbor"]==k)) for k in sorted(set(r["neighbor"] for r in leak))])
    print("4.2 h max omit-block radius and projections",max(float(r["max_block_radius"]) for r in strong),
          sum(int(r["projected_flags"]) for r in strong))
    with np.load(OUT/"phased_images.npz") as z:
        grid=z["combined"]
    prediction=rows(OUT/"predictions.csv")
    parts=['<svg xmlns="http://www.w3.org/2000/svg" width="1040" height="760" viewBox="0 0 1040 760">',
           '<rect width="1040" height="760" fill="#f6f8fa"/>',
           '<g font-family="sans-serif" fill="#162e41">']
    def label(x,y,txt,size=15,anchor="start",color="#162e41"):
        parts.append(f'<text x="{x}" y="{y}" text-anchor="{anchor}" font-size="{size}" fill="{color}">{txt}</text>')
    label(48,47,"WFI09-2986   /   Phased difference imaging",27)
    label(48,76,"402 F146 visits on November 29–30. Signed flux coefficients share one scale. Positive is orange, negative is blue.")
    scale=np.nanmax(abs(grid[1:5]))
    for col,k in enumerate([3,4,1,2]):
        start=48+col*241
        label(start,113,["4.2 h cosine","4.2 h sine","8.4 h cosine","8.4 h sine"][col],17)
        for (j,i),v in np.ndenumerate(grid[k]):
            if not np.isfinite(v):
                color="#959faa"
            else:
                end=np.array([251,162,57] if v>=0 else [81,187,249])
                dark=np.array([14,28,44])
                rgb=(dark+(end-dark)*np.sqrt(abs(v)/scale)).astype(int)
                color="#%02x%02x%02x"%tuple(rgb)
            parts.append(f'<rect x="{start+i*11}" y="{129+(18-j)*11}" width="11.1" height="11.1" fill="{color}"/>')
        parts.append(f'<circle cx="{start+104.5}" cy="233.5" r="26" fill="none" stroke="white" stroke-opacity=".65"/>')
    label(48,365,"Each panel spans 19 × 19 pixels. White circles mark the source. Gray pixels lack coverage. Square-root stretch.",14)
    label(48,418,"194 held-out visits folded at 8.4 hours",23)
    label(568,417,"4.2 h waveform",16,color="#087979")
    label(760,417,"8.4 h contact binary",16,color="#b65016")
    for y in (-30,-15,0,15,30):
        py=568-y*3.5
        label(68,py+5,str(y),13,"end")
        parts.append(f'<path d="M78 {py}H980" stroke="#c8d6e0"/>')
    data=[r for r in prediction if r["window"]=="M1"]
    phase=lambda r:(float(r["time_hr"])/8.4)%1
    for r in data:
        parts.append(f'<circle cx="{78+902*phase(r):.2f}" cy="{568-350*float(r["flux"]):.2f}" r="2.7" fill="#31465d" opacity=".55"/>')
    # Draw the two frozen model curves over all phases, including the observation gap.
    params=read(OUT/"parameters.json")["fit"]
    c=params["contact"]
    curve=contact_curve(surfaces(c["q"],48),c["inclination"],120)[:,:,int(c["gravity_exponent"]>0)]
    tt=np.arange(401)*8.4/400
    sample=np.array([float(r["time_hr"]) for r in data])
    def wave(t):
        return design(t)[:,3:]@np.array(params["wave2"]["coefficients"])
    def binary(t):
        return predict_contact(t,curve,c["phase"],c["brightness_ratio"],c["dilution"])
    for fn,color,key in [(wave,"#087979","wave2"),(binary,"#b65016","contact")]:
        mean=fn(sample).mean()
        np.testing.assert_allclose(fn(sample)-mean,[float(r[key]) for r in data],atol=1e-8)
        xy=" ".join(f"{78+902*t/8.4:.2f},{568-350*v:.2f}" for t,v in zip(tt,fn(tt)-mean))
        parts.append(f'<polyline points="{xy}" stroke="{color}" stroke-width="2.4" fill="none"/>')
    for x in (0,.25,.5,.75,1):
        label(78+902*x,701,str(x),14,"middle")
    label(48,738,"Vertical axis shows flux relative to the holdout mean in percentage points. Horizontal axis shows orbital phase.",14)
    svg="".join(parts+["</g></svg>"])
    ET.fromstring(svg)
    (OUT/"diagnostics.svg").write_text(svg)
    log("figure","succeeded",batch=BATCH,sha256=sha(OUT/"diagnostics.svg"))


if __name__=="__main__":
    check(network_disabled() and sha(S8/"SHA256SUMS")==LOCK,"environment or prior")
    check(sha(S7/"SHA256SUMS")==read(S8/"plan.json")["prior"],"Q digest")
    OUT.mkdir(exist_ok=True)
    job=sys.argv[1]
    with progress_run(DB,"sprint9-"+job) as log:
        log("begin","succeeded",batch=BATCH,code=sha(Path(__file__)),seed=SEED)
        globals()[job](log)
    with closing(sqlite3.connect(DB)) as db:
        check(db.execute("pragma integrity_check").fetchall()==[("ok",)] and
              not db.execute("pragma foreign_key_check").fetchall(),"ledger")
    sums=OUT/"SHA256SUMS"
    sums.write_text("".join(f"{sha(p)}  {p.name}\n" for p in sorted(OUT.iterdir()) if p!=sums))

