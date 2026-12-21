"""WFI09-2986 classification follow-up, Sprint 17."""
from contextlib import closing
from collections import Counter
from datetime import datetime
from pathlib import Path
import json, os, sqlite3, sys, shutil
import numpy as np
from progress import progress_run, file_sha256 as sha, network_disabled
from roman_lmc_sprint7 import rows, read, check, SEED, BATCH
import roman_lmc_sprint10 as s
import roman_lmc_sprint15 as prior
from roman_lmc_sprint10 import fit, save, ledger, seal
import roman_verification as v

O=Path("sprint17")
S=Path("sprint16")
L=Path("sprint15")
P=Path("sprint14")
plan=read(S/"input/run.json")

def coverage(log):
    prior.O=O
    prior.coverage(log)


    import csv, requests
    from concurrent.futures import ThreadPoolExecutor
    c=plan["icrs_coords"]
    def search(key):
        host={"HST":"hst.esac.esa.int/tap-server/tap","JWST":"jwst.esac.esa.int/server/tap",
              "ESO":"archive.eso.org/tap_obs"}[key]
        query=("SELECT TOP 1000 obs_collection,obs_id,instrument_name,dataproduct_type,t_min,t_max FROM ivoa.obscore WHERE "
             f"INTERSECTS(s_region,CIRCLE('ICRS',{c['ra_deg']},{c['dec_deg']},{.2/3600}))=1")
        path=O/(key+".csv")
        try:
            r=requests.get("https://"+host+"/sync",params=dict(REQUEST="doQuery",LANG="ADQL",FORMAT="csv",QUERY=query),timeout=(9,50))
            r.raise_for_status()
            header,*rec=csv.reader(r.content.decode("utf-8-sig").splitlines())
            check([j.lower() for j in header]==["obs_collection","obs_id","instrument_name","dataproduct_type","t_min","t_max"],"columns")
            path.write_bytes(r.content)
            return key,dict(count=len(rec),kinds=Counter(a[3] for a in rec),sha256=sha(path),url=r.url,truncated=len(rec)==1000)
        except Exception as exc:
            return key,dict(error=str(exc)[:280],sql=query)
    with ThreadPoolExecutor(3) as executor:
        d=dict(executor.map(search,["HST","JWST","ESO"]))
    save(O/"external.json",d)
    print(d)
    log("footprints","succeeded",batch=BATCH,sha256=sha(O/"external.json"))

def screen(log):
    import contextlib, io
    prior.last.O=O
    with contextlib.redirect_stdout(io.StringIO()):
        prior.last.sky(log)
    past=read(S/"products.json")
    allrows=read(O/"products.json")
    used=set(plan["followup14"]["holdout"])
    used.update(r["visit"] for r in past if r["seen"])
    taken=set(plan["followup15"]["products"])
    fresh=[r for r in allrows if r["margin"]>0 and r["kind"]=="WFI_IMAGE"
           and r["visit"] not in used and r["product"] not in taken]
    def independent(r):
        day=r["mid"][:10]
        return not ("2026-11-08"<=day<="2026-11-11" or "2026-11-28"<=day<="2026-12-01")
    free=[r for r in fresh if independent(r)]
    def describe(g):
        t=sorted(datetime.fromisoformat(r["mid"]).timestamp() for r in g)
        return dict(n=len(t),span_minutes=(max(t)-min(t))/60,blocks=len(set(int((i-min(t))//1800) for i in t)))
    def group(key):
        return {k:describe([r for r in free if key(r)==k]) for k in sorted(set(map(key,free)))}
    d=dict(total=len(allrows),new=sorted({r["product"] for r in allrows}-{r["product"] for r in past}),
           unused=len(fresh),off_epoch=len(free),by_band=group(lambda r:r["band"]),
           by_day=group(lambda r:r["mid"][:10]),by_day_band=group(lambda r:r["mid"][:10]+"_"+r["band"]),
           eligible=[r["product"] for r in free],pixel_bytes=0)
    save(O/"screen.json",d)
    print("coverage counts",d["total"],d["new"][:3],d["by_band"],d["by_day"])
    log("screen","succeeded",sha256=sha(O/"screen.json"),new=len(d["new"]),off_epoch=len(free))

def analysis(log):
    check(sha(P/"SHA256SUMS")==read(L/"plan.json")["previous_seal"],"Sprint14")
    for root in (S,S/"input",S/"verified",L,L/"input",L/"verified",P):
        ledger(root/"progress.sqlite3")
    a=read(L/"input/stage_0_provenance.json")
    ids=a["discovery_visit_ids"]+a["holdout_visit_ids"]
    check(len(set(ids))==len(ids)==402,"split")
    check(not any(read(L/"verified/gate_receipt.json")[k]["status"]=="FAIL" for k in v.STAGES),"hard veto")
    screen(log)
    measure(log)

def fourier(phase,k):
    return np.column_stack([fn(2*np.pi*j*phase) for j in range(1,k+1) for fn in (np.cos,np.sin)])

def mirror(t,y,Z,p,k,hyp):
    # Test a common axis of reflection. All cosine amplitudes and the axis are free.
    from scipy.linalg import cholesky,solve_triangular
    from scipy.optimize import minimize_scalar
    from scipy.stats import chi2
    amp,rho,white=hyp
    d=np.sqrt(3)*abs(t[:,None]-t)/rho
    C=amp**2*(1+d)*np.exp(-d)+white**2*np.eye(len(t))
    Lc=cholesky(C,lower=True)
    X=fourier(t/p,k)
    whiten=lambda x:solve_triangular(Lc,x,lower=True)
    B=whiten(Z)
    def project(x):
        u=whiten(x)
        return u-B@fit(B,u)
    A=project(X)
    b=project(y)
    q,r=np.linalg.qr(A,mode="reduced")
    score=q.T@b
    c=np.linalg.solve(r,score)
    def restricted(a):
        h=2*np.pi*np.arange(1,k+1)*a
        m=np.zeros((2*k,k))
        m[::2]=np.diag(np.cos(h))
        m[1::2]=np.diag(np.sin(h))
        return m@fit(r@m,score)
    def cost(a):
        return np.sum((r@restricted(a)-score)**2)
    grid=np.arange(512)/1024
    guess=grid[np.argmin(list(map(cost,grid)))]
    optimum=minimize_scalar(cost,bounds=(guess-.001,guess+.001),method="bounded",options={"xatol":1e-12})
    a=optimum.x
    sym=restricted(a)
    ref=np.arange(4096)/4096
    z=fourier(ref,k)@c
    zrev=fourier(2*a-ref,k)@c
    rss=np.sum((A@c-b)**2)
    return dict(axis_cycles=a,free_coef=c,mirror_coef=sym,delta_chi2=optimum.fun,
        delta_bic=optimum.fun-(k-1)*np.log(len(t)),p_asymptotic=chi2.sf(optimum.fun,k-1),
        mirror_rms_pp=np.sqrt(np.mean((z-zrev)**2)),max_asymmetry_pp=max(abs(z-zrev)),
        rise_fraction=(np.argmax(z)-np.argmin(z))%len(z)/len(z),trough=ref[np.argmin(z)],
        residual_chi2_dof=rss/(len(y)-2*k-Z.shape[1]),noise=hyp)

def parity(t,y,Z,p,phase,hyp):
    from scipy.stats import chi2,ncx2
    from scipy.optimize import brentq
    from scipy.linalg import cholesky,solve_triangular
    amp,rho,white=hyp
    d=np.sqrt(3)*abs(t[:,None]-t)/rho
    Lc=cholesky(amp**2*(1+d)*np.exp(-d)+white**2*np.eye(len(t)),lower=True)
    X=np.column_stack([Z,fourier(t/p,3),fourier(t/(2*p),6)[:,[0,1,4,5,8,9]]])
    whiten=lambda x:solve_triangular(Lc,x,lower=True)
    A,b=whiten(X),whiten(y)
    c=fit(A,b)
    v=np.linalg.inv(A.T@A)
    reduced=A[:,:-6]
    delta=np.sum((b-reduced@fit(reduced,b))**2)-np.sum((b-A@c)**2)
    h=np.zeros(len(c))
    h[-6:]=2*fourier(np.array([phase/2]),6)[0,[0,1,4,5,8,9]]
    # Unit primary-secondary difference for a cosine at the orbital frequency.
    orbit=.5*np.cos(np.pi*(t/p-phase))
    u=whiten(orbit)
    ncp=np.sum((u-reduced@fit(reduced,u))**2)
    q=chi2.isf(.01,6)
    power=lambda diff:ncx2.sf(q,6,ncp*diff**2)
    return dict(alternation_pp=h@c,se_pp=np.sqrt(h@v@h),delta_chi2=delta,
       delta_bic=6*np.log(len(t))-delta,p=chi2.sf(delta,6),power_1pp=power(1.),
       diff80_pp=brentq(lambda x:power(x)-.80,.0001,50.))

def measure(log):
    merged=rows(Path("sprint12/combined.csv"))
    extra=[dict(r,cohort="S14") for r in rows(P/"followup.csv") if r["valid"]=="True"]
    records=sorted(merged+extra,key=lambda r:r["bjd_tdb"])
    check(len(records)==len(set(j["visit"] for j in records))==587,"unique exposures")
    root=read(L/"plan.json")
    t=(np.array([float(x["bjd_tdb"]) for x in records])-root["bjd_zero"])*24
    groups=np.array([x["cohort"] for x in records])
    Z=np.stack([groups!="S14",groups=="S14"],axis=1).astype(float)
    p=root["period_hr"]
    primary=[1.,.5,2.5]
    out={}
    for col in ["raw_pp","gain_pp"]:
        y=np.array([float(x[col]) for x in records])
        check(np.isfinite(y).all(),"flux")
        full=mirror(t,y,Z,p,3,primary)
        phase=full["trough"]
        par=parity(t,y,Z,p,phase,primary)
        checks={}
        for name,select,k,noise in [
              ("no_extra",groups!="S14",3,primary),("short",t==t,3,[1.,.15,2.]),
              ("red",t==t,3,[2.,.5,2.5]),("five",t==t,5,primary),
              ("orbit",t==t,6,primary)]:
            X=Z[select]
            X=X[:,X.sum(axis=0)>0]
            checks[name]=mirror(t[select],y[select],X,p*(2 if name=="orbit" else 1),k,noise)
        # Fit M0 alone. Use only the selected common period from the joint archive.
        train=groups=="M0"
        m=mirror(t[train],y[train],Z[train,:1],p,3,primary)
        def predict(a):
            X=fourier(t/p,3)
            model=X@m[a+"_coef"]
            return model+np.mean(y[train]-model[train])
        rms=lambda x:np.mean(x*x)**.5
        pred={tag:{name:rms((y-predict(name))[groups==tag]) for name in ("free","mirror")}
              for tag in ["M1","new","S14"]}
        out[col]=dict(mirror=full,parity=par,sensitivity=checks,retrospective=pred)
        print(col,"asym",full["delta_chi2"],full["p_asymptotic"],full["rise_fraction"],"parity",par,
              "stress",[(name,round(c["delta_chi2"],3)) for name,c in checks.items()],"rms",pred)
    vmc=[r for r in rows(O/"ESO.csv") if r["obs_collection"]=="VMC" and r["dataproduct_type"]=="measurements"]
    cat=next(r for r in rows(s.S7/"catalogs.csv") if r["catalog"]=="vista_vmc")
    save(O/"shape.json",dict(period_hr=p,counts=Counter(groups.tolist()),n=len(t),results=out,
       vmc_dates=len({int(float(r["t_min"])) for r in vmc}),vmc_sep=float(cat["nearest_arcsec"])))
    log("symmetry","succeeded",sha256=sha(O/"shape.json"))
    colors(log)

def colors(log):
    import io, tarfile
    from astropy.coordinates import SkyCoord
    c=plan["icrs_coords"]
    los=SkyCoord(c["ra_deg"],c["dec_deg"],unit="deg").cartesian.xyz.value
    reg=read(L/"plan.json")
    table=[r for r in rows(s.S8/"photometry.csv") if r["flux3_uJy"] and r["error3_uJy"]]
    check(len(set(r["visit"] for r in table))==len(table),"Q duplicates")
    with tarfile.open(s.S8/"native_Q.tar") as arch:
        def stream(r):
            fn="headers/"+r["visit"]+".asdf"
            return s.S7/fn if r["band"]=="F146" else io.BytesIO(arch.extractfile(fn).read())
        class Header:
            def __init__(self,r):
                self.r=r
            def read_bytes(self):
                f=stream(self.r)
                return f.read_bytes() if isinstance(f,Path) else f.read()
        bj,states=s.bjd([Header(r) for r in table],los)
    t=24*(bj-reg["bjd_zero"])
    band=np.array([r["band"] for r in table])
    bands=sorted(set(band))
    def scale(key,dt=0.,detectors=True):
        trial=prior.design(t+dt,reg["period_hr"])@reg["coef"]*.01
        estimates={}
        for b in bands:
            ids=np.array([i for i,r in enumerate(table) if r["band"]==b and r[key]])
            f=np.array([float(table[j][key]) for j in ids])
            error="error4_uJy" if key=="flux4_uJy" else "error3_uJy"
            se=np.array([float(table[j][error]) for j in ids])
            seq=[table[j]["sequence"]+(table[j]["detector"] if detectors else "") for j in ids]
            g=np.array(seq)
            design=np.column_stack([g==s0 for s0 in sorted(set(seq))]).astype(float)
            # Estimate the mean scale using the archived waveform, then fit within groups only.
            level=np.median(f/(1+trial[ids]))
            X=np.column_stack([design,trial[ids]])/se[:,None]
            y=f/level/se
            beta=fit(X,y)
            resid=y-X@beta
            cov=np.linalg.inv(X.T@X)
            # Intercepts per sequence/detector plus a 30-minute cluster sandwich.
            influence=X@cov[:,-1]*resid
            bins=np.floor(2*(t[ids]-t[ids].min()))
            clusters=np.unique(bins)
            cluster_se=np.sqrt(len(clusters)/(len(clusters)-1)*sum(influence[bins==i].sum()**2 for i in clusters))
            model_se=np.sqrt(cov[-1,-1]*max(1.,np.sum(resid**2)/(len(ids)-X.shape[1])))
            estimates[b]=dict(scale=beta[-1],se=max(model_se,cluster_se),n=len(ids),blocks=len(clusters),
                               sequence_count=design.shape[1],normalization_uJy=level)
        def mean(sub):
            w=np.array([1/estimates[k]["se"]**2 for k in sub])
            return np.average([estimates[k]["scale"] for k in sub],weights=w),1/np.sqrt(sum(w))
        blue,be=mean(["F062","F087","F106"])
        red,re=mean(["F158","F184"])
        return dict(bands=estimates,blue=blue,red=red,difference=blue-red,se=np.hypot(be,re))
    results={k:scale(k) for k in ("flux3_uJy","flux3_native_uJy","flux4_uJy")}
    results["sequence_only"]=scale("flux3_uJy",detectors=False)
    for sign in [-1,1]:
        results["shift"+str(sign)]=scale("flux3_uJy",sign*.0128*reg["period_hr"])
    for k,vv in results.items():
        print(k, vv["difference"],vv["se"],[(b,round(w["scale"],2),round(w["se"],2)) for b,w in vv["bands"].items()])
    save(O/"colors.json",dict(n=len(table),results=results,states=Counter(states)))
    log("color_modulation","succeeded",sha256=sha(O/"colors.json"))

def physical(log, sensitivity=False, expanded=False):
    # Conditional model comparison. Shapes use the archived M0 training visits only.
    import roman_lmc_source_820_pl_science as pl
    from roman_lmc_sprint9 import surfaces, contact_curve
    from scipy.optimize import least_squares
    from scipy.linalg import cholesky,solve_triangular
    pl.CALIBRATION=Path("sprint13/calibration")
    assets={**read(s.OUT/"assets.json"),**read(Path("sprint13/assets.json"))}
    bands=sorted(read(s.OUT/"pl.json")["filters"])
    weights=np.array([pl.passband(k,assets[k])[0] for k in bands])
    wave=pl.WAVELENGTH/1e4
    temperatures=np.arange(3000.,16001.,10.)
    lookup=(wave**-3/np.expm1(14387.76877/(temperatures[:,None]*wave)))@weights.T
    ep=read(L/"plan.json")
    p=ep["period_hr"]
    records=rows(Path("sprint12/combined.csv"))+[dict(r,cohort="S14") for r in rows(P/"followup.csv") if r["valid"]=="True"]
    a=np.array([float(r["bjd_tdb"]) for r in records])
    phase=24*(a-ep["bjd_zero"])/p
    cohort=np.array([r["cohort"] for r in records])
    train=cohort=="M0"
    check(train.sum()==208 and (cohort=="M1").sum()==194,"split")
    std=np.arange(1024)/1024
    def disk(x,pars):
        # Projected overlap of identical uniform disks plus an even tidal modulation.
        zero,radius,cos_i,ell,third=pars
        angle=np.pi*(x-zero)
        d=np.clip(np.hypot(np.sin(angle),cos_i*np.cos(angle))/(2*radius),0,1)
        eclipse=(np.arccos(d)-d*np.sqrt(1-d*d))/np.pi
        return (1-ell*np.cos(2*angle))*(1-eclipse)+third
    def radial(x,pars,band,T):
        rc,rs,tc,ts,hc,hs=pars
        X=fourier(x,2)
        radius=1+X[:,:2]@np.array([rc,rs])
        temp=T*(1+X@np.array([tc,ts,hc,hs]))
        return radius**2*np.interp(temp,temperatures,lookup[:,bands.index(band)])
    def flexible(x,b,band):
        # Sensitivity only. Move the second harmonic from temperature to radius.
        X=fourier(x,2)
        return (1+X@b[:4])**2*np.interp(8000*(1+X[:,:2]@b[4:]),temperatures,lookup[:,bands.index(band)])
    def roche(x,curve,pars):
        shift,ratio,blend=pars
        f=curve[:,0]+ratio*curve[:,1]
        return np.interp(x/2-shift,np.arange(len(f))/len(f),f,period=1)/f.mean()+blend
    old=read(s.S9/"parameters.json")["fit"]["contact"]
    curve=contact_curve(surfaces(old["q"],72),old["inclination"],160)[:,:,int(old["gravity_exponent"]>0)]
    def pred(fun,theta,x):
        return 100*(fun(x,theta)/np.mean(fun(std*2,theta))-1)
    time=phase[train]*p
    separation=np.sqrt(3)*np.abs(time[:,None]-time)/.5
    chol=cholesky((1+separation)*np.exp(-separation)+2.5**2*np.eye(len(time)),lower=True)
    white=lambda y:solve_triangular(chol,y,lower=True)
    ones=white(np.ones(len(time)))
    def remove(z):
        return z-ones*(ones@z)/(ones@ones)
    if sensitivity:
        tq,observed=qdata()
    rng=np.random.default_rng(SEED)
    results={}
    for col in ["raw_pp","gain_pp"]:
        y=np.array([float(r[col]) for r in records])
        def model(fun,starts,bounds):
            def resid(theta):
                return remove(white(y[train]-pred(fun,theta,phase[train])))
            trials=[least_squares(resid,start,bounds=bounds,max_nfev=500) for start in starts]
            opt=min(trials,key=lambda r:r.cost)
            check(opt.success,"optimizer")
            return opt.x,pred(fun,opt.x,phase)
        fits={}
        fits["equal_eclipse"]=model(disk,[[.235,r,z,.10,.1] for r,z in [(.28,.25),(.38,.1),(.35,.43)]],
           ([.18,.08,0,0,0],[.29,.49,.75,.25,.43]))
        fits["contact"]=model(lambda x,b:roche(x,curve,b),[[old["phase"],old["brightness_ratio"],.01]],
           ([.55,.45,0],[.68,1.8,.25]))
        for temp in [6500,8000,9500]:
            fits["radial"+str(temp)]=model(lambda x,b:radial(x,b,"F146",temp),
                 [[0,r,0,-.1,.02,0] for r in [-.10,0,.08]],
                 ([-.14,-.14,-.16,-.16,-.06,-.06],[.14,.14,.16,.16,.06,.06]))
        if sensitivity:
            if expanded: fits["flexible_radius"]=model(lambda x,b:flexible(x,b,"F146"),
                [[0,r,.02,0,0,-.03] for r in [-.10,0,.08]],
                ([-.16,-.16,-.06,-.06,-.12,-.12],[.16,.16,.06,.06,.12,.12]))
            fits["constant_T"]=model(lambda x,b:(1+fourier(x,2)@b)**2,[[0,-.1,.02,0]],(-.2,.2))
            fits["low_T_change"]=model(lambda x,b:radial(x,b,"F146",8000),
                [[0,r,0,0,.01,0] for r in [-.10,.0,.08]],
                ([-.14,-.14,-.03,-.03,-.03,-.03],[.14,.14,.03,.03,.03,.03]))
        
        mirrored=mirror(time,y[train],np.ones((len(time),1)),p,3,[1,.5,2.5])["mirror_coef"]
        fits["symmetric_fourier"]=mirrored,fourier(phase,3)@mirrored
        comparisons={}
        for name,(theta,yp) in fits.items():
            # Each cohort gets one constant for a common normalization comparison.
            err=y-yp
            rms={}
            for tag in ["M0","M1","new","S14","S11","legacy"]:
                rms[tag]=np.std(err[cohort==tag])
            options={}
            if name.startswith("radial"):
                T=int(name[6:])
                def response(b):
                    return pred(lambda x,a:radial(x,a,b,T),theta,std)
                ref=response("F146")
                options["scales"]={b:ref@response(b)/(ref@ref) for b in bands}
                options["r_semirange"]=np.linalg.norm(theta[:2])
                options["t_semirange"]=np.ptp(fourier(std,2)@theta[2:])/2
            if sensitivity:
                def evaluate(x,b):
                    if name=="symmetric_fourier":
                        return fourier(x,3)@theta
                    if name=="equal_eclipse": fun=disk
                    elif name=="flexible_radius": fun=lambda x,a:flexible(x,a,b)
                    elif name=="constant_T": fun=lambda x,a:(1+fourier(x,2)@a)**2
                    elif name=="contact": fun=lambda x,a:roche(x,curve,a)
                    else: fun=lambda x,a:radial(x,a,b,8000 if name=="low_T_change" else int(name[6:]))
                    return pred(fun,theta,x)
                options["sampled_prediction_pp"]=yp
                options["q_compare"]=qcompare(tq,observed,ep,evaluate)
            comparisons[name]=dict(parameters=theta,rms=rms,**options)
        idx=cohort=="M1"
        bins=np.floor(2*p*(phase[idx]-min(phase[idx])))
        u=np.unique(bins)
        selected=rng.integers(0,len(u),size=(10000,len(u)))
        def bootstrap(name):
            err=y[idx]-fits[name][1][idx]
            def pooled(z):
                return np.array([z[bins==k].sum() for k in u])[selected].sum(1)
            den=pooled(np.ones(len(bins)))
            return np.sqrt(np.maximum(0.,pooled(err**2)/den-(pooled(err)/den)**2))
        ref=bootstrap("radial8000")
        for key in comparisons:
            comparisons[key]["vs_radial8000"]=np.quantile(bootstrap(key)-ref,[.025,.5,.975])
        print(col,[(k,round(v["rms"]["M1"],3),v["vs_radial8000"].round(3)) for k,v in comparisons.items()])
        print("disk",comparisons["equal_eclipse"]["parameters"],"radial",comparisons["radial8000"]["parameters"])
        results[col]=comparisons
    dest=O/("expanded.json" if expanded else "tested.json" if sensitivity else "physical.json")
    save(dest,dict(fits=results,orbit_hr=2*p,training=208,comparison=int(idx.sum()),blocks=len(u),
        fixed_contact=old,filter_weights=sha(Path("sprint13/assets.json"))))
    log("models","succeeded",sha256=sha(dest))

def qdata():
    import io, tarfile
    from astropy.coordinates import SkyCoord
    c=plan["icrs_coords"]
    los=SkyCoord(c["ra_deg"],c["dec_deg"],unit="deg").cartesian.xyz.value
    reg=read(L/"plan.json")
    table=[r for r in rows(s.S8/"photometry.csv") if r["flux3_uJy"] and r["error3_uJy"]]
    check(len(set(r["visit"] for r in table))==len(table),"Q duplicates")
    with tarfile.open(s.S8/"native_Q.tar") as arch:
        def stream(r):
            fn="headers/"+r["visit"]+".asdf"
            return s.S7/fn if r["band"]=="F146" else io.BytesIO(arch.extractfile(fn).read())
        class Header:
            def __init__(self,r):
                self.r=r
            def read_bytes(self):
                f=stream(self.r)
                return f.read_bytes() if isinstance(f,Path) else f.read()
        bj,states=s.bjd([Header(r) for r in table],los)
    t=24*(bj-reg["bjd_zero"])
    return t,table

def qcompare(t,table,reg,model):
    p=reg["period_hr"]
    outcomes={}
    for variant in ("primary","early","late","seq","ap4","native"):
        offset={"early":-.0128,"late":.0128}.get(variant,0)
        k={"native":"flux3_native_uJy","ap4":"flux4_uJy"}.get(variant,"flux3_uJy")
        out={}
        for b in sorted({r["band"] for r in table}):
            ids=np.array([i for i,r in enumerate(table) if r["band"]==b and r[k]])
            flux=np.array([float(table[i][k]) for i in ids])
            ph=t[ids]/p+offset
            m=model(ph,b)
            ref=prior.design(t[ids],p)@reg["coef"]
            base=np.median(flux/(1+ref*.01))
            y=100*(flux/base-1)
            groups=np.array([table[i]["sequence"]+("" if variant=="seq" else table[i]["detector"]) for i in ids])
            def within(a):
                v=a.copy()
                for g in np.unique(groups):
                    v[groups==g]-=np.mean(a[groups==g])
                return v
            w=within(ref)
            out[b]=dict(n=len(ids),rms_pp=np.mean(within(y-m)**2)**.5,
                        matched_model=w@within(m)/(w@w),matched_data=w@within(y)/(w@w))
        outcomes[variant]=out
    return outcomes

def robustness(log):
    physical(log,True)
    a=read(O/"tested.json")["fits"]["raw_pp"]
    for k,m in a.items():
        print(k,round(m["rms"]["M1"],3),"F062",[(v,round(i["F062"]["rms_pp"],2),round(i["F062"]["matched_model"],2),round(i["F062"]["matched_data"],2)) for v,i in m["q_compare"].items()])

def flexible(log):
    physical(log,True,True)
    a=read(O/"expanded.json")["fits"]["raw_pp"]["flexible_radius"]
    print("flexible radius",a["parameters"],a["q_compare"]["primary"]["F062"])

def grade(log):
    roots=[s.S7,s.S8,s.S9,s.OUT,Path("sprint11"),Path("sprint12"),Path("sprint13"),P,L,S]
    files=sum(len((r/"SHA256SUMS").read_text().splitlines()) for r in roots+[O])
    log("seals","succeeded",batch=BATCH,files=files,manifests={str(r):sha(r/"SHA256SUMS") for r in roots})
    with closing(sqlite3.connect(O/"progress.sqlite3")) as db:
        peak=max(json.loads(r[0])["peak_mib"] for r in db.execute("select details from events where stage='end'"))
    for path in ["src/roman_verification.py","src/progress.py","src/roman_bjd_tdb.py","src/roman_lmc_sprint15.py",
                 "docs/protocols/gate_schema.json","scripts/run_roman_lmc_sprint17.sh"]:
        shutil.copy(path,O/Path(path).name)
    s.OUT=O
    s.INP=O/"input"
    s.INP.mkdir()
    evidence=["shape","colors","physical","tested","expanded","screen","external"]
    provenance=dict(prior=sha(S/"verified/gate_receipt.json"),source=plan["run_id"],
        checks={k:sha(O/(k+".json")) for k in evidence})
    save(s.INP/"run.json",dict(plan,run_id=BATCH,followup17=provenance))
    stages=[read(S/"input"/(k+".json")) for k in v.STAGES]
    for fields in stages:
        fields.pop("sqlite_run_id")
    info=read(O/"screen.json")
    ext=read(O/"external.json")
    fitdata=read(O/"expanded.json")
    shape=read(O/"shape.json")
    series=shape["results"]["raw_pp"]
    test=series["parity"]
    mod=fitdata["fits"]["raw_pp"]
    color=read(O/"colors.json")
    blue=color["results"]["flux3_uJy"]
    def residual(name):
        return mod[name]["q_compare"]["primary"]["F062"]["rms_pp"]
    diff=mod["equal_eclipse"]["vs_radial8000"]
    states={k:ext[k].get("count","unavailable") for k in ext}
    stages[0].update(archived_files_verified=files,peak_memory_mib=max(peak,s.peak()),
        reason=f"Retrospective shape comparison on the prior disjoint split. MAST returned {info['total']} records, {len(info['new'])} new IDs. Remaining off-epoch F146 coverage spans {info['by_band']['F146']['span_minutes']:.2f} min. HST and JWST overlap counts {states['HST']} and {states['JWST']}. ESO returned {states['ESO']} products including VMC measurements on {shape['vmc_dates']} MJD dates. Nearest VMC entry {shape['vmc_sep']:.3f} arcsec away. No new science downloads.")
    stages[4]["reason"]+=(
        f" Sprint 17 descriptive extension to {shape['n']} unique F146 visits at fixed period. "
        f"Alternating trough difference {test['alternation_pp']:+.3f} ± {test['se_pp']:.3f} pp. Odd harmonics p={test['p']:.4f}, ΔBIC(2P minus P) {test['delta_bic']:+.2f}. "
        f"Power for 1 pp sinusoidal orbital contrast {100*test['power_1pp']:.1f}% at 1% size, 80% at {test['diff80_pp']:.2f} pp. "
        f"Rise {100*series['mirror']['rise_fraction']:.2f}% of cycle, departure from mirror symmetry p={series['mirror']['p_asymptotic']:.3f}.")
    stages[5]["reason"]+=(
        f" Shape training {fitdata['training']} visits, comparison {fitdata['comparison']} visits. Equal eclipses versus 8000 K radial proxy RMS {mod['equal_eclipse']['rms']['M1']:.3f} versus {mod['radial8000']['rms']['M1']:.3f} pp. "
        f"Paired 95% interval for eclipse minus radial RMS [{diff[0]:+.3f}, {diff[2]:+.3f}] pp. "
        f"Dataset Q {color['n']} visits, short minus long wavelength amplitude scale {blue['difference']:+.3f} ± {blue['se']:.3f}. "
        f"F062 RMS {residual('equal_eclipse'):.2f} versus {residual('radial8000'):.2f} pp. Constant-temperature area model {residual('constant_T'):.2f} pp. Equal-depth eclipses remain plausible. Physical origin unresolved.")
    for i,fields in enumerate(stages):
        if not s.stage(i,fields,log):
            break
    seal(s.INP)
    data=v.verify(s.INP,O/"verified")
    check(data["run_id"]==BATCH and data["policy_revision"]=="2026.4","receipt")
    log("validated","succeeded",sha256=sha(O/"verified/gate_receipt.json"),batch=BATCH)
    lines=["# Sprint 17 · WFI09-2986","",BATCH+" · v"+data["policy_revision"],"",
        "## Can the light curve distinguish eclipses from pulsation?","",
        data["stage_7_decision"]["tier"]+" · "+data["stage_7_decision"]["classification_status"],"",
        "An equal-depth eclipse model reproduces the symmetric waveform and its blue-band variation. The timing comparison cannot separate it from pulsation. The large temperature swings in the tested blackbody fits would produce too much variation in F062. Allowing mostly area changes gives a much closer blue-band prediction. No unique orbital signature was found.","",
        data[v.STAGES[4]]["reason"].split("Sprint 17 descriptive")[-1].replace(" extension","Descriptive extension",1),"",
        data[v.STAGES[5]]["reason"].split("Shape training")[0],"",
        "Shape training"+data[v.STAGES[5]]["reason"].split("Shape training")[1],"",
        "## Prediction errors","",
        "RMS in percentage points. Each model uses the same archived period. Only its shape is trained on M0. Each M comparison removes one mean. The two Q columns remove offsets for each detector and observing sequence. Smaller is better.","",
        "| Model | M1 raw | M1 gain | S14 raw | Q F062 | Q F087 |","|---|---:|---:|---:|---:|---:|"]
    labels=dict(equal_eclipse="Equal disks + tidal modulation",contact="Roche contact geometry",radial6500="Radial proxy 6500 K",
        radial8000="Radial proxy 8000 K",radial9500="Radial proxy 9500 K",flexible_radius="Two radius harmonics",
        constant_T="Constant temperature, varying area",low_T_change="Small thermal coefficients",symmetric_fourier="Symmetric Fourier reference")
    for name,label in labels.items():
        x=mod[name]
        lines.append(f"| {label} | {x['rms']['M1']:.3f} | {fitdata['fits']['gain_pp'][name]['rms']['M1']:.3f} | {x['rms']['S14']:.3f} | {residual(name):.3f} | {x['q_compare']['primary']['F087']['rms_pp']:.3f} |")
    lines.extend(["","## Interpretation and limitations","",
        "The best-fitting repeat period and trial orbital period are distinct hypotheses. Equal consecutive eclipses can repeat at half the orbital period. A better BIC for P identifies a simpler waveform. It cannot exclude that geometry. The orbital power calculation assumes a sinusoidal depth contrast and the specified covariance.","",
        "The 522 prior and 65 supplemental F146 measurements use separate zero points. Three harmonics at P are compared with six at 2P. The reflection test fits the symmetry axis and compares cosine-only terms to independent sine and cosine coefficients. Conditional p-values assume a Matérn 3/2 process of 1 pp at 0.5 h and 2.5 pp white noise. The reported errors condition on the adopted ephemeris. The paired RMS interval resamples 16 half-hour blocks 10,000 times. It excludes model selection and training uncertainty. The M1, S14 and Q observations were inspected in earlier sprints.","",
        "The equal-disk approximation uses a circular orbit, uniform disks, free inclination and radius, sinusoidal tidal modulation and constant dilution. The contact model retains the earlier Roche geometry with refitted phase, brightness ratio and dilution. The radial proxies use a sinusoidal radius, two temperature harmonics and blackbody spectra integrated over cached Roman passbands. The temperature grid contains assumed model scales. Several fitted coefficients reach bounds. None of the proxy fits measures the actual radius, temperature or orbital inclination.","",
        "Band scaling fits within each sequence and detector using the M prediction. F062/F087/F106 versus F158/F184 is a descriptive contrast, with F213 reported separately because of its sky sensitivity. Errors use the larger of a formal residual-scaled estimate and a half-hour clustered estimate. Sparse sampling, shared flux calibration and normalization can bias these uncertainties. A constant-temperature model is a limiting case. The checks on alternate apertures, phase and lower thermal amplitudes are exploratory.","",
        "## Archive and next test","",data[v.STAGES[0]]["reason"],"",
        "A field footprint does not establish a distinct source measurement. Resolve the target from nearby VMC sources before using older photometry. The most direct new test would be phase-resolved spectra for two sets of lines moving in opposite directions on the proposed orbit. Simultaneous blue and near-infrared monitoring of both minima would test the thermal predictions.","",
        f"Archive under outputs/roman-verification/{BATCH}/. See shape.json, colors.json, expanded.json, external.json, screen.json, progress.sqlite3 and verified/gate_receipt.json. Offline Docker used 1.5 CPUs, 2 GiB including swap, one numerical thread and seed {SEED}. Only the archive inventory used networking. Replay the grade with bash scripts/run_roman_lmc_sprint17.sh replay.","",
        "## Official verification","",(O/"verified/summary.md").read_text().replace("# WFI09-2986","### WFI09-2986")])
    (O/"report.md").write_text("\n".join(lines)+"\n")
    print(data["stage_7_decision"],[data[k]["status"] for k in v.STAGES])
    paths=[f for f in O.rglob("*") if f.is_file() and f not in [O/"progress.sqlite3",O/"SHA256SUMS"]]
    for root in roots:
        paths.extend([root/"SHA256SUMS",root/"progress.sqlite3"])
        paths.extend(root.rglob("*.json"))
    with closing(sqlite3.connect(O/"progress.sqlite3")) as db,db:
        db.execute("create table receipt_hashes(batch text,path text,sha256 text,primary key(batch,path))")
        db.executemany("insert into receipt_hashes values(?,?,?)",[(BATCH,str(f),sha(f)) for f in paths])
    log("index","succeeded",batch=BATCH,peak_mib=peak,receipt=sha(O/"verified/gate_receipt.json"))



if __name__=="__main__":
    job=sys.argv[1]
    check(network_disabled()==(job!="coverage") and os.environ["IMAGE"]==plan["image"] and SEED==20261213,"runtime")
    check(sha(L/"SHA256SUMS")=="80d6c335fd469e6efda35e5c00e81286c8fc0a35ed2218806e29486c6695a3cf","prior")
    check(sha(S/"SHA256SUMS")=="7b9b8c914d1aacb5afcbb9098d08a28f2a2bfc6f6e46786054cfe35188154e74","Sprint16")
    O.mkdir(exist_ok=True)
    code=O/(job+".py")
    shutil.copy(__file__,code)
    with progress_run(O/"progress.sqlite3","sprint17-"+job) as log:
        log("begin","succeeded",batch=BATCH,code=sha(code),image=os.environ["IMAGE"],cpu=1.5,memory_gib=2,
            seed=SEED,offline=network_disabled())
        globals()[job](log)
        log("end","succeeded",batch=BATCH,peak_mib=s.peak())
    ledger(O/"progress.sqlite3")
    seal(O)


