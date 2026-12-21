"""Sprint 12: complete WFI09-2986 Dataset M and evaluate frozen waveforms."""
import os
import sys
import csv
import resource
import sqlite3
from contextlib import closing
import hashlib
from datetime import datetime, timezone
from pathlib import Path
import numpy as np
from progress import progress_run, network_disabled, file_sha256 as sha
from roman_lmc_sprint7 import check, read, rows, BATCH, SEED
from roman_lmc_sprint11 import (SCENE, A, EXISTING, M, S, T, UID, LOCK, MODELS,
    save, seal, integrity, header, header_tree, points, filename, forecasts, RemoteObject)
from roman_lmc_sprint9 import pulsation

OUT=Path("sprint12")
DB=OUT/"progress.sqlite3"
REG=OUT/"plan.json"
P=Path("sprint11")
DISC=SCENE.parent/"candidate_light_curves/wfi09-fresh_2986.csv"


def freeze(log):
    from astropy.coordinates import SkyCoord
    from astropy.time import Time
    import re
    prior=read(T/"input/run.json")
    ref=rows(S/"visits.csv")
    ps=read(T/"positions.json")
    clock=lambda v:datetime.fromisoformat(ps[v]["mid"]).replace(tzinfo=timezone.utc)
    zero=clock(ref[0]["visit"])
    m8={r["visit"] for r in rows(M/"M_native.csv")}
    m11={r["visit"] for r in rows(P/"visits.csv")}
    vs=sorted(set(ps)-m8-m11,key=clock)
    check(len(ps)==579 and len(vs)==110 and len(m8)==438 and len(m11)==31,"roster")
    seen={r["visit"] for r in rows(EXISTING)+rows(DISC)}&set(vs)
    archive=Path("/archive")
    full={r["visit"]:dict(path=str(archive/r["path"]),hash=r["sha256"],kind="full")
          for f in ["lmc-sample","lmc-holdout"] for r in read(archive/f/"manifest.json")}
    fresh={r["visit"]:dict(path="/fresh/"+r["cutout"],hash=r["cutout_sha256"],kind="patch")
           for r in read(Path("outputs/roman-lmc-discovery/fresh_patch_manifest.json"))["visits"]}
    local={**full,**fresh}
    check(len(seen)==70 and set(vs)&set(local)==seen,"previous use")
    coords=prior["icrs_coords"]
    sky=SkyCoord(coords["ra_deg"],coords["dec_deg"],unit="deg").cartesian.xyz.value
    stars=points()
    with np.load(M/"M_measurements.npz") as z:
        check(list(z["source"])==list(stars),"source order")
    plan=[]
    for v in [ref[0]["visit"]]+vs:
        path=header(v)
        check(sha(path)==ps[v]["sha256"],v)
        raw=path.read_bytes()
        prefix,wcs,ident=header_tree(raw)
        check(ident==(v,"WFI09","F146") and prefix==raw,"header")
        loc=np.asarray(wcs.invert(*np.array([p["sky_deg"][0] for p in stars.values()]).T,with_bounding_box=False)).T
        xy=np.rint(loc).astype(int)-25
        check(xy.min()>=0 and xy.max()+51<=4088,"containment")
        fields=dict(x.strip().split(": ",1) for x in re.search(rb"\n    ephemeris: \{([^}]+)\}",raw)[1].decode().split(","))
        check(fields["ephemeris_reference_frame"]=="ICRS/BCRS","ephemeris")
        mid=Time(clock(v))
        dt=(mid.mjd-float(fields["time"]))*86400
        check(abs(dt)<300,"clock")
        position=np.array([float(fields["spatial_"+i])+dt*float(fields["velocity_"+i]) for i in "xyz"])
        bj=mid.tdb.jd+position@sky/299792.458/86400
        if v not in vs:
            bj0=bj
            continue
        t=(clock(v)-zero).total_seconds()/3600
        plan.append(dict(visit=v,product=filename(v),mid_utc=clock(v).isoformat(),bjd_tdb=bj,
            t_hr=t,phase_84_bjd=((bj-bj0)*24/8.4)%1,header_sha256=sha(path),origins=xy,primary=v not in seen,local=local.get(v),margin=int(min(xy.min(),(4088-xy-51).min()))))
    pred=forecasts([a["t_hr"] for a in plan])
    for i,r in enumerate(plan):
        r["expected_pp"]={k:p[i] for k,p in pred.items()}
    lock=dict(batch=BATCH,target=UID,icrs=coords,previous_receipt=sha(T/"verified/gate_receipt.json"),
        freeze_utc=datetime.now(timezone.utc).isoformat(),image=os.environ["IMAGE"],seed=SEED,
        code=sha(Path(__file__)),versions={str(f):sha(f) for f in (SCENE,A,EXISTING,DISC,P/"SHA256SUMS",M/"SHA256SUMS",S/"SHA256SUMS",T/"SHA256SUMS")},
        params=read(S/"parameters.json")["fit"],periods_hr=[8.4,4.2],origin_mid_utc=zero.isoformat(),origin_bjd_tdb=bj0,
        clock="Frozen Sprint 9 elapsed UTC, identical exposures. BJD phase recorded relative to same first midpoint.",
        stars=list(stars),visits=plan,excluded=sorted(seen),
        primary="8.4 h contact vs 4.2 h three-harmonic waveform. Two harmonics secondary. Predictions in pp relative to M0 mean.",
        extraction="Sprint 8 native target, PSF neighbor subtraction, 7 references, 3 px, original masks. Raw primary per Sprint 10. Ensemble sensitivity.",
        normalization="Divide by corresponding M0 median, subtract M0 mean in these units, multiply by 100. No new offset, phase or scale.",
        usable="All common finite positive-error extractions with >=5 references, no target DQ flags within 1.5 px. No flux cuts.",
        score="Predictive log density of fixed M0 templates given M0 with zero-mean Matern 3/2 plus white. Equal prior on 80 Sprint 10 grid cells. Higher better. No retuning. Raw primary, gain sensitivity.",
        noise=dict(sigma_pp=[.25,1,2,4],rho_hr=[.1,.5,1.5,4,9],white_pp=[1,1.6,2.5,4]),
        alternating="Full M BJD fold. At M0 wave3 minimum minus half an orbit later, use 6-harmonic 8.4h GLS with Sprint 10 (1,.5,2.5) covariance. Compare odd harmonics to even only, repeat on gain and without each trough.",
        decision="Descriptive only unless same winner on both reductions, abs delta log density >5 and >=8 independent 30-minute blocks covering both troughs. No regrading.",
        selection="Exactly 110 outside S8 and S11. Primary prediction only on 40 absent from both legacy target lists. Others are diagnostic.")
    save(REG,lock)
    print("Coverage",min(x["margin"] for x in plan),"primary",sum(x["primary"] for x in plan))
    print(BATCH,len(vs),plan[0]["mid_utc"],plan[-1]["mid_utc"],sha(REG),flush=True)
    log("frozen","succeeded",batch=BATCH,sha256=sha(REG))


def local(log):
    import asdf
    import gc
    folder=OUT/"stamps"
    folder.mkdir()
    retained=[]
    issues=[]
    for r in read(REG)["visits"]:
        m=r["local"]
        if not m:
            continue
        v=r["visit"]
        p=Path(m["path"])
        origins=np.array(r["origins"])
        try:
            check(sha(p)==m["hash"],"local digest mismatch")
            with asdf.open(p,lazy_load=True) as src:
                obj=src["roman"] if m["kind"]=="full" else src["patches"]["fresh"]
                offset=np.zeros(2,int) if m["kind"]=="full" else np.asarray(obj["bounds"][:2],int)
                xy=origins-offset
                check(xy.min()>=0 and np.all(xy+51<=np.array(obj["data"].shape[::-1])),"incomplete stamp bounds")
                arrays={k:np.stack([obj[k][y:y+51,x:x+51] for x,y in xy]) for k in ["data","err","dq"]}
            del obj,src
            gc.collect()
            check(all(a.shape==(8,51,51) for a in arrays.values()),"shape")
        except (ValueError,OSError,KeyError) as err:
            issues.append([v,str(err)])
            print("Missing local",issues[-1],flush=True)
            continue
        path=folder/(v+".npz")
        np.savez_compressed(path,**arrays,origins=origins)
        with np.load(path) as crop:
            check(all(np.array_equal(crop[k],a,equal_nan=True) for k,a in arrays.items()),v)
        save(path.with_suffix(".json"),dict(visit=v,source=m,ok=True,requested=0,plan=sha(REG),
             header_sha256=r["header_sha256"],stamp_sha256=sha(path),errors=[]))
        log("cache","succeeded",batch=BATCH,visit=v,source=m,sha256=sha(path))
        retained.append(v)
        if len(retained)%10==0:
            print("local",len(retained),flush=True)
    save(OUT/"local.json",dict(retained=retained,issues=issues))
    print("Verified local",len(retained),"issues",len(issues),flush=True)


def fetch(log):
    from concurrent.futures import ThreadPoolExecutor,as_completed
    import requests
    from roman_lmc_microstamps_transport import read_stamps
    plan=read(REG)
    folder=OUT/"stamps"
    folder.mkdir(exist_ok=True)
    def obtain(r):
        v=r["visit"]
        check(filename(v)==r["product"] and sha(header(v))==r["header_sha256"],v)
        path=folder/(v+".npz")
        record=path.with_suffix(".json")
        if record.exists():
            old=read(record)
            if old["ok"]:
                check(sha(path)==old["stamp_sha256"] and old["plan"]==sha(REG),v)
                return old
        else:
            old=dict(visit=v,ok=False,plan=sha(REG),requests=[],errors=[],requested=0)
        url="https://stpubdata.s3.us-east-1.amazonaws.com/roman/public/1018/L2/"+r["product"]
        origins=np.array(r["origins"])
        bounds=[(*a,*(a+51)) for a in origins]
        for host in [url,url.replace("s3.us-east-1","s3")]:
            try:
                with requests.Session() as session:
                    remote=RemoteObject(session,host)
                    def limited(off,n):
                        off,n=int(off),int(n)
                        check(old["requested"]+n<=300*1024**2,"range cap")
                        old["requested"]+=n
                        payload=remote.read(off,n)
                        old["requests"].append([host,remote.etag,off,n,hashlib.sha256(payload).hexdigest()])
                        return payload
                    prefix,_,identity=header_tree(limited(0,131072))
                    check(identity==(v,"WFI09","F146") and prefix==header(v).read_bytes(),"header mismatch")
                    arrays=read_stamps(prefix,limited,remote.size,bounds,read_ahead=1024**2)
                check(all(a.shape==(len(origins),51,51) for a in arrays.values()),"shape")
                np.savez_compressed(path,origins=origins,**arrays)
                with np.load(path) as z:
                    check(all(np.array_equal(val,z[k],equal_nan=True) for k,val in arrays.items()),"readback")
                old.update(ok=True,stamp_sha256=sha(path),object_size=remote.size,etag=remote.etag,
                           url=host,header_sha256=r["header_sha256"],bounds=bounds)
                break
            except (OSError,RuntimeError,ValueError,requests.RequestException) as exc:
                old["errors"].append(str(exc)[:200])
        save(record,old)
        return old
    with ThreadPoolExecutor(max_workers=5) as pool:
        tasks=[pool.submit(obtain,r) for r in plan["visits"]]
        for fut in as_completed(tasks):
            x=fut.result()
            if x["requested"]:
                print(x["visit"],x["ok"],x["requested"],x["errors"],flush=True)
            log("range_receipt","succeeded",batch=BATCH,visit=x["visit"],acquired=x["ok"],
                requested=x["requested"],sha256=sha(folder/(x["visit"]+".json")))
    missing=[f.result()["visit"] for f in tasks if not f.result()["ok"]]
    save(OUT/"fetch.json",dict(missing=missing,requested=sum(f.result()["requested"] for f in tasks)))
    print("Missing",missing,flush=True)


def measure(log):
    import roman_lmc_sprint11 as earlier
    plan=read(REG)
    check(not read(OUT/"fetch.json")["missing"],"missing visits")
    # Reuse the exact Sprint 11 extraction against this run's input directory.
    old=earlier.OUT,earlier.REG
    try:
        earlier.OUT,earlier.REG=OUT,REG
        a,ae,b,be,n,flags,ok=earlier.extract(plan,log)
    finally:
        earlier.OUT,earlier.REG=old
    table=[]
    for i,r in enumerate(plan["visits"]):
        rec=read(OUT/"stamps"/(r["visit"]+".json"))
        table.append(dict(visit=r["visit"],source=rec.get("source",{}).get("kind","range"),
            mid_utc=r["mid_utc"],bjd_tdb=r["bjd_tdb"],t_hr=r["t_hr"],previously_measured=not r["primary"],
            valid=bool(ok[i]),refs=n[i],core_dq=flags[i],
            raw_pp=a[i] if ok[i] else None,raw_error_pp=ae[i] if ok[i] else None,
            gain_pp=b[i] if ok[i] else None,gain_error_pp=be[i] if ok[i] else None,**r["expected_pp"]))
    csv_out("new_visits.csv",table)
    print("valid",sum(ok),"unseen",sum(r["valid"] and not r["previously_measured"] for r in table))
    log("measure","succeeded",batch=BATCH,count=int(ok.sum()),sha256=sha(OUT/"new_visits.csv"))


def csv_out(name,data):
    with (OUT/name).open("w",newline="") as f:
        w=csv.DictWriter(f,fieldnames=list(data[0]))
        w.writeheader()
        w.writerows(data)


def series():
    plan=read(REG)
    past=rows(M/"M_native.csv")
    train=np.array([r["arm"]=="0" for r in past])
    with np.load(M/"M_measurements.npz") as z:
        raw=z["rates"][:,0,0]
    gain=np.array([float(r["flux"]) if r["flux"] else np.nan for r in past])
    with np.load(T/"inputs.npz") as z:
        bjd=dict(zip([r["visit"] for r in rows(S/"visits.csv")],z["bj"],strict=True))
    def standard(x):
        return 100*(x-np.mean(x[train]))/np.median(x[train])
    raw,gain=standard(raw),standard(gain)
    out=[]
    def push(v,tag,bj,u,a,b):
        out.append(dict(visit=v,cohort=tag,bjd_tdb=float(bj),t_hr=float(u),raw_pp=float(a),gain_pp=float(b)))
    epoch=datetime.fromisoformat(past[np.flatnonzero(train)[0]]["utc"])
    for j,r in enumerate(past):
        if r["arm"] in ("0","1"):
            check(r["valid"]=="True" and int(r["references"])>=5,"prior quality")
            push(r["visit"],"M"+r["arm"],bjd[r["visit"]],(datetime.fromisoformat(r["utc"])-epoch).total_seconds()/3600,
                 raw[j],gain[j])
    for r in rows(P/"visits.csv"):
        if r["usable"]=="True":
            push(r["visit"],"S11",r["bjd_tdb"],r["t_hr"],r["raw_pp"],r["gain_pp"])
    for r in rows(OUT/"new_visits.csv"):
        if r["valid"]=="True":
            push(r["visit"],"legacy" if r["previously_measured"]=="True" else "new",
                 r["bjd_tdb"],r["t_hr"],r["raw_pp"],r["gain_pp"])
    out.sort(key=lambda r:r["bjd_tdb"])
    check(len(set(r["visit"] for r in out))==len(out),"duplicate")
    u=np.array([r["t_hr"] for r in out])
    pred=forecasts(u)
    for i,r in enumerate(out):
        r.update({k:pred[k][i] for k in MODELS})
    csv_out("combined.csv",out)
    return out


def whiten(t,values,sigma,rho,white):
    from scipy.linalg import cholesky,solve_triangular
    r=np.sqrt(3)*abs(t[:,None]-t)/rho
    cov=sigma**2*(1+r)*np.exp(-r)
    cov.flat[::len(t)+1]+=white**2
    L=cholesky(cov,lower=True)
    return solve_triangular(L,values,lower=True),np.log(L.diagonal()).sum()


def predictions(t,cohort,obs,pred,grid):
    """log p(test|M0) = log p(test,M0) - log p(M0), same noise priors."""
    from scipy.special import logsumexp
    residual=np.column_stack([obs-pred[k] for k in MODELS])
    check(np.isfinite(residual).all(),"invalid model input")
    def evidence(i):
        ll=[]
        for hyp in grid:
            v,logdet=whiten(t[i],residual[i],*hyp)
            ll.append(-.5*((v*v).sum(axis=0)+len(v)*np.log(2*np.pi))-logdet)
        return np.array(ll)
    train=cohort=="M0"
    base=evidence(train)
    out={}
    for name,m in [("new",cohort=="new"),("legacy",cohort=="legacy"),
                   ("sprint12",np.isin(cohort,["new","legacy"])),("all_nontraining",~train)]:
        check(m.any(),"no test points")
        joint=evidence(train|m)
        scores=logsumexp(joint,axis=0)-logsumexp(base,axis=0)
        rms=np.sqrt(np.mean(residual[m]**2,axis=0))
        shape=np.std(residual[m],axis=0)
        # Fixed earlier GP scales test sensitivity to marginalization.
        index=grid.index((1,.5,2.5))
        fixed=(joint-base)[index]
        out[name]=dict(n=int(m.sum()),rms=dict(zip(MODELS,rms)),shape_rms=dict(zip(MODELS,shape)),
            log_predictive=dict(zip(MODELS,scores)),fixed_noise=dict(zip(MODELS,fixed)),
            wave3_minus_contact=scores[1]-scores[0],fixed_delta=fixed[1]-fixed[0],
            blocks=int(len(np.unique(np.floor(2*(t[m]-min(t[m])))))),
            span_h=np.ptp(t[m]),joint_grid_logL=joint)
    out["base_grid_logL"]=base
    return out


def alternate(t,y,anchor,hyp=(1,.5,2.5)):
    """Difference at the two conjunction phases from a six-harmonic GLS fit."""
    from scipy.stats import chi2
    angle=2*np.pi*(t-anchor)/8.4
    X=np.column_stack([np.ones(len(t))]+[f(k*angle) for k in range(1,7) for f in (np.cos,np.sin)])
    h=np.zeros(13)
    h[[1,5,9]]=2
    z,_=whiten(t,np.column_stack([X,y]),*hyp)
    x,r=z[:,:-1],z[:,-1]
    def fit(design):
        c,_,rank,_=np.linalg.lstsq(design,r,rcond=None)
        check(rank==design.shape[1],"harmonic rank")
        return c,np.sum((r-design@c)**2)
    c,sse=fit(x)
    _,even=fit(x[:,[0,3,4,7,8,11,12]])
    v=np.linalg.inv(x.T@x)
    # Block sandwich around the GLS estimating equations.
    rob={}
    for minutes in (30,60):
        g=np.floor((t-t.min())*60/minutes)
        blocks=np.unique(g)
        score=x*(r-x@c)[:,None]
        cells=np.stack([score[g==b].sum(0) for b in blocks])
        rob[str(minutes)]=np.linalg.norm(cells@v@h)*np.sqrt(len(blocks)/(len(blocks)-1)*(len(t)-1)/(len(t)-len(c)))
    return dict(n=len(t),difference_pp=h@c,se_pp=np.sqrt(h@v@h),block_se=rob,
        sse=sse,dof=len(y)-13,delta_chi2=even-sse,p_odd_conditional=chi2.sf(max(0,even-sse),6),
        bic_84_minus_42=sse-even+6*np.log(len(t)),condition=float(np.linalg.cond(x)))


def stats(log):
    import itertools
    table=series()
    plan=read(REG)
    def col(k):
        return np.asarray([r[k] for r in table])
    t=(col("bjd_tdb")-plan["origin_bjd_tdb"])*24
    check((np.diff(t)>0).all(),"chronology")
    cohort=col("cohort")
    train=cohort=="M0"
    check(train.sum()==208,"M0")
    pred={k:col(k) for k in MODELS}
    for f in plan["visits"]:
        i=col("visit")==f["visit"]
        if i.any():
            np.testing.assert_allclose([pred[k][i][0] for k in MODELS],[f["expected_pp"][k] for k in MODELS],
                                        rtol=0,atol=1e-7)
    # Same grid and M0 phase convention as Sprint 9, transferred to the BJD clock.
    a=np.arange(4096)*4.2/4096
    c=plan["params"]["wave3"]["coefficients"]
    l=np.column_stack([fn(2*np.pi*a*k/4.2) for k in [1,2,3] for fn in (np.cos,np.sin)])
    anchor=a[np.argmin(l@c)]
    event=np.rint((t-anchor)/4.2).astype(int)
    offset=t-anchor-4.2*event
    core=abs(offset)<=.504
    fresh=cohort=="new"
    windows=[]
    for j in np.unique(event[core]):
        mask=core&(event==j)
        narrow=mask&(abs(offset)<=.15)
        windows.append(dict(index=j,parity="A" if j%2==0 else "B",center_h=anchor+4.2*j,n=mask.sum(),
            new_count=(mask&fresh).sum(),central=narrow.sum(),raw_depth_pp=-col("raw_pp")[narrow].mean() if narrow.any() else None,
            gain_depth_pp=-col("gain_pp")[narrow].mean() if narrow.any() else None))
    csv_out("minima.csv",windows)
    grid=list(itertools.product(*(plan["noise"][k] for k in ("sigma_pp","rho_hr","white_pp"))))
    check(len(grid)==80,"noise grid")
    result={"anchor_hr":anchor,"events":windows,"noise_grid":grid}
    for key in ["raw","gain"]:
        y=col(key+"_pp")
        measurement=alternate(t,y,anchor)
        deletion=[]
        for w in windows:
            i=~(core&(event==w["index"]))
            deletion.append(alternate(t[i],y[i],anchor))
        result[key]=dict(gls=measurement,without_trough=deletion,
            longer_noise=alternate(t,y,anchor,(1,1.5,2.5)),
            scores=predictions(t,cohort,y,pred,grid))
        print(key,measurement,flush=True)
        for k in ("new","sprint12","all_nontraining"):
            m=result[key]["scores"][k]
            print(k,m["n"],m["rms"],m["wave3_minus_contact"],m["fixed_delta"],flush=True)
    dr,dg=[result[k]["scores"]["new"]["wave3_minus_contact"] for k in ("raw","gain")]
    support=[sum(core&fresh&(event%2==x)) for x in (0,1)]
    result.update(batch=BATCH,plan_sha256=sha(REG),new_support=support,
        total=len(t),blocks=result["raw"]["scores"]["new"]["blocks"],
        overlap=int(sum(col("cohort")=="legacy")),primary=int(sum(fresh)),span_hr=np.ptp(t))
    result["strong"]=bool(min(support)>0 and result["blocks"]>=8 and min(abs(dr),abs(dg))>5 and dg*dr>0)
    print("support",support,"blocks",result["blocks"],"verdict",result["strong"])
    save(OUT/"comparison.json",result)
    log("correlated_noise","succeeded",batch=BATCH,sha256=sha(OUT/"comparison.json"))


def draw(data,series):
    import xml.etree.ElementTree as ET
    e=['<svg xmlns="http://www.w3.org/2000/svg" viewBox="0 0 980 730" role="img">',
        '<title>WFI09-2986 brightness over time and alternating minima</title>',
        '<rect width="980" height="730" fill="white"/><g font-family="Arial,sans-serif">']
    def label(x,y,text,size=14,color="#173650",anchor="start"):
        e.append(f'<text x="{x}" y="{y}" text-anchor="{anchor}" font-size="{size}" fill="{color}">{text}</text>')
    def line(x,y,u,v,col="#e2e9ef"):
        e.append(f'<path d="M{x},{y} L{u},{v}" fill="none" stroke="{col}"/>')
    def point(x,y,color,r):
        e.append(f'<circle cx="{x:.2f}" cy="{y:.2f}" r="{r}" fill="{color}" opacity=".82"/>')
    label(62,42,"WFI09-2986   /   Roman F146",27)
    label(62,71,"Brightness relative to the training mean in percentage points. The two panels use the same measurements.",16)
    label(62,108,"All usable measurements",18)
    colors={"legacy":"#7957ae","new":"#bd480d"}
    for j,(s,k) in enumerate([("Earlier samples","M0"),("Re-extracted","legacy"),("New","new")]):
        x=528+j*148
        point(x,102,colors.get(k,"#7593ab"),4)
        label(x+11,108,s)
    t=np.array([float(r["bjd_tdb"]) for r in series])
    t=(t-read(REG)["origin_bjd_tdb"])*24
    y=np.array([float(r["raw_pp"]) for r in series])
    for panel in [0,1]:
        top=136+311*panel
        lo,hi=(-.2,21.4) if panel==0 else (-.6,.6)
        period=4.2
        cycles=np.rint((t-data["anchor_hr"])/period)
        x=t if panel==0 else t-data["anchor_hr"]-cycles*period
        X=lambda u:86+846*(u-lo)/(hi-lo)
        low,high=(-35,30) if panel==0 else (-35,0)
        low=min(low,np.floor(y[abs(x)<=hi].min()/5)*5)
        high=max(high,np.ceil(y[abs(x)<=hi].max()/5)*5)
        Y=lambda v:top+207*(high-v)/(high-low)
        for val in range(int(low),int(high)+1,5 if panel else 10):
            label(75,Y(val)+5,str(val),13,anchor="end")
            line(86,Y(val),932,Y(val))
        for tick in (range(0,22,2) if panel==0 else np.arange(-.5,.51,.25)):
            label(X(tick),top+228,f"{tick:g}",13,anchor="middle")
        if panel:
            label(62,top-22,"Alternating minima, folded at 4.2 h",18)
            for i,col in enumerate(["#076e79","#c14b0d"]):
                point(708+i*110,top-27,col,4)
                label(720+i*110,top-22,"A" if i==0 else "B")
            line(X(0),top,X(0),top+207,"#8497a7")
        else:
            for w in data["events"]:
                line(X(w["center_h"]),top,X(w["center_h"]),top+207,"#a4b2c6")
                label(X(w["center_h"]),top-4,w["parity"],12,anchor="middle")
        for j in sorted(range(len(x)),key=lambda k:series[k]["cohort"] in colors):
            if lo<=x[j]<=hi:
                col=colors.get(series[j]["cohort"],"#7593ab") if panel==0 else ["#076e79","#c14b0d"][int(cycles[j])%2]
                point(X(x[j]),Y(y[j]),col,3.4 if panel or series[j]["cohort"] in colors else 2.3)
        label(511,top+253,"Hours from reference midpoint (BJD TDB)" if not panel else "Hours from predicted trough",15,anchor="middle")
    path=OUT/"alternation.svg"
    path.write_text("\n".join(e+["</g></svg>"]))
    ET.parse(path)

def report(log):
    import shutil,tarfile
    from jsonschema import Draft202012Validator
    prior=read(T/"verified/gate_receipt.json")
    Draft202012Validator(read(T/"code/gate_schema.json")).validate(prior)
    data=read(OUT/"comparison.json")
    plan=read(REG)
    check(data["batch"]==BATCH and data["plan_sha256"]==sha(REG),"identity")
    check(plan["previous_receipt"]==sha(T/"verified/gate_receipt.json"),"prior")
    visits=rows(OUT/"new_visits.csv")
    combined=rows(OUT/"combined.csv")
    check(len(visits)==110 and len(combined)==data["total"],"counts")
    draw(data,combined)
    with tarfile.open(OUT/"stamps.tar","w") as pack:
        for r in plan["visits"]:
            p=OUT/"stamps"/(r["visit"]+".npz")
            meta=p.with_suffix(".json")
            check(sha(p)==read(meta)["stamp_sha256"] and read(meta)["plan"]==sha(REG),"stamp hash")
            for f in [p,meta]:
                pack.add(f,arcname=str(f.relative_to(OUT)))
    with tarfile.open(OUT/"stamps.tar") as pack:
        check(len(pack.getmembers())==220,"stamps")
        for a in pack:
            f=OUT/a.name
            check(hashlib.sha256(pack.extractfile(a).read()).hexdigest()==sha(f),"extract")
    shutil.rmtree(OUT/"stamps")
    code=OUT/"code"
    code.mkdir()
    with closing(sqlite3.connect(DB)) as db:
        for job,digest in db.execute("select replace(r.job,'sprint12-',''),json_extract(e.details,'$.code') from runs r join events e on e.run_id=r.id where e.stage='begin'"):
            path=Path(__file__) if job=="report" else Path("snapshots")/(job+".py")
            check(sha(path)==digest,job)
            shutil.copyfile(path,code/(job+".py"))
    check(sha(code/"freeze.py")==plan["code"],"freeze")
    shutil.copyfile("scripts/run_roman_lmc_sprint12.sh",code/"replay.sh")
    local=read(OUT/"local.json")
    net=read(OUT/"fetch.json")
    support=data["new_support"]
    n=data["primary"]+data["overlap"]
    check(sum(x["valid"]=="False" and int(x["refs"])==0 for x in visits)==17,"failure audit")
    check(not data["strong"] and support==[0,0],"review decision")
    txt=["# Sprint 12 · WFI09-2986","",f"Run `{BATCH}` · previous tier `{prior['stage_7_decision']['tier']}` · follow-up only","",
         f"The 110 remaining visits yielded {n} usable measurements. The test of frozen predictions uses {data['primary']} new measurements. "
         "The three-harmonic 4.2 h waveform predicts the new measurements better than the frozen 8.4 h contact model. Neither trough has new coverage to establish a class.","",
         f"Plan SHA-256 `{sha(REG)}`. The plan was sealed locally before pixel extraction. "
         "All 110 calibrated WFI09 headers matched their expected digests. Target and seven reference stamps fit on silicon. "
         f"Reused {len(local['retained'])} checksum-verified local files. Public S3 range requests for the rest totaled {net['requested']:,} bytes. "
         "Only the headers, ranges and extracts were verified for remote files. The full parent images were not downloaded.","",
         "## Selection","",
         "| Cohort | Attempted | Used |","|---|---:|---:|",
         "| Sprint 8 | 438 | 402 |","| Sprint 11 | 31 | 27 |",
         f"| Sprint 12 previously measured | 70 | {data['overlap']} |",
         f"| Sprint 12 new | 40 | {data['primary']} |",
         f"| Total | 579 | {data['total']} |","",
         "Earlier selection masks are retained, including the 13-visit buffer. The new selection requires finite target measurements and errors, "
         "five valid references and a clean 1.5 px target core. No flux clipping. The primary aperture rates are neighbor-subtracted, "
         "with ensemble gain correction tested separately. All amplitudes are percentage points of the training median.","",
         "## Alternating minima","",
         "A is the trough of the training waveform. B follows 4.2 hours later. Negative A minus B means A is fainter. "
         "The joint fit uses a six-harmonic 8.4 h model on BJD TDB and generalized least squares. "
         "The covariance uses the Sprint 10 Matérn 3/2 scales of 1 pp correlated amplitude, 0.5 h timescale and 2.5 pp white noise. "
         "The comparison removes all odd harmonics for the 4.2 h model. Positive ΔBIC favors that simpler repeat.","",
         "| Reduction | A minus B (pp) | GP SE | 30 min SE | 60 min SE | ΔBIC | Leave-one-trough-out range |",
         "|---|---:|---:|---:|---:|---:|---:|"]
    for k in ("raw","gain"):
        r=data[k]["gls"]
        cuts=[a["difference_pp"] for a in data[k]["without_trough"]]
        txt.append(f"| {k} | {r['difference_pp']:+.3f} | {r['se_pp']:.3f} | {r['block_se']['30']:.3f} | "
            f"{r['block_se']['60']:.3f} | {r['bic_84_minus_42']:+.2f} | {min(cuts):+.3f} to {max(cuts):+.3f} |")
    txt+=["","| Trough | Elapsed hours | Central visits | Mean drop (pp) |",
          "|---|---:|---:|---:|"]
    for r in data["events"]:
        txt.append(f"| {r['parity']} | {r['center_h']:.3f} | {r['central']} | {r['raw_depth_pp']:.2f} |")
    txt+=["", "Drops are measured within nine minutes of the frozen centers. They are descriptive averages. "
          f"The joint odd-harmonic test gives Δχ² = {data['raw']['gls']['delta_chi2']:.2f} for six extra terms "
          f"(conditional p = {data['raw']['gls']['p_odd_conditional']:.3f}). The data do not establish alternating minima. "
          "All 17 lost extractions had zero usable reference measurements.","", "The reported errors are conditional on the chosen fold and noise model. "
        "Deletion removes observations within ±0.504 h of one predicted trough. "
        "Equal-depth binaries can have little odd-harmonic power.","",
        "## Frozen waveform predictions","",
        "Use the original Sprint 9 contact template and three-harmonic 4.2 h waveform at elapsed UTC, "
        "with no post-training adjustment. Integrate Matérn 3/2 and white noise over 80 grid points with equal prior mass. "
        "Log predictive density is the joint log marginal likelihood minus the training log marginal likelihood. "
        "Positive differences favor the Fourier waveform. Scores compare fixed templates, not the probabilities of stellar classes.","",
        "| Cohort | Reduction | n | Contact RMS | Waveform RMS | Δ log predictive density | Fixed-noise Δ |",
        "|---|---|---:|---:|---:|---:|---:|"]
    for name in ("new","legacy","sprint12","all_nontraining"):
        for k in ("raw","gain"):
            r=data[k]["scores"][name]
            txt.append(f"| {name} | {k} | {r['n']} | {r['rms']['contact']:.3f} | {r['rms']['wave3']:.3f} | "
                       f"{r['wave3_minus_contact']:+.3f} | {r['fixed_delta']:+.3f} |")
    txt+=["",f"The primary sample covers {data['blocks']} occupied 30-minute blocks. "
         f"Within ±0.504 h of A and B it contributes {support[0]} and {support[1]} visits respectively. "
         "The decision rule needs coverage of both troughs, at least eight independent blocks, and a consistent log-score advantage above five "
         "in both reductions. Broader cohorts reuse prior measurements. A Fourier curve can describe binary modulation as well as pulsation.","",
         f"Evidence in `outputs/roman-verification/{BATCH}/` includes the plan, per-visit CSVs, minimum counts, "
         "comparison.json, alternation.svg, SQLite ledger, source snapshots, range receipts and checksums. "
         "Replay offline using `bash scripts/run_roman_lmc_sprint12.sh`. Acquisition alone used networking. "
         "The Docker image was pinned with 1.5 CPUs, 2 GiB memory and swap combined, and one numerical thread."]
    (OUT/"report.md").write_text("\n".join(txt)+"\n")
    log("report","succeeded",batch=BATCH,sha256=sha(OUT/"report.md"))


if __name__=="__main__":
    job=sys.argv[1]
    check(network_disabled()==(job!="fetch"),"network")
    check(sha(P/"SHA256SUMS")=="2415b67f22b24bee8e920d3ae5d4f93b97e7630ded2e8aa9a102d8fa0a70c4eb","S11 seal")
    check(sha(T/"SHA256SUMS")==LOCK and sha(S/"SHA256SUMS")==read(T/"input/run.json")["prior"] and
          sha(M/"SHA256SUMS")==read(S/"inputs.json")["prior"],"upstream manifest")
    check(sha(SCENE)==read(M/"M_inputs.json")["scene"] and sha(A)==read(M/"M_inputs.json")["manifest"],"inputs")
    OUT.mkdir(exist_ok=True)
    if job!="freeze":
        lock=read(REG)
        check(lock["batch"]==BATCH and sha(REG)==os.environ["PLAN_SHA"] and
              all(sha(Path(p))==digest for p,digest in lock["versions"].items()),"lock")
    with progress_run(DB,"sprint12-"+job) as log:
        log("begin","succeeded",batch=BATCH,code=sha(Path(__file__)),image=os.environ["IMAGE"],seed=SEED,
            preregistration_commit=os.environ.get("COMMIT"),preregistration_sha256=os.environ.get("PLAN_SHA"),
            cpu=1.5,memory_gib=2,offline=network_disabled())
        globals()[job](log)
        log("end","succeeded",batch=BATCH,peak_mib=resource.getrusage(resource.RUSAGE_SELF).ru_maxrss/1024)
    integrity(DB)
    seal(OUT)

