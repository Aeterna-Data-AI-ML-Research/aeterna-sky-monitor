"""WFI09-2986 gap audit. Separate metadata, bounded acquisition and offline inference."""
import os, sys, resource, shutil, sqlite3, csv, json, tarfile, io, hashlib
from collections import Counter
from contextlib import closing
from datetime import datetime
from pathlib import Path
import numpy as np
from progress import progress_run, file_sha256 as sha, network_disabled
from roman_lmc_sprint7 import rows, read, check, SEED, BATCH
import roman_lmc_sprint10 as s
from roman_lmc_sprint10 import save, fit, basis
O,T,U,W,Z=map(Path,("sprint14","out","sprint11","sprint12","sprint13"))
plan=read(T/"input/run.json")

def inventory(log):
    import roman_lmc_sprint7 as seven
    from astroquery.mast import MastMissions, conf
    from astropy.coordinates import SkyCoord
    from astropy import units as units
    seven.OUT=O
    seven.coverage(log)
    a=rows(O/"footprints.csv")
    old=set(read(T/"positions.json"))
    q={r["visit"] for r in read(Path("result/headers.json")) if r["dataset"]=="Q"}
    check(len(old)==579 and len(q)==51,"previous inventory")
    local=Counter(r["dataset"] for r in a if r["nominal"]=="True")
    unused=[r for r in a if r["nominal"]=="True" and r["visit"] not in old|q]
    print("local",local,"unused",len(unused),unused[:2],flush=True)
    conf.timeout=45
    c=plan["icrs_coords"]
    center=SkyCoord(c["ra_deg"],c["dec_deg"],unit="deg")
    mast=MastMissions(mission="roman_wfi")
    info=dict(local=dict(local),unused=unused,coord=c,radius_arcsec=1,limit=5000)
    try:
        data=mast.query_criteria(coordinates=center,radius=1*units.arcsec,dataset_category="detector",limit=5000)
        data.write(O/"mast.ecsv",format="ascii.ecsv")
        print("mast",len(data),data.colnames,flush=True)
        info.update(n=len(data),columns=data.colnames,sha256=sha(O/"mast.ecsv"))
        if len(data)>0:
            check(len(data)<5000,"truncated")
            col=mast.get_dataset_kwd()
            ids=[str(k) for k in data[col]]
            diff=[x for x in ids if x[1:20] not in old|q]
            info.update(programs=dict(Counter(x[1:6] for x in ids)),outside_prior=diff)
            print(info["programs"],len(diff),diff[:3])
    except Exception as e:
        info.update(error=str(e)[:400])
        print(info["error"])
    save(O/"inventory.json",info)
    log("coverage","succeeded",batch=BATCH,sha256=sha(O/"inventory.json"),network_error=info.get("error"))


def sky(log):
    from astropy.table import Table
    from datetime import timedelta
    data=Table.read(O/"mast.ecsv")
    info=read(T/"positions.json")
    q={r["visit"] for r in read(Path("result/headers.json")) if r["dataset"]=="Q"}
    q.update(r["visit"] for r in read(Path("sprint8/headers.json")))
    meta=read(O/"inventory.json")
    check(sha(O/"mast.ecsv")==meta["sha256"] and len(data)<meta["limit"],"MAST")
    c=plan["icrs_coords"]
    a=np.array([c["ra_deg"],c["dec_deg"]])
    scale=np.array([np.cos(np.radians(a[1])),1])*3600
    out=[]
    for entry in data:
        name=str(entry["fileSetName"])
        v=name[1:20]
        fields=str(entry["s_region"]).split()
        check(fields[:2]==["POLYGON","ICRS"],str(fields[:2]))
        xy=(np.array(fields[2:],float).reshape(-1,2)-a)*scale
        vec=np.roll(xy,-1,axis=0)-xy
        d=(vec[:,0]*xy[:,1]-vec[:,1]*xy[:,0])/np.linalg.norm(vec,axis=1)
        margin=max(min(d),min(-d))
        time=datetime.fromisoformat(str(entry["exposure_start_time"]))+timedelta(seconds=.5*float(entry["exposure_time"]))
        out.append(dict(product=name,visit=v,det=str(entry["detector"]),band=str(entry["optical_element"]),
            pid=int(entry["program"]),mid=time.isoformat(),margin=float(margin),seen=v in q or v in info,
            kind=str(entry["exposure_type"]),duration=float(entry["exposure_time"])))
    check(len(set(r["product"] for r in out))==len(out),"duplicates")
    other=[r for r in out if not r["seen"] and r["margin"]>0]
    groups=[]
    for key in sorted({(r["pid"],r["band"],r["mid"][:10]) for r in other}):
        a=[r for r in other if (r["pid"],r["band"],r["mid"][:10])==key]
        t=sorted(datetime.fromisoformat(r["mid"]).timestamp()/3600 for r in a)
        groups.append(dict(key=key,n=len(t),span=t[-1]-t[0],blocks=len(set(np.floor(2*(np.array(t)-t[0])))),
            det=sorted({r["det"] for r in a}),start=min(r["mid"] for r in a),end=max(r["mid"] for r in a)))
    print("MAST rows, matched M/Q, new",len(out),sum(r["visit"] in info for r in out),sum(r["visit"] in q for r in out),len(other))
    for g in groups:
        if g["key"][1]=="F146" or g["blocks"]>=7: print(g)
    m=[r for r in other if r["pid"]==1018]
    print("M",len(m),sorted(m,key=lambda r:r["mid"])[:2],sorted(m,key=lambda r:r["mid"])[-1:])
    save(O/"products.json",out)
    save(O/"groups.json",groups)
    log("catalog_inventory","succeeded",batch=BATCH,total=len(out),other=len(other),sha256=sha(O/"products.json"))

def history(extra=False,supplement=False):
    import roman_lmc_sprint11 as e
    lock=read(s.S8/"M_inputs.json")
    frames={}
    for r in read(e.A)["results"]:
        v=r["visit"]
        path=Path("native")/(v+".npz")
        check(sha(path)==lock["stamps"][v][1],v)
        j=r["keys"].index(e.UID)
        with np.load(path) as z:
            frames[v]=(z["dq"][j].astype(np.uint32),z["origins"][j])
    def add(v,meta,data):
        check(meta["stamp_sha256"]==hashlib.sha256(data).hexdigest() and v not in frames,v)
        with np.load(io.BytesIO(data)) as z:
            frames[v]=(z["dq"][0].astype(np.uint32),z["origins"][0])
    for root in ([U,O] if extra else [U]):
        for p in (root/"stamps").glob("*.npz"):
            add(p.stem,read(p.with_suffix(".json")),p.read_bytes())
    with tarfile.open(W/"stamps.tar") as tf:
        for f in tf.getnames():
            if f.endswith(".npz"):
                add(Path(f).stem,json.load(tf.extractfile(f[:-4]+".json")),tf.extractfile(f).read())
    info=read(T/"positions.json")
    products={a["visit"]:a for a in read(O/"products.json") if a["pid"]==1018 and a["det"]=="WFI09"}
    check(set(info)<=frames.keys()<=products.keys(),"frame list")
    times={v:datetime.fromisoformat(a["mid"]).timestamp() for v,a in products.items()}
    with np.load(s.S9/"frames.npz") as z:
        xy,dq=z["centers"][:,0],z["dq"]
    vs=[r["visit"] for r in rows(s.S9/"visits.csv")]
    if supplement:
        from roman_lmc_microstamps_science import frame_for,reference_shift
        used={r["visit"] for r in rows(O/"followup.csv") if r["valid"]=="True"}
        vs=[]; xy=[]; dq=[]
        for row in read(REG)["visits"]:
            v=row["visit"]
            if v not in used:
                continue
            with np.load(O/"stamps"/(v+".npz")) as data:
                f=dict(data)
            _,w,_=e.header_tree(header(v).read_bytes())
            loc=np.array(w.invert(*np.array([a["sky_deg"][0] for a in e.points().values()]).T,with_bounding_box=False)).T-f["origins"]
            ds=[d for j in range(1,len(loc)) if (d:=reference_shift(frame_for(f,j),loc[j])) is not None]
            check(len(ds)>=3,v)
            vs.append(v)
            xy.append(loc[0]+np.median(ds,axis=0))
            dq.append(f["dq"][0])
        xy=np.array(xy)
    record=[]
    for i,v in enumerate(vs):
        q,o=frames[v]
        check(np.array_equal(q,dq[i]),v)
        iy,ix=np.indices(q.shape)
        ky,kx=np.where(np.hypot(ix-xy[i,0],iy-xy[i,1])<=1.5)
        prior=sorted((w for w in times if 0<times[v]-times[w]<=1800),key=times.get)
        masks={}
        for w in prior:
            if w not in frames:
                continue
            d,b=frames[w]
            xx,yy=kx+int(o[0]-b[0]),ky+int(o[1]-b[1])
            if min(xx.min(),yy.min())>=0 and max(xx.max(),yy.max())<len(d):
                masks[w]=int(np.bitwise_or.reduce(d[yy,xx]))
        record.append(dict(visit=v,prior=prior,masks=masks,clean=bool(prior and len(masks)==len(prior)
                           and not any(x&34 for x in masks.values()))))
    flags=[x for r in record for x in r["masks"].values()]
    h=dict(expected_checks=sum(len(r["prior"]) for r in record),verified_checks=len(flags),
           prior_saturation_hits=sum(bool(x&2) for x in flags),prior_persistence_hits=sum(bool(x&32) for x in flags))
    print(h,"clean",sum(r["clean"] for r in record),"original subset",sum(w in info for r in record for w in r["prior"]))
    save(O/("supplement_history.json" if supplement else "history.json" if extra else "local_history.json"),dict(summary=h,records=record))
    return h,np.array([r["clean"] for r in record])

def native(log):
    import roman_lmc_sprint11 as e
    h,_=history()
    seen=set(read(T/"positions.json"))
    for f in [e.EXISTING,e.SCENE.parent/"candidate_light_curves/wfi09-fresh_2986.csv"]:
        seen.update(r["visit"] for r in rows(f))
    a=sorted([r for r in read(O/"products.json") if r["pid"]==1018 and not r["seen"]],key=lambda r:r["mid"])
    t=np.array([datetime.fromisoformat(r["mid"]).timestamp()/3600 for r in a])
    blocks=np.unique(np.floor(2*(t-t[0])))
    prior=[r["visit"] for r in a if r["visit"] in seen]
    print("earlier",prior,"n",len(a),"blocks",len(blocks),"span",np.ptp(t),"margin",min(r["margin"] for r in a))
    check(not prior and all(r["margin"]>10 and r["band"]=="F146" and r["kind"]=="WFI_IMAGE" for r in a),"overlap")
    save(O/"extra.json",a)
    log("local","succeeded",batch=BATCH,history=h,extra=len(a),blocks=len(blocks),sha256=sha(O/"extra.json"))

def header(v):
    return O/"headers"/(v+".asdf")

def headers(log):
    import roman_lmc_sprint11 as e
    from concurrent.futures import ThreadPoolExecutor
    import requests
    (O/"headers").mkdir(exist_ok=True)
    def obtain(a):
        v=a["visit"]
        errors=[]
        for domain in ["s3.us-east-1","s3"]:
            url=f"https://stpubdata.{domain}.amazonaws.com/roman/public/1018/L2/"+e.filename(v)
            try:
                with requests.Session() as session:
                    r=e.RemoteObject(session,url)
                    raw=r.read(0,131072)
                prefix,wcs,key=e.header_tree(raw)
                check(key==(v,"WFI09","F146"),v)
                header(v).write_bytes(prefix)
                return dict(visit=v,url=url,hash=sha(header(v)),etag=r.etag,bytes=r.size,
                        offset=0,length=len(raw),range_sha=hashlib.sha256(raw).hexdigest(),errors=errors)
            except Exception as exc:
                errors.append(str(exc)[:200])
        return dict(visit=v,errors=errors)
    a=read(O/"extra.json")
    first=obtain(a[0])
    print(first)
    out=[first]
    if first.get("hash"):
        with ThreadPoolExecutor(max_workers=4) as pool:
            out.extend(pool.map(obtain,a[1:]))
    save(O/"header_receipts.json",out)
    print("headers",len(out),sum("hash" in r for r in out))
    log("headers","succeeded",batch=BATCH,inventory=sha(O/"header_receipts.json"),received=sum("hash" in r for r in out))

REG=O/"registration.json"

def freeze(log):
    import roman_lmc_sprint11 as e
    from astropy.coordinates import SkyCoord
    a=read(O/"extra.json")
    receipts=read(O/"header_receipts.json")
    c=plan["icrs_coords"]
    u=SkyCoord(c["ra_deg"],c["dec_deg"],unit="deg").cartesian.xyz.value
    stars=e.points()
    paths=[header(r["visit"]) for r in a]
    bj,states=s.bjd(paths,u)
    with np.load(T/"inputs.npz") as z:
        b0=z["bj"][0]
        train=z["train"]
        coef=fit(basis(z["t"][train])[:,:3],z["y"][train])
    times=24*(bj-b0)
    pred=basis(times)[:,:3]@coef
    case=e.forecasts(times)
    visits=[]
    for i,(r,path,rec) in enumerate(zip(a,paths,receipts,strict=True)):
        v=r["visit"]
        check(rec["visit"]==v and sha(path)==rec["hash"],v)
        _,w,identity=e.header_tree(path.read_bytes())
        xy=np.asarray(w.invert(*np.array([p["sky_deg"][0] for p in stars.values()]).T,with_bounding_box=False)).T
        origins=np.rint(xy).astype(int)-25
        check(identity==(v,"WFI09","F146") and origins.min()>=0 and origins.max()+51<=4088,v)
        visits.append(dict(visit=v,origins=origins,product=e.filename(v),header_sha256=sha(path),
             t_hr=times[i],bjd_tdb=bj[i],ephemeris=states[i],sine_pp=pred[i],contact_pp=case["contact"][i],
             wave3_pp=case["wave3"][i]))
    ids={j["visit"] for j in visits}
    check(len(ids)==69 and ids.isdisjoint(read(T/"positions.json")),"leak")
    blocks=np.unique(np.floor(2*(times-times.min())))
    check(len(blocks)>=8,"power")
    save(REG,dict(candidate_id=plan["candidate_id"],batch=BATCH,image=os.environ["IMAGE"],seed=SEED,
        icrs=c,origin_bjd_tdb=b0,stars=list(stars),visits=visits,discovery=plan["discovery"],
        prior=sha(T/"SHA256SUMS"),catalog=sha(O/"mast.ecsv"),code=sha(Path(__file__)),
        pipeline=sha(Path(e.__file__)),blocks=len(blocks),coef=coef,
        scope="Supplemental PID 1018. Interleaved same epoch. Excluded from original M split. No retrospective promotion.",
        extraction="Sprint 11 fixed 3 px PSF neighbor subtraction. Use all seven original reference stars. Require 5 valid, zero core flags, finite positive errors. Raw primary, gain sensitivity.",
        decision="Predict M0 4.2 h sine and frozen 8.4 h contact at BJD_TDB. No phase or scale tuning. Require both temporal halves positive, lower RMS than zero, signed projection 30 min block test with two trials, adjusted p < .01, >=8 active blocks. Three-harmonic waveform descriptive only. No phase selection. Check same predictions on references.",
        hygiene="Add all detector predecessors within 30 min at fixed pixels regardless of photometric usability. Apply v2026.2.3 unchanged."))
    print("frozen",len(ids),len(blocks),sha(REG),Counter(states))
    log("freeze","succeeded",batch=BATCH,plan=sha(REG),n=len(ids),blocks=len(blocks))

COMMIT="438c44bed88df0c0557f9fe25c50e56f7988e67b"
def locked():
    import roman_lmc_sprint11 as e
    check(sha(REG)=="9ad8c3b4c322fed332b82b138e11700584f34c02f93d21d254ac6f08074b4c07","freeze")
    check(sha(Path(e.__file__))==read(REG)["pipeline"],"extraction change")
    e.OUT,e.REG,e.header=O,REG,header
    return e

def fetch(log):
    e=locked()
    log("commit","succeeded",batch=BATCH,commit=COMMIT,file_sha=sha(REG))
    e.fetch(log)

def sweep(log):
    from photutils.psf import ImagePSF
    from roman_lmc_offline_colors import profile
    from roman_visit_precision import aperture_weights
    with np.load(s.S9/"frames.npz") as f:
        ims,err,dq,c,rate,psfs=[f[k] for k in ("data","err","dq","centers","rate","psfs")]
    with np.load(T/"inputs.npz") as z:
        t,train=z["t"],z["train"]
    radii=[2.5,3.,3.5]
    out=np.full((len(t),2,3,3),np.nan)
    for j,p in enumerate(psfs):
        m=ImagePSF(p,oversampling=4)
        for i,(im,e,q,loc) in enumerate(zip(ims,err,dq,c,strict=True)):
            mask=(q!=0)|~np.isfinite(im+e)|(e<=0)
            for k,r in enumerate(radii):
                a=aperture_weights((im,e,q,mask,0.),loc[0],r,allow_masked_wings=True)
                if a is None:
                    continue
                box,x,y,area,w,_=a
                good=~mask[box]
                scene=np.stack([profile(m,x,y,b)[good] for b in loc[:4]],axis=1)
                sky=np.column_stack([np.ones(good.sum()),(x[good]-loc[0,0])/10,(y[good]-loc[0,1])/10])
                design=np.column_stack([scene,sky])
                sig=e[box][good].astype(float)
                pix=im[box][good].astype(float)
                pars=(np.linalg.pinv(design/sig[:,None])/sig)@pix
                isolated=pix-design[:,1:]@pars[1:]
                ww=w[good]
                flux=(ww@(pix-scene[:,1:]@pars[1:4]))/(ww@scene[:,0])
                if j==0 and k==1:
                    check(np.isclose(flux,rate[i],rtol=1e-5,atol=1e-6),"aperture mismatch")
                # Linearized center of the variable signal using only aperture support.
                grad=np.stack([((profile(m,x,y,loc[0]+d)-profile(m,x,y,loc[0]-d))/.04)[good]
                               for d in np.eye(2)*.02],axis=1)
                root=np.sqrt(area[good])/sig
                mom=fit(np.column_stack([scene[:,0],grad])*root[:,None],isolated*root)
                out[i,j,k]=[flux,*mom[1:]]
    good=np.isfinite(out).all(axis=(1,2,3))
    check(good.sum()>=.9*len(t),"radius coverage")
    summary=[]
    for j in range(2):
        a=[]
        for k,r in enumerate(radii):
            raw=out[good,j,k]
            co=fit(basis(t[good]),raw)[1:3]
            position=co[:,0]@co[:,1:]/(co[:,0]@co[:,0])
            a.append(dict(radius=r,amplitude_pp=100*np.linalg.norm(co[:,0])/np.median(raw[train[good],0]),
                        linearized_dx_dy=position))
        amps=[x["amplitude_pp"] for x in a]
        summary.append(dict(psf=j+1,checks=a,n=int(good.sum()),range_pct=100*np.ptp(amps)/amps[1]))
    print("radii",summary)
    np.savez_compressed(O/"aperture.npz",rates_and_moments=out,common=good,t=t)
    save(O/"sweep.json",summary)
    log("radii","succeeded",batch=BATCH,sha256=sha(O/"sweep.json"))

def test(log):
    from roman_block_null import block_sign_test
    e=locked()
    reg=read(REG)
    check(not read(O/"fetch.json")["missing"],"missing data")
    v=reg["visits"]
    a,ae,b,be,n,flags,ok=e.extract(reg,log)
    tm=np.array([r["t_hr"] for r in v])
    t=tm[ok]
    print("valid",len(t),Counter(flags),Counter(n))
    check(len(t)>3,"insufficient clean support")
    pred={k:np.array([r[k+"_pp"] for r in v]) for k in ("sine","contact","wave3")}
    def score(y,template,mask):
        u=tm[mask]
        p=template[mask]
        f=y[mask]
        def scale(j):
            x=p[j]-p[j].mean()
            return x@(f[j]-f[j].mean())/(x@x)
        halves=[scale(j) for j in np.array_split(np.arange(len(f)),2)]
        null=block_sign_test(u,(p-p.mean())*(f-f.mean()),modes=2,seed=SEED)
        rms=lambda x:np.sqrt(np.mean(x*x))
        return dict(n=len(u),scale=scale(slice(None)),halves=halves,test=null,rms=rms(f-p),zero=rms(f),
            passed=bool(null["outcome"]=="PASS" and min(halves)>0 and rms(f-p)<rms(f)))
    out={}
    for name,y in [("raw",a),("gain",b)]:
        out[name]={k:score(y,p,ok) for k,p in pred.items() if k!="wave3"}
        out[name]["wave3_rms"]=np.sqrt(np.mean((y[ok]-pred["wave3"][ok])**2))
    with np.load(O/"rates.npz") as f:
        rates=f["rates"][:,:,0]
    with np.load(s.S8/"M_measurements.npz") as f:
        m0=f["rates"][np.array([r["arm"]=="0" for r in rows(s.S8/"M_native.csv")]),:,0]
    out["controls"]={}
    for j,name in enumerate(reg["stars"][1:],1):
        y=100*(rates[:,j]-np.nanmean(m0[:,j]))/np.nanmedian(m0[:,j])
        out["controls"][name]={k:score(y,p,ok&np.isfinite(y)) for k,p in pred.items() if k!="wave3"}
    out["control_hits"]=sum(any(x["passed"] for x in d.values()) for d in out["controls"].values())
    print(out["raw"],"control hits",out["control_hits"])
    out.update(valid=int(ok.sum()),n=len(v),blocks=out["raw"]["sine"]["test"]["occupied_blocks"])
    save(O/"supplement.json",out)
    with (O/"followup.csv").open("w") as fh:
        writer=csv.writer(fh)
        writer.writerow("visit bjd_tdb nref dq valid raw_pp raw_se_pp gain_pp gain_se_pp sine_pp contact_pp wave3_pp".split())
        for i,r in enumerate(v):
            writer.writerow([r["visit"],r["bjd_tdb"],n[i],flags[i],ok[i],
                         *([x[i] for x in (a,ae,b,be)] if ok[i] else [None]*4),*[p[i] for p in pred.values()]])
    log("supplement","succeeded",batch=BATCH,sha256=sha(O/"supplement.json"))
    h,clean=history(True)
    with np.load(T/"inputs.npz") as f:
        z=dict(f)
    z["clean"]=clean
    shutil.copy(T/"epochs.npz",O/"epochs.npz")
    s.OUT=O
    with np.load(O/"epochs.npz") as f:
        gp=s.gp_evidence(z,f["periods"])
    save(O/"gp_stage.json",gp)
    ch=read(O/"gp.json")["clean_history"]
    print(ch)
    log("history","succeeded",batch=BATCH,sha256=sha(O/"history.json"),gp=sha(O/"gp.json"))
    sweep(log)

def posterior(log,refine,mode='primary'):
    """Continuous-frequency importance integration. Independent noise parameters by detector."""
    from scipy.special import softmax,logsumexp
    from scipy.linalg import solve_triangular
    rng=np.random.default_rng(SEED+int(refine))
    with np.load(T/"inputs.npz") as z, np.load(T/"epochs.npz") as q:
        tq=q["tq"]
        mask=z["strict"] if mode=="strict_mask" else np.ones(len(z["t"]),bool)
        mt=z["t"][mask]
        t=np.r_[mt,tq]
        y=np.r_[z["adj" if mode=="subpixel_corrected" else "y"][mask],q["yq"]]
        det=np.r_[np.repeat("WFI09",len(mt)),q["det"]]
        err=np.r_[np.zeros(len(mt)),q["eq"]]
        group=np.r_[np.zeros(len(mt),int),1+np.cumsum(np.r_[False,np.diff(tq)>2])]
        centers=1/q["periods"]
    initial=read(O/"gp.json")["solutions"][mode]
    grid=np.array(initial["grid"])
    near=(grid[:,1]>=2.1)&(grid[:,1]<=8.4)
    models=sorted(set(det))
    # Preserve the old noise grid as a prior. Only the proposal uses the pilot likelihood.
    pilot=logsumexp(np.array(initial["loglikelihood"]),axis=1)
    df=np.diff(centers).mean()
    anchors=np.eye(group.max()+1)[group]
    p=anchors.shape[1]+4
    def integrate(exclude):
        n=6144 if refine else 4096
        bins=np.repeat(np.arange(len(centers)),n)
        size=len(bins)
        from scipy.stats import truncnorm
        proposal=truncnorm(-20,20,scale=.025)
        off=np.where(rng.random(size)<.8,proposal.rvs(size=size,random_state=rng),rng.uniform(-.5,.5,size))
        if not refine:
            off=rng.uniform(-.5,.5,size)
        f=centers[bins]+df*off
        anchor=np.column_stack([anchors,basis(t)[:,1:]])
        residual=y-anchor@fit(anchor,y)
        # Accumulate sufficient statistics (X,y)' K^-1 (X,y) one detector at a time.
        g=np.zeros((size,p+1,p+1))
        lp=-np.log(.2+.8*proposal.pdf(off)) if refine else np.zeros(size)
        picks={}
        eligible=np.flatnonzero(~near if exclude else np.ones(len(grid),bool))
        for name in models:
            sel=det==name
            u=t[sel]
            delta=np.abs(u[:,None]-u)
            pr=np.ones(len(eligible))/len(eligible)
            if name=="WFI09":
                weight=.9 if refine else .8
                pr=weight*softmax(pilot[eligible])+(1-weight)*pr
            elif refine:
                # Nonzero uniform mixture keeps full prior support.
                ll=[]
                for amp,rho,white in grid[eligible]:
                    z=np.sqrt(3)*delta/rho
                    L=np.linalg.cholesky(amp**2*(1+z)*np.exp(-z)+np.diag(white**2+err[sel]**2))
                    ll.append(-np.log(L.diagonal()).sum()-.5*np.sum(np.linalg.solve(L,residual[sel])**2))
                pr=.75*softmax(ll)+.25*pr
            k=rng.choice(len(pr),size,p=pr)
            lp-=np.log(len(pr)*pr[k])
            picks[name]=eligible[k]
            for idx in eligible:
                use=np.flatnonzero(picks[name]==idx)
                if not len(use):
                    continue
                amp,rho,white=grid[idx]
                z=np.sqrt(3)*delta/rho
                L=np.linalg.cholesky(amp**2*(1+z)*np.exp(-z)+np.diag(white**2+err[sel]**2))
                lp[use]-=np.log(L.diagonal()).sum()
                for j in range(0,len(use),384):
                    take=use[j:j+384]
                    x=np.empty((len(u),len(take),p+1))
                    x[:,:,:p-4]=anchors[sel,None,:]
                    a=2*np.pi*u[:,None]*f[take]
                    x[:,:,p-4:p]=np.stack([np.cos(a),np.sin(a),np.cos(2*a),np.sin(2*a)],axis=2)
                    x[:,:,p]=y[sel,None]
                    h=solve_triangular(L,x.reshape(len(u),-1),lower=True).reshape(x.shape).transpose(1,0,2)
                    g[take]+=h.transpose(0,2,1)@h
        normal=g[:,:p,:p]
        cov=np.linalg.inv(normal)
        v=g[:,:p,p]
        beta=(cov@v[:,:,None])[:,:,0]
        lp-=.5*(np.linalg.slogdet(normal)[1]+g[:,p,p]-(v*beta).sum(1))
        w=softmax(lp)
        prob=np.bincount(bins,weights=w)
        subs=np.array([np.bincount(bins[i::4],weights=softmax(lp[i::4])) for i in range(4)])
        def quant(x):
            j=np.argsort(x)
            return x[j[np.searchsorted(np.cumsum(w[j]),[.16,.5,.84])]]
        noise={}
        for name,j in picks.items():
            noise[name]=dict(n=int(sum(det==name)),intervals=[quant(col) for col in grid[j].T],
                             near_probability=w@near[j])
        result=dict(aliases=prob,ess=1/(w@w),noise=noise,replicate_weights=subs,period_hr=quant(1/f))
        draws=rng.choice(size,32768,p=w)
        m=slice(p-4,p-2)
        xy=beta[draws,m]+(np.linalg.cholesky(cov[draws,m,m])@rng.normal(size=(len(draws),2,1)))[:,:,0]
        ph=np.arctan2(xy[:,1],xy[:,0])/(2*np.pi)
        # Evaluate phase relative to the fitted maximum. Wrap after joint propagation.
        def circ(x):
            mean=np.angle(np.exp(2j*np.pi*x).mean())/(2*np.pi)
            offset=(x-mean+.5)%1-.5
            return dict(center=mean,sigma=offset.std(),offset_quantiles=np.quantile(offset,[.16,.5,.84]))
        result["phase"]=[]
        for epoch in [tq.min(),tq.mean(),0.,t.max()]:
            a=epoch*f[draws]-ph
            result["phase"].append(dict(hour=epoch,posterior=circ(a),
                uniform_half_exposure_stress=circ(a+f[draws]*rng.uniform(-35,35,len(a))/3600)))
        np.savez_compressed(O/(mode+"_"+("refined_" if refine else "")+("excluded.npz" if exclude else "continuous.npz")),
                           log_weight=lp,frequency=f,indices=np.stack(list(picks.values())),phase=ph,draws=draws)
        print("excluded",exclude,"ESS",result["ess"],"aliases",prob,"P",result["period_hr"],"phase",result["phase"][0])
        return result
    output=dict(mode=mode,method="Continuous uniform frequency within each of 11 equal bins. Flat linear prior, two harmonics and Q window offsets. Independent detector Matern 3/2 scales with uniform grid mass. Conditional on a common waveform. Timing stress uniform +/-35 s, not an ephemeris error estimate.",
        frequencies=centers,detectors=models,grid=grid,columns=["sigma_GP_pp","rho_hr","sigma_white_pp"],
        primary=integrate(False),excluded=integrate(True) if mode=="primary" else None)
    name=mode if mode!="primary" else ("refined" if refine else "posterior")
    save(O/(name+".json"),output)
    log(name,"succeeded",batch=BATCH,sha256=sha(O/(name+".json")))

def phase(log):
    posterior(log,False)

def refined(log):
    posterior(log,True)
def sensitivities(log):
    for mode in ["strict_mask","subpixel_corrected"]:
        posterior(log,True,mode)

def reference_pool():
    import roman_lmc_sprint11 as e
    from scipy.spatial import cKDTree
    with np.load(e.SCENE) as z:
        sky=z["sky"].T
        dx=(sky-sky[2986])*[np.cos(np.deg2rad(sky[2986,1]))*3600/.11,3600/.11]
        rad=np.linalg.norm(dx,axis=1)
        refs=np.flatnonzero((rad>10)&(rad<29)&(cKDTree(dx).query(dx,k=2)[0][:,1]>=4)&~z["saturated"].astype(bool))
    def centroid(im,err,q,c):
        x,y=np.rint(c).astype(int)
        if x<5 or y<5 or x+5>=im.shape[1] or y+5>=im.shape[0]:
            return None
        b=np.s_[y-5:y+6,x-5:x+6]
        yy,xx=np.indices((11,11))
        xy=np.stack([xx+x-5,yy+y-5],axis=-1)
        ok=(q[b]==0)&np.isfinite(im[b]+err[b])&(err[b]>0)
        r=np.linalg.norm(xy-c,axis=2)
        bg=ok&(r>3.5)&(r<5.5)
        if not ok[r<1.6].all() or bg.sum()<15:
            return None
        flux=im[b]-np.median(im[b][bg])
        pos=c
        for _ in range(4):
            d=np.linalg.norm(xy-pos,axis=2)
            a=ok&(d<3.)
            weights=flux[a]*np.exp(-.5*(d[a]/1.25)**2)
            if not weights.sum()>8*np.linalg.norm(err[b][a]):
                return None
            pos=weights@xy[a]/weights.sum()
        if np.linalg.norm(pos-c)<1:
            return pos
    def register(im,err,q,loc):
        delta={}
        for i,c in zip(refs,loc,strict=True):
            pos=centroid(im,err,q,c)
            if pos is not None:
                delta[int(i)]=pos-c
        if len(delta)<4:
            return None
        off=np.array(list(delta.values()))
        ids=np.array(list(delta))
        j=np.linalg.norm(off-np.median(off,axis=0),axis=1)<.5
        if sum(j)<4:
            return None
        return {int(i):d for i,d in zip(ids[j],off[j])}
    return sky,refs,register

def dither(log):
    import roman_lmc_sprint11 as e
    sky,refs,register=reference_pool()
    scene=read(T/"scene.json")
    phot=rows(s.S8/"photometry.csv")
    output={}
    wfi=[]
    with tarfile.open(s.S8/"native_Q.tar") as tar:
        for band,prior in scene.items():
            ids=prior["xy_ids"]
            frames=[]
            lost=[]
            for r in phot:
                if r["band"]!=band or not r["flux3_uJy"]:
                    continue
                v=r["visit"]
                def data(path):
                    return (s.S7/path).read_bytes() if band=="F146" else tar.extractfile(path).read()
                _,w,key=e.header_tree(data("headers/"+v+".asdf"))
                check(key==(v,r["detector"],band),v)
                with np.load(io.BytesIO(data("stamps/"+v+".npz"))) as z:
                    im,err,q,o=[z[k] for k in ("data","err","dq","origin")]
                full=np.array(w.invert(*sky.T,with_bounding_box=False)).T-o+[float(r["dx"]),float(r["dy"])]
                off=register(im,err,q,full[refs])
                if off is None:
                    lost.append(v)
                    continue
                ref=list(off)
                lever=full[ref]-full[2986]
                D=np.tile(np.eye(2),(len(ref),1))
                D=np.column_stack([D,(lever[:,::-1]*[-1,1]).ravel()])
                coef=fit(D,np.array(list(off.values())).ravel())
                loc=full[ids]+coef[:2]+coef[2]*(full[ids]-full[2986])[:,::-1]*[-1,1]
                yy,xx=np.indices(im.shape)
                x,y=xx-loc[0,0],yy-loc[0,1]
                good=(q==0)&np.isfinite(im+err)&(err>0)&(np.hypot(x,y)<11)
                x,y=x[good],y[good]
                def profile(c):
                    return np.interp(np.hypot(x-c[0],y-c[1]),prior["knots"],np.maximum(prior["psf"],0),right=0)
                sources=np.stack([profile(d) for d in loc-loc[0]],axis=1)
                scale=float(r["factor_uJy"])/float(r["ensemble"])
                sig=err[good].astype(float)*scale
                sky_terms=np.column_stack([np.ones(len(x)),x,y])
                deriv=np.stack([(profile(d)-profile(-d))/.04 for d in np.eye(2)*.02],axis=1)
                local=np.column_stack([sources[:,0],deriv,sky_terms])/sig[:,None]
                common=sources[:,1:]/sig[:,None]
                obs=im[good].astype(float)*scale/sig
                inv=np.linalg.pinv(local)
                a=common-local@(inv@common)
                star_offsets={i:full[i]+off[i]-loc[0] for i in ref}
                frames.append((a.T@a,a.T@(obs-local@(inv@obs)),inv@obs,inv@common,v,r["detector"],coef,star_offsets))
            check(len(frames)>5,band)
            M=sum(r[0] for r in frames)
            check(np.linalg.matrix_rank(M)==len(ids)-1,band+" neighbor rank")
            neighbors=np.linalg.solve(M,sum(r[1] for r in frames))
            params=np.array([r[2]-r[3]@neighbors for r in frames])
            flux=params[:,0]
            level=np.median(flux)
            j=dict(accepted=len(frames),excluded=lost,ids=ids,common_uJy=neighbors,median_uJy=level,
                ab=23.9-2.5*np.log10(level),mad_uJy=1.4826*np.median(abs(flux-level)),
                visits=[dict(visit=r[4],detector=r[5],shift_rotation=r[6],flux_moments_sky=p,nref=len(r[7])) for r,p in zip(frames,params)])
            output[band]=j
            print(band,len(frames),len(lost),j["ab"],"neighbors",neighbors)
            if band=="F146":
                wfi=[(r[4],p[:3],r[7]) for r,p in zip(frames,params) if r[5]=="WFI08"]
    save(O/"joint.json",output)
    save(O/"tie_inputs.json",wfi)
    log("joint","succeeded",batch=BATCH,sha256=sha(O/"joint.json"))

def tie(log):
    import roman_lmc_sprint11 as e
    sky,refs,register=reference_pool()
    from roman_lmc_microstamps_science import frame_for,reference_shift
    from roman_verification import dia
    reg=read(REG)
    usable={r["visit"] for r in rows(O/"followup.csv") if r["valid"]=="True"}
    points=e.points()
    m=[]
    for r in reg["visits"]:
        v=r["visit"]
        if v not in usable:
            continue
        _,w,_=e.header_tree(header(v).read_bytes())
        with np.load(O/"stamps"/(v+".npz")) as z:
            f=dict(z)
        xy=np.array(w.invert(*np.array([a["sky_deg"][0] for a in points.values()]).T,with_bounding_box=False)).T-f["origins"]
        shift=np.median([d for k in range(1,len(xy)) if (d:=reference_shift(frame_for(f,k),xy[k])) is not None],axis=0)
        loc=np.array(w.invert(*sky[refs].T,with_bounding_box=False)).T-f["origins"][0]+shift
        d=register(*frame_for(f,0)[:3],loc)
        if d:
            m.append({i:c+d[i]-xy[0]-shift for i,c in zip(refs,loc) if i in d})
    wfi=read(O/"tie_inputs.json")
    a=[{int(k):p for k,p in r[2].items()} for r in wfi]
    def common(seq):
        return {i:np.median([row[i] for row in seq if i in row],axis=0)
                for i in refs if sum(i in row for row in seq)>=len(seq)/2}
    A,B=common(a),common(m)
    ids=sorted(A.keys()&B.keys())
    print("registration",len(a),len(m),ids)
    result=dict(n08=len(a),n09=len(m),refs=ids)
    if len(ids)>=5:
        X=np.array([[*A[i],1.] for i in ids])
        Y=np.array([B[i] for i in ids])
        mat=fit(X,Y)
        omissions=np.array([fit(np.delete(X,j,0),np.delete(Y,j,0)) for j in range(len(X))])
        errors=np.einsum("ij,ijk->ik",X,omissions)-Y
        visits=[r["visit"] for r in rows(s.S7/"Q_series.csv") if r["valid"]=="True" and float(r["radius"])==3]
        with np.load(T/"epochs.npz") as z:
            byid=dict(zip(visits,z["tq"],strict=True))
        t=np.array([byid[r[0]] for r in wfi])
        obs=np.array([r[1] for r in wfi])
        t0=t.min()
        blocks=np.floor(2*(t-t0))
        group=(t-t0>4).astype(int)
        def center(keep):
            x=np.column_stack([np.eye(2)[group[keep]],basis(t[keep])[:,1:3]])
            x=x[:,np.any(x!=0,axis=0)]
            co=fit(x,obs[keep])[-2:]
            return co[:,0]@co[:,1:]/(co[:,0]@co[:,0])
        q=center(t==t)
        delta=q-obs[:,1:].sum(0)/obs[:,0].sum()
        omitted=np.array([center(blocks!=j) for j in np.unique(blocks)])
        var=s.jack(omitted)
        with np.load(s.S9/"projection.npz") as z:
            r=z["rates"][:,0,:]
            static=r[:,5:7].sum(0)/r[:,0].sum()
        row=next(a for a in rows(Z/"localization.csv") if a["split"]=="combined" and a["period_h"]=="4.2" and a["psf"]=="1")
        dx,dy,sx,sy,c=[float(row[k]) for k in ["dx","dy","se_x","se_y","cov_xy"]]
        offset=np.r_[q,1]@mat-static-[dx,dy]
        regcov=s.jack(np.r_[q,1]@omissions)
        cov=mat[:2].T@var@mat[:2]+regcov+[[sx*sx,c],[c,sy*sy]]
        nbr=read(T/"input/stage_3_localization.json")["per_detector_dia"][0]["neighbor_projections"]
        def audit(pos,cv,rot):
            proj=[]
            for r in nbr:
                u,v=np.array([r["dx_px"],r["dy_px"]])@rot
                proj.append(dict(neighbor_id=r["neighbor_id"],dx_px=u,dy_px=v))
            d=dict(dx_px=pos[0],dy_px=pos[1],sigma_x_px=np.sqrt(cv[0,0]),sigma_y_px=np.sqrt(cv[1,1]),
                   cov_xy_px2=cv[0,1],neighbor_projections=proj)
            dia(d,True)
            return d
        result.update(matrix=mat,leave_one_out=errors,registration_covariance=regcov,
            registration_rms_px=np.sqrt(np.mean(np.sum(errors**2,axis=1))),
            q_variable=q,q_deletions=omitted,blocks=len(omitted),m_static=static,
            wfi08=audit(delta,var,np.linalg.inv(mat[:2])),tie=audit(offset,cov,np.eye(2)),
            limitation="Linearized Q centroid with short phase arcs. Fixed common neighbor solution in deletion trials. Approximate WFI09 static anchor from original scene. Diagnostic only.")
        print("tie",offset,cov,result["registration_rms_px"],"deletion",omitted,"flags",result["tie"]["points_toward_bright_neighbor"])
    save(O/"registration_check.json",result)
    log("tie","succeeded",batch=BATCH,sha256=sha(O/"registration_check.json"))

def checks(log):
    h,clean=history(True,True)
    x=read(O/"supplement.json")
    check(clean.sum()==x["valid"],"Incomplete supplemental predecessors. Review before grading.")
    log("supplemental_history","succeeded",batch=BATCH,sha256=sha(O/"supplement_history.json"))
    for folder in (s.S7,s.S8,s.S9,T,U,W,Z,O):
        s.ledger(folder/"progress.sqlite3") if folder!=O else None
    print("verified",h)

PRIOR=Path("20261219T092152Z-2986-regrade")

def grade(log):
    import roman_verification as v
    locked()
    check(sha(PRIOR/"SHA256SUMS")=="c75344e1748766193c203c3e6187dd70c6c790c2bd503a666d8d82ad507853cb","regrade")
    for folder in [PRIOR,PRIOR/"input",PRIOR/"verified"]:
        s.ledger(folder/"progress.sqlite3")
    for file in ["src/roman_verification.py","src/roman_lmc_sprint10.py","src/roman_lmc_sprint11.py",
                 "docs/protocols/gate_schema.json","src/roman_block_null.py"]:
        shutil.copy(file,O/Path(file).name)
    s.OUT=O
    s.INP=O/"input"
    s.INP.mkdir()
    p=read(PRIOR/"input/run.json")
    reg=read(REG)
    check(p["discovery"]==reg["discovery"] and p["holdout"]==plan["holdout"],"split")
    new=read(O/"supplement.json")
    raw=new["raw"]
    trial=raw["sine"]
    two=raw["contact"]
    root=read(O/"refined.json")
    gp=root["primary"]
    other=root["excluded"]
    strict=read(O/"strict_mask.json")["primary"]
    adj=read(O/"subpixel_corrected.json")["primary"]
    h=read(O/"history.json")
    check(all(r["clean"] for r in h["records"]),"history differs")
    a=read(O/"gp.json")["clean_history"]
    posterior=[gp,other,strict,adj]
    check(all(r["ess"]>0 and len(r["aliases"])==11 for r in posterior),"weights")
    p.update(run_id=BATCH,followup14=dict(registration_commit=COMMIT,file_sha256=sha(REG),
        holdout=[r["visit"] for r in reg["visits"]],valid=new["valid"],supplement=sha(O/"supplement.json"),
        prior_sha=sha(PRIOR/"verified/gate_receipt.json"),scope=reg["scope"]))
    save(s.INP/"run.json",p)
    roots=[s.S7,s.S8,s.S9,T,U,W,Z,PRIOR]
    files=sum(len((f/"SHA256SUMS").read_text().splitlines()) for f in roots+[O])
    log("inputs","succeeded",batch=BATCH,seals={str(f):sha(f/"SHA256SUMS") for f in roots},files=files)
    with closing(sqlite3.connect(O/"progress.sqlite3")) as c:
        peak=max(json.loads(r[0])["peak_mib"] for r in c.execute("SELECT details FROM events WHERE stage='end'"))
    def item(i):
        fields=read(PRIOR/"input"/(v.STAGES[i]+".json"))
        fields.pop("sqlite_run_id")
        return fields
    stages=[item(i) for i in range(7)]
    stages[0].update(archived_files_verified=files,peak_memory_mib=max(peak,s.peak()),
        reason=f"Original 208/194 timing split was retrospective. Local commit {COMMIT[:7]} froze {new['n']} supplemental visits before pixel access. These visits are interleaved in the same epoch.")
    x=stages[1]
    prior=x["persistence_history"]
    prior.update(h["summary"])
    ch=a["signed"]
    full,clean=a["amplitudes_pp"]
    pairs=[dict(period_hr=1/f,alias_index_k=i-5,primary_weight=gp["aliases"][i],clean_history_weight=gp["aliases"][i],
                strict_mask_weight=strict["aliases"][i],subpixel_corrected_weight=adj["aliases"][i],
                sensitivity_weight=other["aliases"][i]) for i,f in enumerate(root["frequencies"])]
    # The clean-history selection is identical to primary for every visit.
    prior["clean_history_checks"]=[dict(cohort=1,training_visits=a["clean_train"],holdout_visits=a["clean_holdout"],
        full_amplitude_pp=full,clean_amplitude_pp=clean,block_test=ch["test"],
        alias_weights=[dict(period_hr=r["period_hr"],full_weight=r["primary_weight"],clean_weight=r["clean_history_weight"]) for r in pairs])]
    add=read(O/"supplement_history.json")["summary"]
    x.update(status="PASS",reason=f"{prior['verified_checks']}/{prior['expected_checks']} fixed-pixel checks clean for the original 402. All {a['clean_holdout']} held-out visits retained. Unchanged amplitude and alias weights. Raw aperture retained. No shared comparison peaks. Separately {add['verified_checks']}/{add['expected_checks']} clean in the supplemental test.")
    stages[2]["reason"]=(f"Original 208/194 retrospective. Supplemental {new['valid']}/{new['n']} usable in {new['blocks']} half-hour blocks. "
        f"4.2 h sine and 8.4 h contact adjusted p {trial['test']['adjusted_p']:.6g} and {two['test']['adjusted_p']:.6g}. "
        f"RMS in pp against zero {trial['zero']:.3f}, sine {trial['rms']:.3f}, contact {two['rms']:.3f}, descriptive three-harmonic 4.2 h {raw['wave3_rms']:.3f}. "
        f"{new['control_hits']}/7 reference alerts. Same epoch. No independent full-cycle confirmation or matched positive-control replay.")
    loc=read(O/"registration_check.json")
    sweep_data=read(O/"sweep.json")
    delta=np.linalg.norm(np.array(loc["q_deletions"])-loc["q_variable"],axis=1).max()
    st=stages[3]
    st["per_detector_dia"].append(dict(loc["wfi08"],detector="WFI08",artificial_source_max_bias_px=None,jackknife_stable=False))
    st["cross_detector_dia_to_dia"]=dict(loc["tie"],from_detector="WFI08",to_detector="WFI09",reference_stars=len(loc["refs"]))
    st["aperture_sweep_amplitude_range_pct"]=[r["amplitude_pp"] for r in sweep_data[0]["checks"][::2]]
    st["reason"]=st["reason"].split("Incomplete aperture")[0]+(
        f"Relative amplitude ranges {sweep_data[0]['range_pct']:.2f}% and {sweep_data[1]['range_pct']:.2f}% over 2.5–3.5 px. "
        f"Approximate tie from {len(loc['refs'])} references gives {loc['tie']['offset_px']:.3f} px. WFI08 block deletion moves the variable centroid by up to {delta:.3f} px. Independent bias calibration still open.")
    mid=gp["period_hr"]
    noise=gp["noise"]
    degenerate=any(r["near_probability"]>.5 for r in noise.values())
    st=stages[4]
    st.update(status="PASS" if not degenerate else "WARN",alias_hypotheses=pairs,gp_timescale_degenerate_with_period=degenerate,
        gp_hyperparameters_by_detector=[dict(detector=k,sigma_gp=r["intervals"][0][1],rho_gp_hr=r["intervals"][1][1],
            sigma_white=r["intervals"][2][1]) for k,r in noise.items()],
        reason=f"402 M and 46 Q visits. Continuous frequency and per-detector Matérn noise give {mid[1]:.5f} h ({mid[0]:.5f}–{mid[2]:.5f} h central 68%). Earliest wrapped phase SD {gp['phase'][0]['posterior']['sigma']:.4f} cycles conditional on a common waveform. "
            f"Only the 4.2 h bin reaches 10% in any solution. Sparse noise scales depend on priors. S12 odd-term p={read(W/'comparison.json')['raw']['gls']['p_odd_conditional']:.4f}. Equal-depth binary remains possible.")
    check([r["alias_index_k"] for r in pairs if max(v for k,v in r.items() if k.endswith("_weight"))>=.1]==[0],"alias disclosure")
    joint=read(O/"joint.json")
    phot=stages[5]
    deltas={a["filter"]:joint[a["filter"]]["ab"]-a["ab_mag"] for a in phot["filter_measurements"]}
    worst=max(deltas,key=lambda k:abs(deltas[k]))
    phot["reason"]=(f"Eight aperture bands retained. Joint field-PSF check across {sum(r['accepted'] for r in joint.values())} dithers with fixed WFI09 geometry, shared neighbors and individual target fluxes differs by {deltas[worst]:+.3f} mag in {worst}. "
        "Calibration and crowding sensitivity unresolved. No secure subtype.")
    stages[6]["reason"]=stages[6]["reason"].replace("25 fresh searches","25 sealed searches from "+PRIOR.name)
    for i,fields in enumerate(stages):
        if not s.stage(i,fields,log):
            break
    s.seal(s.INP)
    data=v.verify(s.INP,O/"verified")
    check(data["run_id"]==BATCH and data["policy_revision"]=="2026.2.3","receipt")
    log("verified","succeeded",batch=BATCH,sha256=sha(O/"verified/gate_receipt.json"))
    docs=read(O/"verified/gate_receipt.json")
    lines=["# Sprint 14 · WFI09-2986","",BATCH+" · v2026.2.3 · "+docs["stage_7_decision"]["tier"],"",
           "| Gate | Result | Evidence |","|---|---|---|"]
    for i,key in enumerate(v.STAGES):
        a=docs[key]
        lines.append(f"| {i} · {key[8:].replace('_',' ')} | {a['status']} | {a.get('reason','')} |")
    lines.extend(["","## Coverage and reproducibility","",
        f"The archive query returned {len(read(O/'products.json')):,} detector records. The {new['n']} extra PID 1018 visits were outside the original Dataset M list. They span the same November 29–30 epoch. No fresh single F146 campaign with adequate contiguous coverage was identified. Supplemental range requests totaled {read(O/'fetch.json')['requested']:,} bytes excluding the separate header screen.",
        "",f"The follow-up used commit {COMMIT} and two frozen predictions. The half-hour block test used 16,384 sign draws with two trials. Its conditional significance does not establish independence across observing epochs. Only the follow-up had this freeze. The original split retains its historical provenance.",
        "",f"Use outputs/roman-verification/{BATCH}/ for the sealed archive. See verified/gate_receipt.json, followup.csv, supplement.json, history.json, supplement_history.json, registration_check.json, joint.json and refined.json. The latter gives 16th, 50th and 84th percentiles and per-detector noise intervals. The ±35 s clock stress test is a sensitivity check. The joint filter fit is diagnostic and uses the original geometry, not an independent calibration.",
        "",f"Science ran offline in pinned read-only Docker, 1.5 CPUs, 2 GiB including swap, one numerical thread, seed {SEED}. Only metadata and bounded acquisitions had network access. Each step has a code snapshot and events in progress.sqlite3."])
    (O/"report.md").write_text("\n".join(lines)+"\n")
    print("\n".join(lines[:12]))
    paths=[f for f in O.rglob("*") if f.is_file() and f!=O/"progress.sqlite3"]
    for rootdir in roots:
        paths.extend([rootdir/"SHA256SUMS",rootdir/"progress.sqlite3"])
        paths.extend(rootdir.rglob("*.json"))
    with closing(sqlite3.connect(O/"progress.sqlite3")) as c,c:
        c.execute("create table receipt_hashes(batch text,path text,sha256 text,primary key(batch,path))")
        c.executemany("insert into receipt_hashes values(?,?,?)",[(BATCH,str(f),sha(f)) for f in paths if f!=O/"SHA256SUMS"])
    log("index","succeeded",batch=BATCH,peak_mib=peak,receipt=sha(O/"verified/gate_receipt.json"))
if __name__=="__main__":
    job=sys.argv[1]
    check(network_disabled()==(job not in ("inventory","headers","fetch")),"network")
    O.mkdir(exist_ok=True)
    code=Path(__file__)
    shutil.copyfile(code,O/(job+".py"))
    with progress_run(O/"progress.sqlite3","sprint14-"+job) as log:
        log("begin","succeeded",batch=BATCH,code=sha(code),image=os.environ["IMAGE"],cpu=1.5,memory_gib=2,
            seed=SEED,offline=network_disabled())
        globals()[job](log)
        log("end","succeeded",batch=BATCH,peak_mib=resource.getrusage(resource.RUSAGE_SELF).ru_maxrss/1024)
    s.ledger(O/"progress.sqlite3")
    s.seal(O)

