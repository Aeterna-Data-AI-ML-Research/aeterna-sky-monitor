"""Targeted Sprint 15 WFI09-2986 checks."""
import os, sys, hashlib, sqlite3, shutil, json, io, csv, tarfile, resource
from pathlib import Path
from collections import Counter
from datetime import datetime
from contextlib import closing
import numpy as np
from progress import progress_run, file_sha256 as sha, network_disabled
from roman_lmc_sprint7 import rows,read,check,SEED,BATCH
from roman_lmc_sprint10 import save,fit,basis,ledger,seal
import roman_lmc_sprint14 as last
import roman_lmc_sprint11 as e
import roman_lmc_sprint10 as s
O=Path("sprint15")
L=Path("sprint14")
old=read(L/"input/run.json")

def coverage(log):
    from astroquery.mast import MastMissions,conf
    from astropy.coordinates import SkyCoord
    from astropy import units
    c=old["icrs_coords"]
    conf.timeout=60
    data=MastMissions(mission="roman_wfi").query_criteria(coordinates=SkyCoord(c["ra_deg"],c["dec_deg"],unit="deg"),
        radius=1*units.arcsec,dataset_category="detector",limit=10000)
    check(0<len(data)<10000,"empty or truncated")
    data.write(O/"mast.ecsv",format="ascii.ecsv")
    save(O/"inventory.json",dict(sha256=sha(O/"mast.ecsv"),limit=10000,n=len(data)))
    print("coverage",len(data))
    log("metadata","succeeded",n=len(data),sha256=sha(O/"mast.ecsv"))


def screen(log):
    import contextlib
    last.O=O
    with contextlib.redirect_stdout(io.StringIO()):
        last.sky(log)
    seen={r["visit"] for r in read(L/"products.json") if r["seen"] or r["pid"]==1018}
    products=read(O/"products.json")
    fresh=[r for r in products if r["visit"] not in seen and r["margin"]>=5 and r["kind"]=="WFI_IMAGE" and not "2026-11-08"<=r["mid"][:10]<="2026-11-11" and not "2026-11-28"<=r["mid"][:10]<="2026-12-01"]
    print("new since S14",len({r["product"] for r in products}-{r["product"] for r in read(L/"products.json")}))
    print(Counter((r["pid"],r["band"]) for r in fresh))
    f=sorted([r for r in fresh if r["band"]=="F146"],key=lambda r:r["mid"])
    for day in sorted(set(r["mid"][:10] for r in f)):
        g=[r for r in f if r["mid"][:10]==day]
        print(day,len(g),g[0]["mid"],g[-1]["mid"],Counter(r["det"] for r in g),g[0]["product"],g[0]["duration"])
    print(len(f),len(set(r["visit"] for r in f)))
    save(O/"fresh.json",f)
    for band in ("F146","F213"):
        with np.load(s.S8/(band+"_apertures.npz")) as z:
            print(band,z.files,z["ids"])
        print(read(s.S8/(band+"_growth.json")))
    log("independent","succeeded",n=len(f),sha256=sha(O/"fresh.json"))

def headers(log):
    import requests
    from concurrent.futures import ThreadPoolExecutor
    f=read(O/"fresh.json")
    (O/"headers").mkdir()
    def get(r):
        name=r["product"]
        errors=[]
        for host in ("s3.us-east-1","s3"):
            url=f"https://stpubdata.{host}.amazonaws.com/roman/public/{r['pid']}/L2/{name}_cal.asdf"
            try:
                with requests.Session() as sess:
                    remote=e.RemoteObject(sess,url)
                    a=remote.read(0,131072)
                raw,w,ident=e.header_tree(a)
                check(ident==(r["visit"],r["det"],"F146"),name)
                path=O/"headers"/(name+".asdf")
                path.write_bytes(raw)
                return dict(r,url=url,etag=remote.etag,size=remote.size,header_sha=sha(path),prefix_sha=hashlib.sha256(a).hexdigest(),errors=errors)
            except Exception as exc:
                errors.append(str(exc)[:160])
        return dict(r,errors=errors)
    with ThreadPoolExecutor(max_workers=5) as pool:
        out=list(pool.map(get,f))
    save(O/"headers.json",out)
    bad=[a for a in out if "header_sha" not in a]
    print(len(out),len(bad),bad[:1])
    log("headers","succeeded",sha256=sha(O/"headers.json"),unavailable=len(bad))

def long_header(log):
    import requests
    from concurrent.futures import ThreadPoolExecutor
    f=read(O/"headers.json")
    
    def get(r):
        if r.get("header_sha"): return r
        name=r["product"]
        errors=r["errors"]
        for host in ("s3.us-east-1","s3"):
            url=f"https://stpubdata.{host}.amazonaws.com/roman/public/{r['pid']}/L2/{name}_cal.asdf"
            try:
                with requests.Session() as sess:
                    remote=e.RemoteObject(sess,url)
                    a=remote.read(0,2097152)
                raw,w,ident=e.header_tree(a)
                check(ident==(r["visit"],r["det"],"F146"),name)
                path=O/"headers"/(name+".asdf")
                path.write_bytes(raw)
                return dict(r,url=url,etag=remote.etag,size=remote.size,header_sha=sha(path),prefix_sha=hashlib.sha256(a).hexdigest(),errors=errors)
            except Exception as exc:
                errors.append(str(exc)[-260:])
        return dict(r,errors=errors)
    with ThreadPoolExecutor(max_workers=4) as pool:
        out=list(pool.map(get,f))
    save(O/"probed.json",out)
    bad=[a for a in out if "header_sha" not in a]
    print(len(out),len(bad),[b["errors"][-1] for b in bad[:1]])
    log("headers","succeeded",sha256=sha(O/"probed.json"),unavailable=len(bad))

REG=O/"plan.json"
def design(t,p):
    u=2*np.pi*np.asarray(t)/p
    return np.stack([f(k*u) for k in (1,2,3) for f in (np.cos,np.sin)],axis=-1)

def preregister(log):
    from astropy.coordinates import SkyCoord
    coord=old["icrs_coords"]
    sky=SkyCoord(coord["ra_deg"],coord["dec_deg"],unit="deg").cartesian.xyz.value
    f=read(O/"metadata.json")
    visits=[]
    paths=[]
    excluded=[]
    prior={r["visit"] for r in read(L/"products.json") if r["seen"] or r["pid"]==1018}
    for r in f:
        if "header_sha" not in r:
            continue
        name=r["product"]
        p=O/"headers"/(name+".asdf")
        check(r["visit"] not in prior and sha(p)==r["header_sha"] and (name+"_cal.asdf").encode() in p.read_bytes(),name)
        w=wcs(r)
        check(hasattr(w,"invert"),name)
        xy=np.array(w.invert(coord["ra_deg"],coord["dec_deg"],with_bounding_box=False))
        margin=np.min(np.r_[xy,4087-xy])
        if b"ephemeris_reference_frame: ICRS/BCRS" not in p.read_bytes():
            excluded.append(dict(product=name,reason="State vector not labeled ICRS/BCRS",margin_px=margin))
            continue
        if margin>=45:
            visits.append(dict(r,center=xy,margin_px=margin,origin=np.rint(xy).astype(int)-40))
            paths.append(p)
    bj,states=s.bjd(paths,sky)
    check(len(np.unique(bj))==len(bj),"repeated midpoints")
    with np.load(s.S8/"F146_apertures.npz") as z:
        f0=z["uJy"][:,:,0]
        fe=z["error_uJy"][:,:,0]
        ref=np.flatnonzero((f0>8*fe).sum(0)>=len(f0)//2+1)
        ref=ref[ref!=0]
        ids=z["ids"][np.r_[0,ref]]
        qvis=z["visit"]
    with np.load(s.OUT/"inputs.npz") as z:
        zero=z["bj"][0]
        period=read(L/"refined.json")["primary"]["period_hr"][1]
        coef=fit(np.column_stack([np.ones(len(z["t"])),design(z["t"],period)]),z["y"])[1:]
    time=24*(bj-zero)
    wave=design(time,period)@coef
    bq,_=s.bjd([s.S7/"headers"/(v+".asdf") for v in qvis],sky)
    qpred=design(24*(bq-zero),period)@coef
    baselines=np.nanmedian(f0[:,ref],axis=0)
    gain=np.nanmedian(f0[:,ref]/baselines,axis=1)
    mean=np.nanmedian(f0[:,0]/gain/(1+.01*qpred))
    for r,b,pred,ep in zip(visits,bj,wave,states,strict=True):
        r.update(bjd_tdb=b,pred_pp=pred,ephemeris=ep)
    days=sorted(set(r["mid"][:10] for r in visits))
    spans=[np.ptp([r["bjd_tdb"] for r in visits if r["mid"][:10]==d])*1440 for d in days]
    print("screen",len(paths),len(days),days,spans,ids,mean,Counter(states))
    print("expected by date",[(day,np.mean([r["pred_pp"] for r in visits if r["mid"][:10]==day])) for day in days])
    check(len(days)>=7 and max(spans)<30 and len(ids)>=6,"temporal or reference support")
    save(REG,dict(batch=BATCH,candidate_id=old["candidate_id"],icrs=coord,seed=SEED,image=old["image"],
        baseline_uJy=np.r_[mean,baselines],stars=ids,period_hr=period,coef=coef,bjd_zero=zero,
        historical=sorted(prior),previous_seal=sha(L/"SHA256SUMS"),code=sha(Path(__file__)),
        visits=visits,excluded=excluded,days=days,spans_min=spans,prior_s8=sha(s.S8/"SHA256SUMS"),
        purpose="Independent sparse repetition only. One fixed waveform. No refitting, orbital classification or substitution for the historical split.",
        selection="All new off-epoch F146 image products >=45 px inside detector. Product IDs distinguish repeated visit strings. S8 3 px native weighted apertures, original sky exclusion and median shifts, >=3 registration stars, clean core within 1.5 px, >=5 finite field references from prior Q with >8 S/N on a majority of visits. Median gain excluding measured source. No target S/N selection.",
        test="Single primary. Q baselines corrected for the M waveform on target only. Average measured pp and predicted pp for each UTC date, one intact <30 min block per date. Exact one-sided sign flips on products of nightly values relative to frozen zero. Require >=7 active dates, p<0.01, positive projection in each chronological half and lower RMS than zero. Same procedure on controls. Report leave-one-date-out and no-adjustment RMS. F146 temporal repeat only."))
    print(sha(REG))
    log("freeze","succeeded",batch=BATCH,sha256=sha(REG),dates=len(days),n=len(paths))

def coeff(log):
    import requests,re
    from concurrent.futures import ThreadPoolExecutor
    def get(r):
        if r["pid"]!=1008:
            return r
        name=r["product"]
        p=O/"headers"/(name+".asdf")
        check(sha(p)==r["header_sha"],name)
        with requests.Session() as sess:
            obj=e.RemoteObject(sess,r["url"])
            obj.etag,obj.size=r["etag"],r["size"]
            tail=obj.read(obj.size-16384,16384)
            index=[int(i) for i in re.findall(rb"^- (\d+)\s*$",tail.split(b"#ASDF BLOCK INDEX\n")[-1],re.M)]
            check(len(index)>=27 and index[0]==p.stat().st_size and 0<index[12]-index[0]<65536,"WCS blocks")
            block=obj.read(index[0],index[12]-index[0])
        p.write_bytes(p.read_bytes()+block)
        return dict(r,yaml_sha=r["header_sha"],header_sha=sha(p),wcs_offset=index[0],wcs_size=len(block),
            wcs_sha=hashlib.sha256(block).hexdigest(),index_sha=hashlib.sha256(tail).hexdigest())
    with ThreadPoolExecutor(max_workers=4) as pool:
        resolved=list(pool.map(get,read(O/"probed.json")))
    save(O/"metadata.json",resolved)
    log("wcs","succeeded",sha256=sha(O/"metadata.json"))

def wcs(r):
    import asdf
    path=O/"headers"/(r["product"]+".asdf")
    check(sha(path)==r["header_sha"],str(path))
    with asdf.open(path,lazy_load=True) as f:
        return f["roman"]["meta"]["wcs"]

LOCK="0a59d2cd675eb7e2bf3f2b09c80733be2bb94858f58063fdfcfd9ae5fb9bef86"
COMMIT="2bfbe7c1c9b9add71f92c78629badde02e3a8e16"
def fetch(log):
    from roman_lmc_microstamps_transport import read_stamps
    from concurrent.futures import ThreadPoolExecutor
    import requests
    check(sha(REG)==LOCK,"preregistration hash")
    log("preregistration","succeeded",batch=BATCH,commit=COMMIT,file=LOCK)
    (O/"stamps").mkdir(exist_ok=True)
    def obtain(r):
        name=r["product"]
        path=O/"stamps"/(name+".npz")
        prefix=O/"headers"/(name+".asdf")
        check(sha(prefix)==r["header_sha"] and r["margin_px"]>=45,name)
        start=np.array(r["origin"])
        spans=[]; errors=[]
        for attempt in range(2):
            try:
                with requests.Session() as sess:
                    remote=e.RemoteObject(sess,r["url"])
                    remote.etag,remote.size=r["etag"],r["size"]
                    def limited(a,n):
                        check(sum(row[1] for row in spans)+n<80*1024**2,"range cap")
                        payload=remote.read(int(a),int(n))
                        spans.append([int(a),int(n),hashlib.sha256(payload).hexdigest()])
                        return payload
                    arr=read_stamps(prefix.read_bytes(),limited,r["size"],[(*start,*(start+81))],read_ahead=1024**2)
                    check(all(a.shape==(1,81,81) for a in arr.values()),name)
                np.savez_compressed(path,origin=start,**{k:a[0] for k,a in arr.items()})
                return dict(name=name,sha=sha(path),spans=spans,errors=errors)
            except Exception as exc:
                errors.append(str(exc)[:200])
        return dict(name=name,errors=errors,spans=spans)
    rec=[]
    with ThreadPoolExecutor(max_workers=4) as pool:
        for a in pool.map(obtain,read(REG)["visits"]):
            rec.append(a)
            print(len(rec),a["name"],a["errors"])
            log("cutout","succeeded",product=a["name"],digest=a.get("sha"),errors=a["errors"])
    save(O/"receipts.json",rec)

def holdout(log):
    from roman_lmc_sprint5_pixels import reference_shift
    from roman_lmc_source_820_q import flux_with_sky_mask
    from roman_block_null import block_sign_test
    from astropy.coordinates import SkyCoord
    import asdf
    check(sha(REG)==LOCK,"preregistration")
    plan=read(REG)
    rec=read(O/"receipts.json")
    sky,refs,_=last.reference_pool()
    dist=np.linalg.norm((sky-sky[2986])*[np.cos(np.deg2rad(sky[2986,1]))*3600/.11,3600/.11],axis=1)
    ids=np.array(plan["stars"])
    scale=np.array(plan["baseline_uJy"])
    visits=plan["visits"]
    flux=np.full((len(visits),len(ids)),np.nan)
    ferr=flux.copy()
    info=[]
    for i,(r,a) in enumerate(zip(visits,rec,strict=True)):
        name=r["product"]
        file=O/"stamps"/(name+".npz")
        check(a["name"]==name and a["sha"]==sha(file),name)
        with np.load(file) as z:
            im,err,q,org=[z[k] for k in ("data","err","dq","origin")]
        check(np.array_equal(org,r["origin"]),name)
        with asdf.open(O/"headers"/(name+".asdf"),lazy_load=True) as f:
            meta=f["roman"]["meta"]
            h=meta["photometry"]
            factor=float(h["conversion_megajanskys"])*float(h["pixel_area"])*1e12
            xy=np.array(meta["wcs"].invert(*sky.T,with_bounding_box=False)).T-org
            roll=float(meta["pointing"]["pa_v3"])
        mask=(q!=0)|~np.isfinite(im+err)|(err<=0)
        offsets=[d for k in refs if (d:=reference_shift(im,mask,xy[k])) is not None]
        detail=dict(product=name,nreg=len(offsets),roll=roll)
        info.append(detail)
        if len(offsets)<3:
            continue
        xy+=np.median(offsets,axis=0)
        yy,xx=np.indices(im.shape)
        for j,k in enumerate(ids):
            bad=mask[np.hypot(xx-xy[k,0],yy-xy[k,1])<=1.5].any()
            if j==0:
                detail.update(core_bad=bool(bad),center=xy[k])
            if bad:
                continue
            a=flux_with_sky_mask((im,err,q,mask,None),xy[k],3.,xy[dist<44])
            if a is not None:
                flux[i,j],ferr[i,j]=np.array(a[:2])*factor
    pred=np.array([r["pred_pp"] for r in visits])
    days=np.array([r["mid"][:10] for r in visits])
    out={}
    for j,k in enumerate(ids):
        ref=flux[:,(ids!=k)&(ids!=2986)]/scale[(ids!=k)&(ids!=2986)]
        count=np.isfinite(ref).sum(1)
        gain=np.full(len(days),np.nan)
        gain[count>=5]=np.nanmedian(ref[count>=5],axis=1)
        check(np.all(gain[np.isfinite(gain)]>0),"gain")
        y=100*(flux[:,j]/gain/scale[j]-1)
        valid=np.isfinite(y)
        if j==0:
            for i,d in enumerate(info):
                d.update(nref=int(count[i]),pred_pp=pred[i],valid=bool(valid[i]))
                if valid[i]:
                    d.update(observed_pp=y[i],err_formal_pp=100*ferr[i,j]/gain[i]/scale[j],gain=gain[i])
        dates=sorted(set(days[valid]))
        pairs=[]
        for day in dates:
            use=(days==day)&valid
            pairs.append([int(use.sum()),np.mean(pred[use]),np.mean(y[use])])
        if len(pairs)<2:
            out[str(k)]=dict(n=int(sum(valid)),dates=dates,passed=False,underpowered=True)
            continue
        _,p,f=np.array(pairs).T
        def trial(u,v):
            score=block_sign_test(np.arange(len(u)),u*v,modes=1,seed=SEED)
            half=[float(x.sum()) for x in np.array_split(u*v,2)]
            rms=lambda x:float(np.sqrt(np.mean(x**2)))
            return dict(test=score,half_products=half,rms=rms(u-v),zero=rms(v),slope=u@v/(u@u),
                passed=bool(score["outcome"]=="PASS" and min(half)>0 and rms(u-v)<rms(v)))
        out[str(k)]=dict(n=int(sum(valid)),dates=dates,pairs=pairs,**trial(p,f),
            deletions=[trial(np.delete(p,z),np.delete(f,z)) for z in range(len(p)) if len(p)>2])
    save(O/"sparse.json",out)
    save(O/"visits.json",info)
    np.savez_compressed(O/"photometry.npz",ids=ids,flux_uJy=flux,err_uJy=ferr)
    print({k:a for k,a in out["2986"].items() if k!="deletions"})
    print("refs",[(k,a.get("test",{}).get("active_blocks"),a["passed"]) for k,a in out.items() if k!="2986"])
    log("prediction","succeeded",sha256=sha(O/"sparse.json"),batch=BATCH)

def audit(log):
    from scipy.ndimage import map_coordinates
    sky,refs,_=last.reference_pool()
    records=[]
    for r,j in zip(read(REG)["visits"],read(O/"visits.json"),strict=True):
        with np.load(O/"stamps"/(r["product"]+".npz")) as z:
            im,q,err,org=[z[k] for k in ("data","dq","err","origin")]
        xy=np.array(wcs(r).invert(*sky[np.r_[2986,refs]].T,with_bounding_box=False)).T-org
        yy,xx=np.indices(q.shape)
        flag=int(np.bitwise_or.reduce(q[np.hypot(xx-xy[0,0],yy-xy[0,1])<1.5]))
        good=(q==0)&np.isfinite(im+err)&(err>0)
        img=np.where(good,im,0.)
        shifts=np.mgrid[-12:13,-12:13].reshape(2,-1).T
        pts=(xy[1:,None,:]+shifts).transpose(2,0,1)
        score=map_coordinates(img,pts[::-1],order=1)
        s0=np.median(score,axis=0)
        records.append(dict(product=r["product"],valid=j["valid"],nreg=j["nreg"],flag=flag,
            good_frac=good.mean(),shift=shifts[np.argmax(s0)],peak=s0.max(),flags=Counter(map(int,q.ravel()))))
    save(O/"quality.json",records)
    print([(i,a["nreg"],a["flag"],round(float(a["good_frac"]),2),a["shift"].tolist(),round(float(a["peak"]),1)) for i,a in enumerate(records)])
    log("audit","succeeded",sha256=sha(O/"quality.json"))

def frames(band):
    sky,refs,_=last.reference_pool()
    phot={r["visit"]:r for r in rows(s.S8/"photometry.csv") if r["band"]==band}
    joint=read(L/"joint.json")[band]
    with tarfile.open(s.S8/"native_Q.tar") as tar:
        def data(path):
            return (s.S7/path).read_bytes() if band=="F146" else tar.extractfile(path).read()
        out=[]
        for j in joint["visits"]:
            v=j["visit"]
            r=phot[v]
            _,w,key=e.header_tree(data("headers/"+v+".asdf"))
            check(key==(v,j["detector"],band),v)
            with np.load(io.BytesIO(data("stamps/"+v+".npz"))) as z:
                im,err,dq,org=[z[k] for k in ("data","err","dq","origin")]
            full=np.array(w.invert(*sky.T,with_bounding_box=False)).T-org+[float(r["dx"]),float(r["dy"])]
            shift=np.array(j["shift_rotation"])
            xy=full+shift[:2]+shift[2]*(full-full[2986])[:,::-1]*[-1,1]
            scale=float(r["factor_uJy"])/float(r["ensemble"])
            valid=(dq==0)&np.isfinite(im+err)&(err>0)
            out.append((v,j["detector"],im.astype(float)*scale,err.astype(float)*scale,valid,xy,dq))
    return out

def split_psf(samples,refs):
    groups=[]
    knots=np.arange(.125,3.5,.25)
    for ids in [refs[::2],refs[1::2]]:
        profiles=[]
        for v,det,image,error,ok,xy,q in samples:
            y,x=np.indices(image.shape)
            for i in ids:
                d=np.hypot(x-xy[i,0],y-xy[i,1])
                sel=ok&(d<3.5)
                bg=ok&(d>=3.5)&(d<=5)
                if bg.sum()<10 or not ok[d<1.5].all():
                    continue
                h=image[sel]-np.median(image[bg])
                if h.sum()>10*np.linalg.norm(error[sel]):
                    profiles.append(np.stack((d[sel],h/h.sum())))
        r,h=np.concatenate(profiles,axis=1)
        p=np.array([np.median(h[abs(r-k)<.125]) for k in knots])
        check(np.isfinite(p).all(),"empirical PSF")
        groups.append(dict(knots=knots,psf=np.maximum(p,0),ids=ids,profiles=len(profiles)))
    return groups

def stability(log, audit_free=False):
    from roman_verification import dia
    oldtie=read(L/"registration_check.json")
    mat=np.array(oldtie["matrix"])
    base=read(L/"input/stage_3_localization.json")["per_detector_dia"][0]
    delta=np.array([base["dx_px"],base["dy_px"]])
    cm=np.array([[base["sigma_x_px"]**2,base["cov_xy_px2"]],[base["cov_xy_px2"],base["sigma_y_px"]**2]])
    plan=read(REG)
    scene=read(s.OUT/"scene.json")["F146"]
    _,refs,_=last.reference_pool()
    samples=frames("F146")
    models=split_psf(samples,refs)
    ii=np.array([j for j,r in enumerate(samples) if r[1]=="WFI08"])
    visits=[r["visit"] for r in rows(s.S7/"Q_series.csv") if r["valid"]=="True" and float(r["radius"])==3]
    with np.load(L/"epochs.npz") as z:
        times=dict(zip(visits,z["tq"],strict=True))
    t=np.array([times[r[0]] for r in samples])
    wave=design(t,plan["period_hr"])@plan["coef"]*.01
    blocks=np.floor(2*(t[ii]-min(t[ii])))
    rng=np.random.default_rng(SEED)
    splits={f"block_{k}":ii[blocks!=k] for k in np.unique(blocks)}
    splits.update({f"visit_{k}":ii[ii!=k] for k in ii})
    splits.update({f"random_{k}":np.sort(rng.choice(ii,len(ii)-3,replace=False)) for k in range(128)})
    positions=np.array([r[5][2986] for r in samples])
    for axis in [0,1]:
        phase=positions[ii,axis]%1
        splits["phase"+str(axis)]=ii[(phase>.10)&(phase<.9)]
    quality=[]
    for j in ii:
        y,x=np.indices(samples[j][2].shape)
        dist=np.hypot(x-positions[j,0],y-positions[j,1])
        quality.append((np.sum(~samples[j][4]&(dist<11)),np.any((samples[j][6]&4>0)&(dist<3.5))))
    splits["no_jump"]=ii[~np.array([q[1] for q in quality])]
    splits["low_dq"]=ii[np.argsort([q[0] for q in quality])[:22]]
    results=[]
    for ind,model in enumerate([scene]+models):
        alt=models[ind%2]
        entries=[]
        for j,(v,det,img,err,good,xy,dq) in enumerate(samples):
            yy,xx=np.indices(img.shape)
            x,y=xx-xy[2986,0],yy-xy[2986,1]
            use=good&(np.hypot(x,y)<11)
            x,y=x[use],y[use]
            def ps(d,m=model):
                return np.interp(np.hypot(x-d[0],y-d[1]),m["knots"],np.maximum(m["psf"],0),right=0)
            sigma=err[use]
            src=np.array([ps(jj-xy[2986]) for jj in xy[scene["xy_ids"]]]).T
            grad=np.stack([(ps(d)-ps(-d))/.04 for d in np.eye(2)*.02],axis=1)
            local=np.column_stack([src[:,0],grad,np.ones_like(x),x,y])/sigma[:,None]
            neighbors=src[:,1:]/sigma[:,None]
            obs=np.column_stack([img[use],ps([0,0],alt)*(1+wave[j])])/sigma[:,None]
            op=np.linalg.pinv(local)
            proj=neighbors-local@(op@neighbors)
            entries.append((proj.T@proj,proj.T@(obs-local@(op@obs)),op@obs,op@neighbors))
        N,B,Y,R=map(np.array,zip(*entries))
        def variable(keep,free=False):
            used=np.setdiff1d(np.arange(len(t)),np.setdiff1d(ii,keep))
            pars=(Y[keep]-R[keep]@np.linalg.solve(N[used].sum(0),B[used].sum(0)))[:,:3]
            windows=(t[keep]>min(t[ii])+4).astype(int)
            offsets=np.eye(2)[windows]
            offsets=offsets[:,offsets.sum(0)>0]
            waveform=basis(t[keep])[:,1:3] if free else wave[keep,None]
            design_matrix=np.column_stack([offsets,waveform])
            c=fit(design_matrix,pars.reshape(len(keep),-1))[-waveform.shape[1]:].reshape(-1,3,2)
            position=np.einsum("ki,kji->ij",c[:,0],c[:,1:])/np.sum(c[:,0]**2,axis=0)[:,None]
            static=pars[:,1:,0].sum(0)/pars[:,0,0].sum()
            return np.stack([position[0],position[0]-static,position[1]])
        if audit_free:
            center=variable(ii,True)
            free_blocks={name:variable(keep,True) for name,keep in splits.items() if name.startswith("block")}
            radius=max(np.linalg.norm(val[0]-center[0]) for val in free_blocks.values())
            results.append(dict(center=center,blocks=free_blocks,maximum=radius))
            print(ind,"free phase deletion maximum",radius)
            continue
        full=variable(ii)
        deletions={name:variable(keep) for name,keep in splits.items() if len(keep)>=6}
        jk=np.array([val for name,val in deletions.items() if name.startswith("block")])
        cov=s.jack(jk[:,1])
        tie=np.r_[full[0],1]@mat-oldtie["m_static"]-delta
        tie_cov=mat[:2].T@s.jack(jk[:,0])@mat[:2]+oldtie["registration_covariance"]+cm
        def stat(pos,cv,rot):
            nbr=[]
            for row in base["neighbor_projections"]:
                x,y=np.array([row["dx_px"],row["dy_px"]])@rot
                nbr.append(dict(neighbor_id=row["neighbor_id"],dx_px=x,dy_px=y))
            d=dict(dx_px=pos[0],dy_px=pos[1],sigma_x_px=np.sqrt(cv[0,0]),sigma_y_px=np.sqrt(cv[1,1]),
                   cov_xy_px2=cv[0,1],neighbor_projections=nbr)
            dia(d,True)
            return d
        trial=dict(model=ind,variable=full[0],free=variable(ii,True)[0],
            block_max=np.linalg.norm(jk[:,0]-full[0],axis=1).max(),
            any_max=max(np.linalg.norm(a[0]-full[0]) for a in deletions.values()),
            wfi08=stat(full[1],cov,np.linalg.inv(mat[:2])),tie=stat(tie,tie_cov,np.eye(2)),
            bias_max=max(np.linalg.norm(a[2]) for a in list(deletions.values())+[full]),deletions=deletions)
        print(ind,trial["free"],full[0],"block",trial["block_max"],trial["any_max"],"bias",trial["bias_max"],"tie",tie,trial["tie"]["offset_px"],trial["tie"]["passed"],trial["wfi08"]["passed"])
        variants=[]
        initial_wave=wave.copy()
        with np.load(s.OUT/"inputs.npz") as z:
            for p in [4.2,*read(L/"refined.json")["primary"]["period_hr"]]:
                M=design(z["t"],p)
                c=fit(np.column_stack([np.ones(len(M)),M]),z["y"])[1:]
                wave=design(t,p)@c*.01
                center=variable(ii)
                cuts=np.array([variable(a) for name,a in splits.items() if name.startswith("block")])
                variants.append(dict(period=p,center=center[0],max_change=np.linalg.norm(cuts[:,0]-center[0],axis=1).max(),
                    static_delta=center[1],tie=np.r_[center[0],1]@mat-oldtie["m_static"]-delta))
        wave=initial_wave
        trial["phase_checks"]=variants
        print("phase sensitivity",[(round(float(v["period"]),6),round(float(v["max_change"]),4)) for v in variants])
        results.append(trial)
    if audit_free:
        save(O/"free.json",results)
        log("free","succeeded",sha256=sha(O/"free.json"))
        return
    save(O/"stability.json",dict(fits=results,psfs=models,blocks=blocks,observations=len(ii),
            original_max=np.linalg.norm(np.array(oldtie["q_deletions"])-oldtie["q_variable"],axis=1).max()))
    log("stability","succeeded",batch=BATCH,sha256=sha(O/"stability.json"))

def free(log):
    stability(log,True)


def calibration(log):
    band="F213"
    samples=frames(band)
    sky,refs,_=last.reference_pool()
    scene=read(s.OUT/"scene.json")[band]
    models=split_psf(samples,refs)
    with np.load(s.S8/"F213_apertures.npz") as z:
        ids=z["ids"]
        idx=[list(z["visit"]).index(a[0]) for a in samples]
        ap=z["uJy"][idx]
        se=z["error_uJy"][idx]
    check(np.array_equal(ids[1:],refs),"F213 pool")
    info={r["visit"]:r for r in rows(s.S8/"photometry.csv") if r["band"]==band}
    ens=np.array([float(info[r[0]]["ensemble"]) for r in samples])
    seq=np.array([int(info[r[0]]["sequence"]) for r in samples])
    ap/=ens[:,None,None]
    se/=ens[:,None,None]
    out=[]
    for model in [scene]+models:
        fits=np.full((len(samples),len(ids),2),np.nan)
        for j,(v,det,image,err,ok,xy,q) in enumerate(samples):
            yy,xx=np.indices(image.shape)
            for k,i in enumerate(ids):
                x,y=xx-xy[i,0],yy-xy[i,1]
                keep=ok&(np.hypot(x,y)<11)
                if not ok[np.hypot(x,y)<1.5].all() or keep.sum()<80:
                    continue
                x,y=x[keep],y[keep]
                def ps(d):
                    return np.interp(np.hypot(x-d[0],y-d[1]),model["knots"],np.maximum(model["psf"],0),right=0)
                d=xy-xy[i]
                nbr=np.flatnonzero((np.linalg.norm(d,axis=1)<10)&(np.arange(len(d))!=i))
                sig=err[keep]
                grad=np.array([(ps(b)-ps(-b))/.04 for b in np.eye(2)*.02]).T
                design_matrix=np.column_stack([ps([0,0]),grad,np.ones(len(x)),x,y,*[ps(d[n]) for n in nbr]])/sig[:,None]
                op=np.linalg.pinv(design_matrix)[0]
                fits[j,k]=[op@(image[keep]/sig),np.linalg.norm(op)]
        out.append(fits)
    np.savez_compressed(O/"f213_comparison.npz",ids=ids,ap=ap,err=se,sequence=seq,fits=out)
    ab=lambda f:23.9-2.5*np.log10(f)
    # Match the finite aperture system, independently cross-check on withheld stars.
    report=[]
    for m,b in enumerate(out):
        for k in [0,1]:
            factors={}
            for j in range(1,len(ids)):
                valid=(ap[:,j,k]>8*se[:,j,k])&(b[:,j,0]>8*b[:,j,1])
                if valid.sum()>=12:
                    factors[int(ids[j])]=float(np.median(ap[valid,j,k]/b[valid,j,0]))
            check(len(factors)>=5,"calibrator support")
            vals=np.array(list(factors.values()))
            correction=np.median(vals)
            errors=[2.5*np.log10(v/np.median(np.delete(vals,i))) for i,v in enumerate(vals)]
            raw_errors=2.5*np.log10(vals)
            good=np.isfinite(ap[:,0,k]+b[:,0,0])
            results=[]
            for arm in [0,1,2]:
                sel=good&((seq==arm) if arm else True)
                ref=ab(np.median(ap[sel,0,k]))
                mag=ab(np.median(b[sel,0,0]))
                corrected=mag-2.5*np.log10(correction)
                results.append(dict(arm=arm,n=int(sel.sum()),ap=ref,psf=mag,corrected=corrected,
                    before=mag-ref,after=corrected-ref))
            report.append(dict(model=m,radius=k+3,n=len(vals),factors=factors,
                raw_median_abs_mag=np.median(abs(raw_errors)),loo_median_abs_mag=np.median(np.abs(errors)),
                scale=correction,loo=errors,target=results))
            print(m,k+3,len(vals),"controls",round(report[-1]["raw_median_abs_mag"],4),round(report[-1]["loo_median_abs_mag"],4),
                "target",[(round(float(a["before"]),3),round(float(a["after"]),3)) for a in results])
    growth=read(s.S8/"F213_growth.json")
    print("growth",growth)
    save(O/"calibration.json",dict(reductions=report,growth=growth,alternate=models,
        scope="Finite 3 and 4 px aperture systems only. The offset does not supply an absolute correction to infinite aperture."))
    log("calibration","succeeded",batch=BATCH,sha256=sha(O/"calibration.json"))

def stress(log):
    from scipy.stats import t as student
    from astropy.io import ascii
    import asdf
    obs=frames("F146")
    loc=read(O/"stability.json")
    scene=read(s.OUT/"scene.json")["F146"]
    models=[scene]+loc["psfs"]
    oldtie=read(L/"registration_check.json")
    mat=np.array(oldtie["matrix"])
    extra=np.array([-2.,-7.])@np.linalg.inv(mat[:2])
    vs=[r["visit"] for r in rows(s.S7/"Q_series.csv") if r["valid"]=="True" and float(r["radius"])==3]
    with np.load(L/"epochs.npz") as z:
        byid=dict(zip(vs,z["tq"],strict=True))
    q=[r for r in obs if r[1]=="WFI08"]
    t=np.array([byid[r[0]] for r in q])
    blocks=np.array(loc["blocks"])
    r=read(REG)
    wave=design(t,r["period_hr"])@r["coef"]*.01
    roll=[]
    for sample in q:
        with asdf.open(s.S7/"headers"/(sample[0]+".asdf"),lazy_load=True) as f:
            roll.append(float(f["roman"]["meta"]["pointing"]["pa_v3"]))
    positions=np.array([a[5][2986] for a in q])
    keys=np.rint(positions).astype(int)
    offsets=positions-keys
    subsets=[np.flatnonzero(blocks!=k) for k in np.unique(blocks)]
    stress_cases={f"detector_{k}":np.flatnonzero(np.any(keys!=k,axis=1)) for k in np.unique(keys,axis=0)}
    for name,field in [("roll",roll),("phase",np.linalg.norm(offsets,axis=1))]:
        for sign in (1,-1):
            stress_cases[name+str(sign)]=np.argsort(np.array(field)*sign)[:22]
    def response(pix,keep):
        g=(t[keep]-t.min()>4).astype(int)
        X=np.column_stack([np.eye(2)[g],wave[keep]])
        return fit(X,pix[keep])[-1]
    trials=[]
    for m,model in enumerate(models):
        flux=[]; transfer=[]
        for v,det,im,err,good,xy,dq in q:
            yy,xx=np.indices(im.shape)
            x,y=xx-xy[2986,0],yy-xy[2986,1]
            use=good&(np.hypot(x,y)<11)
            x,y,sig=x[use],y[use],err[use]
            def ps(d,a=model):
                return np.interp(np.hypot(x-d[0],y-d[1]),a["knots"],np.maximum(a["psf"],0),right=0)
            nbr=np.vstack([xy[scene["xy_ids"][1:]]-xy[2986],extra])
            grad=np.stack([(ps(d)-ps(-d))/.04 for d in np.eye(2)*.02],axis=1)
            X=np.column_stack([ps([0,0]),grad,*[ps(d) for d in nbr],np.ones(len(x)),x,y])
            op=np.linalg.pinv(X/sig[:,None])/sig
            flux.append((op@im[use])[:7])
            transfer.append([[op[0]@ps(d,a) for d in nbr] for a in models])
        flux=np.array(flux)
        tr=np.max(abs(np.array(transfer)),axis=(0,1))
        all_idx=np.arange(len(t))
        full=response(flux,all_idx)
        jk=np.array([response(flux,i) for i in subsets])
        error=np.sqrt(np.diag(s.jack(jk)))
        ul=abs(full[3:])+student.ppf(.975,len(jk)-1)*error[3:]
        leak=tr*ul/abs(full[0])
        cuts={k:response(flux,i) for k,i in stress_cases.items() if len(i)>6}
        displacements=[np.linalg.norm(u[1:3]/u[0]-full[1:3]/full[0]) for u in cuts.values()]
        gain=np.column_stack([np.ones(len(t)),(t-t.min()>4).astype(float)])
        def rss(z):
            return np.sum((flux-z@fit(z,flux))**2,axis=0)
        support=len(t)*np.log(rss(gain)/rss(np.column_stack([gain,wave])))
        print(m,"variable",full,"leak",leak,"cut",max(displacements),"support",support)
        trials.append(dict(model=m,amplitude_uJy=full,jack_error_uJy=error,upper_uJy=ul,
              support=support,transfer=tr,leak_fraction=leak,omissions=cuts,max_shift=max(displacements)))
    save(O/"stress.json",dict(models=trials,roll=roll,positions=positions,neighbors=scene["xy_ids"][1:]+["extra_peak"],
         method="Free neighbor flux per image, imposed phase template, upper bounds from 5-block t jackknife. Transfer envelope over three truncated empirical PSFs."))
    log("stress","succeeded",sha256=sha(O/"stress.json"))

def fixed(log):
    from roman_visit_precision import aperture_geometry
    from scipy.spatial import cKDTree
    with np.load(O/"f213_comparison.npz") as z:
        ids,ap,er,arms,fits=[z[k] for k in ("ids","ap","err","sequence","fits")]
    field=frames("F213")
    info={r["visit"]:r for r in rows(s.S8/"photometry.csv") if r["band"]=="F213"}
    flux=np.full(ap.shape[:2],np.nan)
    sigma=flux.copy()
    diagnostics=[]
    differences=[]
    from roman_lmc_source_820_q import flux_with_sky_mask
    for i,(v,det,im,err,good,xy,dq) in enumerate(field):
        params=read(L/"joint.json")["F213"]["visits"][i]
        check(v==params["visit"],v)
        sx,sy,theta=params["shift_rotation"]
        # Undo the joint rotation to recover precisely the original S8 coordinates.
        xy=xy[2986]-[sx,sy]+(xy-xy[2986])@np.linalg.inv([[1,theta],[-theta,1]])
        y,x=np.indices(im.shape)
        keep=np.all(np.isfinite(xy),axis=1)
        near=cKDTree(xy[keep]).query(np.stack([x,y],axis=2))[0]
        for j,k in enumerate(ids):
            if not np.isfinite(ap[i,j,0]):
                continue
            center=xy[k]
            if j==0:
                oldflux=flux_with_sky_mask((im,err,dq,~good,None),center,3.,xy[np.linalg.norm(xy-center,axis=1)<43])
                check(oldflux is not None and abs(oldflux[0]-ap[i,0,0])<.0001,"original growth replay")
                differences.append(abs(oldflux[0]-ap[i,0,0]))
            region,xx,yy,d,area=aperture_geometry(im.shape,center,3.)
            x0,y0=x-center[0],y-center[1]
            dist=np.hypot(x0,y0)
            b=(near>=3.5)&(dist>=5)&(dist<=14)&good
            if b.sum()<40:
                continue
            med=np.median(im[b])
            mad=1.4826*np.median(abs(im[b]-med))
            b&=abs(im-med)<=4*mad
            if b.sum()<30:
                continue
            a=good[region]&(area>0)
            plane=np.stack([np.ones_like(x0),x0,y0],axis=2)
            skyop=np.linalg.pinv(plane[b]/err[b,None])/err[b]
            weight=(area[a,None]*plane[region][a]).sum(0)@skyop
            flux[i,j]=area[a]@im[region][a]-weight@im[b]
            sigma[i,j]=np.sqrt(np.sum((area[a]*err[region][a])**2)+np.sum((weight*err[b])**2))
            if j==0:
                diagnostics.append(dict(visit=v,arm=int(arms[i]),sky_n=int(b.sum()),value=flux[i,j],formal=sigma[i,j],
                    previous=ap[i,j,0],delta=flux[i,j]-ap[i,j,0]))
    ab=lambda v:23.9-2.5*np.log10(v)
    # Fit the multiplicative correction separately on the same calibrator and visit support.
    results=[]
    for m,f in enumerate(fits):
        ratios=[];stars=[]
        for j in range(1,len(ids)):
            use=(ap[:,j,0]>8*er[:,j,0])&(f[:,j,0]>8*f[:,j,1])&np.isfinite(flux[:,j])
            if use.sum()<12:
                continue
            ratios.append([np.median(a[use,j]/f[use,j,0]) for a in (ap[:,:,0],flux)])
            stars.append(int(ids[j]))
        ratios=np.array(ratios)
        loo=2.5*np.log10(ratios/np.array([np.median(np.delete(ratios,i,axis=0),axis=0) for i in range(len(stars))]))
        med=np.median(abs(loo),axis=0)
        scale=np.median(ratios,axis=0)
        target=[]
        for arm in [0,1,2]:
            use=np.isfinite(f[:,0,0]+flux[:,0])&((arms==arm) if arm else True)
            mags=ab(np.array([np.median(a[use,0]) for a in (ap[:,:,0],flux)]))
            psf_mag=ab(np.median(f[use,0,0])*scale)
            target.append(dict(sequence=arm,n=int(use.sum()),ap_mag=mags,psf_mag=psf_mag,gap=psf_mag-mags))
        results.append(dict(model=m,stars=stars,median_absolute=med,loo=loo,targets=target))
        print("model",m,len(stars),"loo",med,[(t["n"],t["ap_mag"],t["gap"]) for t in target])
    save(O/"fixed.json",dict(results=results,diagnostics=diagnostics,replay_max_uJy=max(differences)))
    np.savez_compressed(O/"fixed.npz",flux=flux,error=sigma)
    log("fixed","succeeded",sha256=sha(O/"fixed.json"))

def transfer(log):
    mat=np.array(read(L/"registration_check.json")["matrix"])
    extra=np.array([-2.,-7.])@np.linalg.inv(mat[:2])
    stress_models=read(O/"stress.json")["models"]
    plan=read(REG)
    scene=read(s.OUT/"scene.json")["F146"]
    models=[scene]+read(O/"stability.json")["psfs"]
    samples=frames("F146")
    ii=np.array([j for j,r in enumerate(samples) if r[1]=="WFI08"])
    visits=[r["visit"] for r in rows(s.S7/"Q_series.csv") if r["valid"]=="True" and float(r["radius"])==3]
    with np.load(L/"epochs.npz") as z:
        times=dict(zip(visits,z["tq"],strict=True))
    t=np.array([times[r[0]] for r in samples])
    wave=design(t,plan["period_hr"])@plan["coef"]*.01
    results=[]
    for ind,model in enumerate(models):
        entries=[]
        for j,(v,det,img,err,good,xy,dq) in enumerate(samples):
            yy,xx=np.indices(img.shape)
            x,y=xx-xy[2986,0],yy-xy[2986,1]
            use=good&(np.hypot(x,y)<11)
            x,y=x[use],y[use]
            def ps(d,m=model):
                return np.interp(np.hypot(x-d[0],y-d[1]),m["knots"],np.maximum(m["psf"],0),right=0)
            sigma=err[use]
            src=np.array([ps(jj-xy[2986]) for jj in xy[scene["xy_ids"]]]).T
            grad=np.stack([(ps(d)-ps(-d))/.04 for d in np.eye(2)*.02],axis=1)
            local=np.column_stack([src[:,0],grad,np.ones_like(x),x,y])/sigma[:,None]
            neighbors=src[:,1:]/sigma[:,None]
            nbr=np.vstack([xy[scene["xy_ids"][1:]]-xy[2986],extra])
            obs=np.column_stack([ps(d,a) for a in models for d in nbr])/sigma[:,None]
            obs*=wave[j] if det=="WFI08" else 0.
            op=np.linalg.pinv(local)
            proj=neighbors-local@(op@neighbors)
            entries.append((proj.T@proj,proj.T@(obs-local@(op@obs)),op@obs,op@neighbors))
        N,B,Y,R=map(np.array,zip(*entries))
        pars=(Y[ii]-R[ii]@np.linalg.solve(N.sum(0),B.sum(0)))[:,0]
        offsets=np.eye(2)[(t[ii]>min(t[ii])+4).astype(int)]
        response=fit(np.column_stack([offsets,wave[ii]]),pars)[-1].reshape(len(models),-1)
        r=stress_models[ind]
        peak=np.max(abs(response),axis=0)
        frac=peak*r["upper_uJy"]/abs(r["amplitude_uJy"][0])
        results.append(dict(transfer=response,max_abs=peak,upper_uJy=r["upper_uJy"],
            target_uJy=abs(r["amplitude_uJy"][0]),fraction=frac,total=frac.sum()))
        print(ind,peak,frac,frac.sum())
    save(O/"transfer.json",results)
    log("transfer","succeeded",sha256=sha(O/"transfer.json"))

def grade(log):
    import roman_verification as v
    check(sha(REG)==LOCK,"freeze")
    for folder in [L,L/"input",L/"verified"]:
        ledger(folder/"progress.sqlite3")
    for file in ["src/roman_verification.py","src/roman_lmc_sprint10.py","src/roman_lmc_sprint14.py",
                 "docs/protocols/gate_schema.json","src/progress.py","src/roman_block_null.py"]:
        shutil.copy(file,O/Path(file).name)
    roots=[s.S7,s.S8,s.S9,Path("out"),Path("sprint11"),Path("sprint12"),Path("sprint13"),L]
    files=sum(len((f/"SHA256SUMS").read_text().splitlines()) for f in roots+[O])
    log("inputs","succeeded",batch=BATCH,seals={str(f):sha(f/"SHA256SUMS") for f in roots},files=files)
    with closing(sqlite3.connect(O/"progress.sqlite3")) as c:
        peak=max(json.loads(r[0])["peak_mib"] for r in c.execute("SELECT details FROM events WHERE stage='end'"))
    s.OUT=O
    s.INP=O/"input"
    s.INP.mkdir()
    reg=read(REG)
    visit_ids=[r["product"] for r in reg["visits"]]
    sparse=read(O/"sparse.json")
    target=sparse.pop("2986")
    test=target["test"]
    check(reg["batch"]==BATCH and len(set(visit_ids))==len(visit_ids),"product ids")
    check(all(r.get("test",{}).get("active_blocks",0)<7 for r in sparse.values()),"control power")
    products=["sparse","visits","receipts","quality","stability","stress","free","transfer","fixed"]
    p=dict(old,run_id=BATCH,followup15=dict(registration_commit=COMMIT,file_sha256=LOCK,
        products=visit_ids,valid=target["n"],prior_sha=sha(L/"verified/gate_receipt.json"),scope=reg["purpose"],
        checks={k:sha(O/(k+".json")) for k in products}))
    save(s.INP/"run.json",p)
    stages=[read(L/"input"/(k+".json")) for k in v.STAGES]
    for fields in stages:
        fields.pop("sqlite_run_id")
    stages[0].update(archived_files_verified=files,peak_memory_mib=max(peak,s.peak()),
        reason=f"Original 208/194 timing split retrospective. Separate {len(visit_ids)}-exposure prediction frozen in {COMMIT[:7]} before cutout reads.")
    stages[1]["reason"]+=" Applies to prior samples only. Sparse follow-up assessed separately."
    good=sum(a*b>0 for _,a,b in target["pairs"])
    nd=len(target["dates"])
    stages[2]["reason"]+=(
        f" Independent sparse follow-up {target['n']}/{len(visit_ids)} usable, {good}/{nd} dates agree in sign. "
        f"RMS {target['zero']:.3f} to {target['rms']:.3f} pp. {test['outcome']} with {test['active_blocks']} active blocks, "
        f"exact p={test['adjusted_p']:.6f}, minimum {test['minimum_adjusted_p']:.6f}.")
    stability=read(O/"stability.json")
    fits=stability["fits"]
    best=fits[0]
    free=read(O/"free.json")
    stress=read(O/"stress.json")
    transfer=read(O/"transfer.json")
    st=stages[3]
    bias=max(r["bias_max"] for r in fits)
    nref=len(read(L/"registration_check.json")["refs"])
    leakage=max(m["total"] for m in transfer)
    sensitivity=max(v["max_change"] for a in fits for v in a["phase_checks"])
    locked_max=max(r["any_max"] for r in fits)
    free_max=max(a["maximum"] for a in free)
    check(all(a["wfi08"]["passed"] and a["tie"]["passed"] for a in fits),"localization")
    check(all(m["support"][0]>max(m["support"][3:]) for m in stress["models"]),"neighbor")
    check(set(map(str,stress["neighbors"]))==set(st["required_neighbor_ids"]),"neighbors")
    st["per_detector_dia"][1]=dict(best["wfi08"],detector="WFI08",artificial_source_max_bias_px=bias,
        jackknife_stable=locked_max<=.15)
    st["cross_detector_dia_to_dia"]=dict(best["tie"],from_detector="WFI08",to_detector="WFI09",reference_stars=nref)
    st["reason"]=st["reason"].split("Approximate tie")[0]+(
        f"WFI08 frozen waveform on {stability['observations']} frames gives {best['wfi08']['offset_px']:.3f} px displacement and {best['tie']['offset_px']:.3f} px direct tie. "
        f"Block deletion {stability['original_max']:.3f} to {best['block_max']:.3f} px, alternate PSF injection bias up to {bias:.3f} px. "
        f"WFI08 leakage up to {100*leakage:.3f}% of target for the fixed waveform. Free-phase block sensitivity up to {free_max:.3f} px.")
    fixed=read(O/"fixed.json")["results"][0]
    t=fixed["targets"][0]
    m=fixed["median_absolute"]
    stages[5]["reason"]=(f"Eight original aperture bands retained. In {t['n']} paired F213 frames, widening the sky mask changes the PSF minus aperture gap "
        f"from {t['gap'][0]:+.3f} to {t['gap'][1]:+.3f} AB mag. Median absolute leave-one-out residual for {len(fixed['stars'])} comparison stars "
        f"worsens from {m[0]:.3f} to {m[1]:.3f} mag. No reliable recalibration or secure subtype.")
    # The required free sine/cosine image fit is still unstable. Keep the prior warning.
    st.update(status="WARN",reason=st["reason"]+" Stable only with the waveform fixed. Review free-phase sensitivity.")
    st["per_detector_dia"][1]["jackknife_stable"]=False
    for i,fields in enumerate(stages):
        if not s.stage(i,fields,log):
            break
    s.seal(s.INP)
    data=v.verify(s.INP,O/"verified")
    check(data["run_id"]==BATCH and data["policy_revision"]=="2026.2.3","receipt")
    log("verified","succeeded",batch=BATCH,sha256=sha(O/"verified/gate_receipt.json"))
    docs=read(O/"verified/gate_receipt.json")
    lines=["# Sprint 15 · WFI09-2986","",BATCH+" · v2026.2.3 · "+docs["stage_7_decision"]["tier"],"",
           "| Gate | Result | Evidence |","|---|---|---|"]
    for i,key in enumerate(v.STAGES):
        a=docs[key]
        lines.append(f"| {i} · {key[8:].replace('_',' ')} | {a['status']} | {a.get('reason','')} |")
    excluded=[x for x in read(O/"quality.json") if not x["valid"]]
    check(all(x["nreg"]<3 and x["flag"]&4 for x in excluded),"exclusions")
    size=sum(b[1] for r in read(O/"receipts.json") for b in r["spans"])
    lines.extend(["","## Independent observations","",
        f"MAST returned {read(O/'inventory.json')['n']:,} detector records. Screened 43 previously unused off-epoch F146 products by header and WCS before downloading pixels. Twelve October 24 exposures used EME2000 state vectors outside the supported time conversion. Only the remaining {len(visit_ids)} received 81 × 81 cutouts ({size:,} range bytes excluding metadata). The archive retains header retries, including failed offline attempts.",
        "",f"Local commit {COMMIT} froze one {reg['period_hr']:.8f} h prediction. October WFI07 and December WFI09 sample separate dates outside the November fits. {len(excluded)} images lacked three registration stars and showed jump flags near the predicted core. Usable dates were {', '.join(target['dates'])}.",
        "",f"The daily predicted and observed deviations have a descriptive scale of {target['slope']:.3f}. No rescaling entered the test. The protocol requires at least seven independent active blocks for a single prediction. {sum(x['passed'] for x in sparse.values())}/{len(sparse)} comparison stars passed, with none sufficiently powered to measure specificity. Future confirmation needs a fresh preregistered sample. These points cannot become a new blind test.",
        "","## Measurement sensitivity","",
        f"With the waveform imposed, the largest shift over all deletions and three PSFs was {locked_max:.3f} px. Varying the imposed period across the central interval and 4.2 h gave block shifts up to {sensitivity:.3f} px. With phase free the three maxima were {', '.join(format(a['maximum'],'.3f') for a in free)} px. Registration used {nref} stars. Frozen-template leakage uses the sum of absolute transfer bounds for four neighbors with five-block uncertainty estimates. The bound is conditional on the PSF models and waveform.",
        "",f"The paired F213 aperture changes from {t['ap_mag'][0]:.3f} to {t['ap_mag'][1]:.3f} AB mag on the same frames. This diagnostic and the original all-band fit have different support. Retain the original photometry until independent calibration succeeds.",
        "","## Reproduction","",
        f"Use outputs/roman-verification/{BATCH}/ for the sealed archive. See plan.json, quality.json, sparse.json, stability.json, free.json, stress.json, transfer.json, fixed.json and verified/gate_receipt.json. Each step has a script snapshot and events in progress.sqlite3. The receipt reuses Sprint 14 timing, hygiene and catalog evidence. Only the new sparse temporal prediction was preregistered for Sprint 15.",
        "",f"Offline science used pinned read-only Docker, 1.5 CPUs, 2 GiB including swap, one numerical thread and seed {SEED}. Run bash scripts/run_roman_lmc_sprint15.sh for an offline replay of the grade."])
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
    check(network_disabled()==(job not in ("coverage","headers","long_header","coeff","fetch")),"network")
    check(os.environ["IMAGE"]==old["image"] and SEED==20261213,"identity")
    check(sha(L/"SHA256SUMS")=="d401b16fe95d7d587b33ada9379247b8dde81b9798d39e016048ad1e03c60500","S14 seal")
    O.mkdir(exist_ok=True)
    snap=O/(job+".py")
    shutil.copy(__file__,snap)
    with progress_run(O/"progress.sqlite3","sprint15-"+job) as log:
        log("begin","succeeded",batch=BATCH,code=sha(snap),image=os.environ["IMAGE"],cpu=1.5,memory_gib=2,
            seed=SEED,offline=network_disabled())
        globals()[job](log)
        log("end","succeeded",batch=BATCH,peak_mib=s.peak())
    ledger(O/"progress.sqlite3")
    seal(O)

