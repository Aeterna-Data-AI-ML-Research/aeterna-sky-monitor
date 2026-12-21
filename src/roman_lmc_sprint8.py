"""WFI09 fresh source 2986. Dataset Q colors and cross-epoch timing diagnostics."""
import csv
from collections import Counter
from contextlib import closing
import hashlib
import os
import json
from pathlib import Path
import sqlite3
import sys
from datetime import datetime

import numpy as np

from progress import file_sha256 as sha, network_disabled, progress_run
from roman_lmc_sprint7 import target, checked, rows, read, check, SEED, BATCH
PRIOR = Path("result")
ROOT = "fec77f252870b3b826f7ec9b872087cd89f760e4c52d582c5b34e0173db8d16e"
OUT = Path("sprint8")
DB = OUT/"progress.sqlite3"
BANDS = ("F062","F087","F106","F129","F146","F158","F184","F213")
NEW = tuple(b for b in BANDS if b!="F146")


def save(name,data):
    (OUT/name).write_text(json.dumps(data,default=lambda v:v.tolist(),allow_nan=False,indent=2)+"\n")


def table(name,data):
    with (OUT/name).open("w",newline="") as f:
        w=csv.DictWriter(f,fieldnames=list(data[0]))
        w.writeheader()
        w.writerows(data)


def plan(log):
    s=target()
    foot=rows(checked(PRIOR,"footprints.csv"))
    selected=[dict(r,band=r["filters"][:4]) for r in foot if r["dataset"]=="Q" and
              r["filters"][:4] in NEW and r["nominal"]=="True" and r["visit"].startswith("01006")]
    check(Counter(r["band"] for r in selected)==Counter({k:51 for k in NEW}),"nominal Q counts")
    check(len(set(r["visit"] for r in selected))==len(selected),"duplicates")
    save("plan.json",dict(batch=BATCH,source=s,prior=ROOT,visits=selected,image=os.environ["IMAGE"],
        min_margin=45,side=81,period_h=[6,120],binary_h=[12,240],discovery="M arm 0",test=["M arm 1","Q F146"],
        normalization="separate intercept per observation window; fixed shape, phase, and frequency",
        discovery_baseline="linear trend",max_harmonics=2))
    print("nominal Q",Counter(r["band"] for r in selected))
    log("nominal","succeeded",batch=BATCH,count=len(selected),sha256=sha(OUT/"plan.json"))


def headers(log):
    from concurrent.futures import ThreadPoolExecutor
    import requests
    from roman_lmc_microstamps import RemoteObject,header_tree
    plan_data = read(checked(OUT,"plan.json"))
    check(plan_data["batch"]==BATCH,"batch mismatch")
    q = plan_data["visits"]
    s = target()
    sky = (s["ra_deg"],s["dec_deg"])
    (OUT/"headers").mkdir()
    def probe(r):
        pid = "1006" if r["dataset"]=="Q" else "1018"
        v,det = r["visit"],r["nearest"]
        key = f"r{v}_0001_{det.lower()}_{r["band"].lower()}_cal.asdf"
        url = f"https://stpubdata.s3.us-east-1.amazonaws.com/roman/public/{pid}/L2/{key}"
        errors = []
        for host in (url,url.replace("s3.us-east-1","s3")):
            try:
                with requests.Session() as session:
                    a = RemoteObject(session,host)
                    prefix,w,identity = header_tree(a.read(0,131072))
                check(identity==(v,det,r["band"]),identity)
                center = np.array(w.invert(*sky,with_bounding_box=False),float)
                check(np.isfinite(center).all(),"no WCS inverse")
                margin = float(np.min(np.r_[center,4087-center]))
                path = OUT/"headers"/(v+".asdf")
                path.write_bytes(prefix)
                return dict(r,url=host,etag=a.etag,size=a.size,center=center,margin_px=margin,errors=errors,
                            usable=bool(margin>=45),header_sha256=sha(path))
            except (OSError,ValueError,RuntimeError,requests.RequestException) as exc:
                errors.append(str(exc)[:160])
        return dict(r,usable=False,errors=errors)
    with ThreadPoolExecutor(max_workers=5) as pool:
        result=[]
        for i,r in enumerate(pool.map(probe,q)):
            result.append(r)
            if (i+1)%51==0:
                print("headers",i+1,Counter(a["band"] for a in result if a["usable"]),flush=True)
    save("headers.json",result)
    for b in NEW:
        group=[r for r in result if r["band"]==b]
        n=sum(a["usable"] for a in group)
        log("wcs","succeeded",batch=BATCH,band=b,usable=n,verified=sum("center" in a for a in group))
        check(n>0,b)
    print("headers",Counter((r["band"],r["utc"][:10]) for r in result if r["usable"]))


def pixels(log):
    from concurrent.futures import ThreadPoolExecutor
    import requests
    from roman_lmc_microstamps import RemoteObject
    from roman_lmc_microstamps_transport import read_stamps
    plan = read(checked(OUT,"headers.json"))
    band=sys.argv[1]
    selected = [r for r in plan if r["band"]==band and r["usable"]]
    check(len(selected)>0 and len(set(r["visit"] for r in selected))==len(selected),"header set")
    (OUT/"stamps").mkdir(exist_ok=True)
    def obtain(r):
        v = r["visit"]
        prefix = OUT/"headers"/(v+".asdf")
        check(sha(prefix)==r["header_sha256"] and r["margin_px"]>=45,v)
        check(r["url"].endswith("/1006/L2/r"+v+"_0001_"+r["nearest"].lower()+"_"+band.lower()+"_cal.asdf"),v)
        origin = np.rint(r["center"]).astype(int)-40
        bounds = [(*origin,*(origin+81))]
        count = 0
        errors = []
        for _ in range(2):
            try:
                with requests.Session() as session:
                    remote = RemoteObject(session,r["url"])
                    remote.etag,remote.size = r["etag"],r["size"]
                    def limited(start,length):
                        nonlocal count
                        count += length
                        if count>80*1024**2:
                            raise RuntimeError("per object budget")
                        return remote.read(start,length)
                    arrays = read_stamps(prefix.read_bytes(),limited,r["size"],bounds,read_ahead=1024**2)
                check(all(a.shape==(1,81,81) for a in arrays.values()),v)
                path = OUT/"stamps"/(v+".npz")
                np.savez_compressed(path,origin=origin,**{k:a[0] for k,a in arrays.items()})
                return dict(visit=v,status="ok",requested=count,errors=errors,sha256=sha(path))
            except (OSError,RuntimeError,ValueError,requests.RequestException) as exc:
                errors.append(str(exc)[:150])
                if count>=80*1024**2:
                    break
        return dict(visit=v,status="missing",requested=count,errors=errors)
    results = []
    with ThreadPoolExecutor(max_workers=5) as pool:
        for a in pool.map(obtain,selected):
            results.append(a)
            log("stamp_receipt","succeeded",batch=BATCH,band=band,availability=a["status"],**{k:v for k,v in a.items() if k!="status"})
            if len(results)%25==1 or a["status"]!="ok":
                print(len(results),a,flush=True)
    save(band+".json",results)
    print("cutouts",band,Counter(a["status"] for a in results),sum(a["requested"] for a in results))
    log("pixels","succeeded",batch=BATCH,band=band,acquired=sum(a["status"]=="ok" for a in results),sha256=sha(OUT/(band+".json")))


SCENE = Path("tmp/roman-lmc-discovery/wfi09-fresh_pixels.npz")
MICRO = Path("outputs/roman-lmc-discovery/repeat-audit")


def scene_check():
    p = MICRO.parent/"wfi09-fresh_extraction.json"
    lock=read(checked(PRIOR,"inputs.json"))["sha256"]
    check(sha(p)==lock[str(p)] and sha(SCENE)==read(p)["checkpoint_sha256"],"scene digest")
    return lock


def native(log):
    from roman_lmc_microstamps import header_tree,source_key
    from roman_lmc_microstamps_science import measure_frame
    from roman_visit_precision import differential
    from photutils.psf import ImagePSF
    lock = scene_check()
    path = checked(MICRO,"repeat-micro-acquire_report.json")
    light = checked(MICRO,"microstamp_lightcurves.csv")
    check(sha(light)==lock[str(light)],"prior light curve changed")
    source = "wfi09-fresh-2986"
    report = read(path)
    patch = "wfi09-fresh"
    stars = {source_key(x):x for x in report["points"] if x["patch"]==patch and
             (x["role"]=="reference" or source_key(x)==source)}
    indices = [source]+sorted(set(stars)-{source})
    check(source in stars and len(indices)>=6,"references")
    with np.load(SCENE) as z:
        models={patch:[ImagePSF(z[k],oversampling=4) for k in ("fitted","truth")]}
    schedule = sorted(report["results"],key=lambda x:x["utc"])
    arm = {x["visit"]:int(x["arm"]) for x in rows(checked(PRIOR,"M_series.csv"))}
    check(len(schedule)==len(set(r["visit"] for r in schedule))==438,"M schedule")
    raw = np.full((len(schedule),len(indices),3),np.nan)
    digest = {}
    for i,r in enumerate(schedule):
        v=r["visit"]
        stamp=Path("native")/(v+".npz")
        header=Path("tmp/roman-lmc-discovery/repeat-audit/micro-headers")/(v+".asdf")
        check(sha(stamp)==r["stamp_sha256"] and sha(header)==r["header_sha256"],v)
        digest[v]=[r["header_sha256"],r["stamp_sha256"]]
        _,wcs,ident=header_tree(header.read_bytes())
        check(ident==(v,"WFI09","F146"),v)
        which=[j for j,k in enumerate(r["keys"]) if k in stars]
        with np.load(stamp) as z:
            cropped={k:z[k][which] for k in ("origins","data","err","dq")}
        values=measure_frame(cropped,wcs,[r["keys"][j] for j in which],stars,models)
        for k,val in values.items():
            raw[i,indices.index(k)]=val
        if (i+1)%100==0:
            print("native M",i+1,flush=True)
    train=np.flatnonzero([arm.get(r["visit"])==0 for r in schedule])
    refs=np.arange(1,len(indices))
    f,e,_=differential(raw,refs,train,True)
    level=np.nanmedian(f[train,0])
    check(level>0 and np.isfinite(level),"M common scale")
    f,e=f[:,0]/level,e[:,0]/level
    valid=np.isfinite(f+e)&(e>0)
    data=[]
    for j,r in enumerate(schedule):
        v=r["visit"]
        data.append(dict(visit=v,utc=r["utc"],arm=arm.get(v,-2),segment=r["segment"],
            valid=bool(valid[j]),references=int(np.isfinite(raw[j,1:,0]).sum()),
            flux=f[j] if valid[j] else None,error=e[j] if valid[j] else None))
    summary = Counter(a["arm"] for a in data if a["valid"])
    print("M valid",summary,"ensemble",len(refs))
    check(summary[0]>=150 and summary[1]>=150,"insufficient M re-extraction")
    table("M_native.csv",data)
    np.savez_compressed(OUT/"M_measurements.npz",source=indices,rates=raw)
    save("M_inputs.json",dict(stamps=digest,scene=sha(SCENE),manifest=sha(path),level=level))
    log("native_M","succeeded",batch=BATCH,refs=len(refs),measured=int(valid.sum()),sha256=sha(OUT/"M_native.csv"))

def ab(f):
    return -2.5*np.log10(f/3.631e9) if f>0 else None


def color_photometry(log):
    import asdf
    import warnings
    from scipy.spatial import cKDTree
    from roman_lmc_sprint5_pixels import reference_shift
    from roman_lmc_source_820_q import flux_with_sky_mask
    scene_check()
    with np.load(SCENE) as z:
        sky=z["sky"].T
        s=read(OUT/"plan.json")["source"]
        np.testing.assert_allclose(sky[2986],[s["ra_deg"],s["dec_deg"]],atol=1e-8,rtol=0)
        sep=(sky-sky[2986])*[np.cos(np.deg2rad(s["dec_deg"]))*3600/.11,3600/.11]
        nearest=cKDTree(sep).query(sep,k=2)[0][:,1]
        dist=np.linalg.norm(sep,axis=1)
        refs=np.flatnonzero((dist>10)&(dist<29)&(nearest>=4)&~z["saturated"].astype(bool))
        ids=np.r_[2986,refs]
        field=sky[dist<44]
    products=[]
    summaries=[]
    segments=[]
    for band in BANDS:
        root=PRIOR if band=="F146" else OUT
        plan={r["visit"]:r for r in read(checked(root,"headers.json")) if r["usable"]}
        obs=read(checked(root,"stamps.json" if root==PRIOR else band+".json"))
        obs=sorted([r for r in obs if r["status"]=="ok"],key=lambda r:plan[r["visit"]]["utc"])
        check(len(obs)==len(set(r["visit"] for r in obs))==49,band+" stamps")
        flux=np.full((len(obs),len(ids),3),np.nan)
        formal=np.full_like(flux,np.nan)
        info=[]
        for i,r in enumerate(obs):
            v=r["visit"]
            h=plan[v]
            stamp=root/"stamps"/(v+".npz")
            header=root/"headers"/(v+".asdf")
            check(sha(header)==h["header_sha256"] and sha(stamp)==r["sha256"],v)
            with np.load(stamp) as z:
                im,err,dq,origin=[z[k] for k in ("data","err","dq","origin")]
            with asdf.open(header,lazy_load=True) as f:
                meta=f["roman"]["meta"]
                p=meta["photometry"]
                factor=float(p["conversion_megajanskys"])*float(p["pixel_area"])*1e12
                cal=float(p["conversion_megajanskys_uncertainty"])/float(p["conversion_megajanskys"])
                check(str(meta["instrument"]["optical_element"])==band and factor>0 and cal>=0,v)
                xy=np.array(meta["wcs"].invert(*np.concatenate([sky[ids],field]).T,with_bounding_box=False)).T-origin
            mask=(dq!=0)|~np.isfinite(im+err)|(err<=0)
            with warnings.catch_warnings(record=True) as ws:
                offsets=[a for c in xy[1:len(ids)] if (a:=reference_shift(im,mask,c)) is not None]
            row=dict(band=band,visit=v,utc=h["utc"],detector=h["nearest"],factor_uJy=factor,cal_frac=cal,
                registration=len(offsets),centroid_warnings=len(ws),dx=None,dy=None,loss3=None)
            info.append(row)
            if len(offsets)<3:
                continue
            shift=np.median(offsets,axis=0)
            row.update(dx=shift[0],dy=shift[1])
            xy+=shift
            for j,c in enumerate(xy[:len(ids)]):
                for k,radius in enumerate((3.,4.,6.)):
                    if k==2 and nearest[ids[j]]<=7.2:
                        continue
                    a=flux_with_sky_mask((im,err,dq,mask,None),c,radius,xy[len(ids):])
                    if a is not None:
                        flux[i,j,k],formal[i,j,k]=np.array(a[:2])*factor
                        if j==k==0:
                            row["loss3"]=a[2]
        growth={}
        for j in range(1,len(ids)):
            good=flux[:,j,2]>12*formal[:,j,2]
            ratios=flux[good,j,:2]/flux[good,j,2,None]
            good=((ratios>.48)&(ratios<1.05)).all(axis=1)
            if good.sum()>=3:
                growth[str(ids[j])]=np.median(ratios[good],axis=0)
        growth_ok=len(growth)>=4
        g=np.array(list(growth.values()))
        corr=np.median(g,axis=0) if growth_ok else np.ones(2)
        systematic=1.4826*np.median(abs(g-corr),axis=0)/corr if growth_ok else None
        # Ensemble rates are calibrated only within this filter. Preserve its absolute median.
        control=flux[:,1:,0]
        keep=(control>8*formal[:,1:,0]).sum(axis=0)>=len(obs)//2+1
        check(keep.sum()>=3,band+" comparison pool")
        rat=control[:,keep]/np.nanmedian(control[:,keep],axis=0)
        usable=np.isfinite(rat).sum(axis=1)>=3
        level=np.full(len(obs),np.nan)
        level[usable]=np.nanmedian(rat[usable],axis=1)
        level/=np.nanmedian(level)
        check((level[usable]>0).all(),"nonpositive ensemble")
        f=flux[:,0,:2]/level[:,None]/corr
        e=formal[:,0,:2]/level[:,None]/corr
        times=np.array([datetime.fromisoformat(r["utc"]).timestamp()/3600 for r in info])
        passes=1+np.r_[0,np.cumsum(np.diff(times)>2)]
        check(set(passes)=={1,2},band+" two sequences")
        for i,row in enumerate(info):
            row["sequence"]=int(passes[i])
            row.update(ensemble=level[i],flux3_native_uJy=flux[i,0,0],flux3_uJy=f[i,0],error3_uJy=e[i,0],
                       flux4_uJy=f[i,1],error4_uJy=e[i,1],ab_mag=ab(f[i,0]))
            products.append({k:None if isinstance(x,float) and not np.isfinite(x) else x for k,x in row.items()})
        np.savez_compressed(OUT/(band+"_apertures.npz"),ids=ids,visit=[a["visit"] for a in obs],uJy=flux,error_uJy=formal)
        save(band+"_growth.json",growth)
        good=np.isfinite(f[:,0])
        paired=good&np.isfinite(f[:,1])
        check(good.sum()>=10 and paired.sum()>=5,band+" insufficient coverage")
        med=np.median(f[good,0])
        check(med>0,band+" no detection")
        alt=np.median(f[paired,1])/np.median(f[paired,0])
        cal=max(a["cal_frac"] for a in info)
        err=1.253*np.linalg.norm(e[good,0])/good.sum()/med
        # Retain calibration and PSF terms in full, with 7% floor as in the 820 analysis.
        frac=np.linalg.norm([err,cal,.07,systematic[0] if growth_ok else 0,alt-1])
        nights=passes
        byday={day:f[(nights==day)&good,0] for day in sorted(set(nights))}
        check(len(byday)==2 and min(map(len,byday.values()))>=3,band+" night support")
        a,b=byday.values()
        for seq in (1,2):
            ix=np.flatnonzero((passes==seq)&good)
            row=dict(band=band,sequence=seq,utc_start=info[ix[0]]["utc"],utc_end=info[ix[-1]]["utc"],
                     visits=len(ix),median_uJy=np.median(f[ix,0]),delta_first_last5_pct=None,
                     aperture4_delta_pct=None)
            if len(ix)>=10:
                row["delta_first_last5_pct"]=100*(np.median(f[ix[-5:],0])/np.median(f[ix[:5],0])-1)
                ix4=ix[paired[ix]]
                if len(ix4)>=10:
                    row["aperture4_delta_pct"]=100*(np.median(f[ix4[-5:],1])/np.median(f[ix4[:5],1])-1)
            segments.append(row)
        q16,q84=np.percentile(f[good,0],[16,84])
        result=dict(band=band,measured=int(good.sum()),n_first=len(a),n_second=len(b),growth_stars=len(growth),
            radius_ref_px=6 if growth_ok else 3,reference_count=int(keep.sum()),growth3=corr[0],
            cal_frac=cal,formal_frac=err,growth_frac=systematic[0] if growth_ok else None,
            median_uJy=med,ab_mag=ab(med),err_mag=2.5/np.log(10)*frac,
            aperture_delta_mag=-2.5*np.log10(alt),ab_first=ab(np.median(a)),ab_second=ab(np.median(b)),
            visit_halfwidth_mag=1.25*np.log10(q84/q16) if q16>0 else None)
        summaries.append(result)
        print("Q",band,len(a),len(b),"growth",len(growth),"AB",round(ab(med),4),flush=True)
        log("band_photometry","succeeded",batch=BATCH,**result)
    colors=[]
    for i,x in enumerate(summaries):
        for y in summaries[i+1:]:
            colors.append(dict(color=x["band"]+"-"+y["band"],ab=x["ab_mag"]-y["ab_mag"],
                err_mag=np.hypot(x["err_mag"],y["err_mag"]),first=x["ab_first"]-y["ab_first"],
                second=x["ab_second"]-y["ab_second"],same_radius=x["radius_ref_px"]==y["radius_ref_px"]))
    table("photometry.csv",products)
    table("bands.csv",summaries)
    table("sequences.csv",segments)
    table("colors.csv",colors)
    return summaries,colors


def centered(x,groups):
    out=x.copy()
    for g in np.unique(groups):
        i=groups==g
        out[i]-=out[i].mean(axis=0)
    return out


def wave(t,f):
    a=2*np.pi*t*f
    return np.column_stack([np.sin(a),np.cos(a),np.sin(2*a),np.cos(2*a)])


def eclipse(d,w):
    return -np.exp(-.5*((d-np.rint(d))/w)**2)


def predict(t,m):
    if m["family"]=="linear":
        return t*m["slope"]
    if m["family"]=="pulsation":
        return wave(t,m["frequency"])@np.array(m["coefficients"])
    phase=t*m["frequency"]-m["phase"]
    return sum(d*eclipse(phase-p,m["width"]) for d,p in zip(m["depth"],[0,.5]))


def fit_grid(t,y,g,family,short=False):
    # Uniform frequency grid. Bound the unseen part of a harmonic cycle and
    # use constrained least squares on the two eclipse depths at every trial.
    z=centered(y,g)
    ss=z@z
    span=np.ptp(t)
    output=[]
    if family=="linear":
        k=centered(t,g)
        slope=k@z/(k@k)
        return [dict(family=family,slope=slope,sse=np.sum((z-k*slope)**2))]
    puls=family=="pulsation"
    lo,hi=(1/120,1/6) if puls else (1/240,1/12)
    if short:
        lo,hi=(1/6,1/3) if puls else (1/12,1/6)
    count=int(np.ceil(span*(hi-lo)*(32 if puls else 96)))+1
    for f in np.linspace(lo,hi,count):
        if puls:
            x=centered(wave(t,f),g)
            c=np.linalg.lstsq(x,z,rcond=None)[0]
            full=wave(np.arange(256)/256,1.)@c
            if full.min()<=-1 or full.max()>1:
                continue
            output.append(dict(family=family,frequency=f,period_h=1/f,coefficients=c,
                               sse=np.sum((z-x@c)**2),peak_to_peak=np.ptp(full)))
            continue
        phases=np.arange(64)/128
        p=t[:,None]*f-phases
        best=None
        for w in (.02,.04,.08,.12):
            a=centered(eclipse(p,w),g)
            b=centered(eclipse(p-.5,w),g)
            aa=np.maximum((a*a).sum(axis=0),1e-18)
            bb=np.maximum((b*b).sum(axis=0),1e-18)
            cross=(a*b).sum(axis=0)
            az,bz=z@a,z@b
            det=aa*bb-cross**2
            u=(az*bb-bz*cross)/np.maximum(det,1e-20)
            v=(bz*aa-az*cross)/np.maximum(det,1e-20)
            # Interior optimum or one of the four edges of the unit square.
            o=np.ones_like(u)
            d1=np.clip(np.vstack((u,0*o,o,az/aa,(az-cross)/aa)),0,1)
            d2=np.clip(np.vstack((v,bz/bb,(bz-cross)/bb,0*o,o)),0,1)
            score=ss-2*(az*d1+bz*d2)+aa*d1**2+bb*d2**2+2*cross*d1*d2
            i,j=np.unravel_index(np.argmin(score),score.shape)
            if best is None or score[i,j]<best["sse"]:
                best=dict(family=family,frequency=f,period_h=1/f,phase=phases[j],width=w,
                          depth=[d1[i,j],d2[i,j]],sse=score[i,j])
        output.append(best)
    check(len(output)>0,family)
    output.sort(key=lambda x:x["sse"])
    distinct=[]
    for m in output:
        if all(abs(m["frequency"]-q["frequency"])>=1/span for q in distinct):
            distinct.append(m)
            if len(distinct)==10:
                break
    return distinct


def score(t,y,g,m):
    z=centered(y,g)
    p=centered(predict(t,m),g)
    err=z-p
    rms=lambda x:100*np.sqrt(np.mean(x*x))
    b=np.floor((t-t.min())*2).astype(int)
    gains=np.bincount(b,weights=z*z-err*err)[np.unique(b)]
    return dict(n=len(t),span_h=np.ptp(t),constant_rms_pp=rms(z),model_rms_pp=rms(err),
                corr=np.corrcoef(z,p)[0,1] if np.std(p)>1e-10 else None,
                blocks_30min=len(gains),improved_blocks=int((gains>0).sum()))


def timing(log):
    m=rows(checked(OUT,"M_native.csv"))
    old=rows(checked(PRIOR,"M_series.csv"))
    q=[r for r in rows(checked(PRIOR,"Q_series.csv")) if r["valid"]=="True" and float(r["radius"])==3.]
    origin=datetime.fromisoformat(m[0]["utc"])
    def hour(row):
        return (datetime.fromisoformat(row["utc"])-origin).total_seconds()/3600
    segments={r["visit"]:r["segment"] for r in m}
    def series(rs,col,offset,groups):
        return (np.array([hour(r) for r in rs]),np.array([float(r[col])+offset for r in rs]),
                np.array([groups(r) for r in rs]))
    allq=rows(OUT/"photometry.csv")
    tests={}
    for band in BANDS:
        rs=[r for r in allq if r["band"]==band and r["flux3_uJy"]]
        x,y,g=series(rs,"flux3_uJy",0,lambda r:r["sequence"])
        tests[band]=(x,y/np.median(y),g)
    # The non-F146 sequences supply a second check, including changes between
    # the two dates. A shared fractional waveform is a diagnostic assumption.
    different=tuple(np.concatenate([tests[b][j] if j<2 else np.repeat(b,len(tests[b][0]))
                                    for b in NEW]) for j in range(3))
    trials=[]
    folds=[]
    for mode,source in [("common",m),("segmented",old)]:
        data={}
        samples=[]
        for arm in ["0","1"]:
            rs=[r for r in source if r["arm"]==arm and r.get("valid","True")=="True"]
            samples.extend(r["visit"] for r in rs)
            data["M"+arm]=series(rs,"flux",int(mode=="segmented"),
                lambda r:"M"+arm if mode=="common" else "S"+segments[r["visit"]]+"-"+arm)
        check(len(samples+q)==len(set(samples+[r["visit"] for r in q])),"visit overlap")
        check(max(data["M0"][0])<min(data["M1"][0])-.5,"chronology")
        for day in sorted(set(r["utc"][:10] for r in q)):
            data["Q"+day[8:]]=series([r for r in q if r["utc"][:10]==day],"relative_flux",0,lambda r:day)
        def combine(keys):
            return tuple(np.concatenate([data[k][i] for k in keys]) for i in range(3))
        for scope,keys in [("discovery",["M0"]),("late",["M0","M1"]),("joint",list(data))]:
            t,y,g=combine(keys)
            for family in ["linear","pulsation","binary"]:
                if scope!="discovery" and family=="linear":
                    continue
                aliases=fit_grid(t,y,g,family)
                model=aliases[0]
                stats=score(t,y,g,model)
                check(abs((stats["model_rms_pp"]/100)**2*len(y)-model["sse"])<1e-7,"SSE replay")
                predictions={k:score(*v,model) for k,v in data.items()}
                multi={}
                if scope!="joint" and family!="linear":
                    multi={k:score(*v,model) for k,v in tests.items()}
                    multi["seven"]=score(*different,model)
                if scope=="joint":
                    multi["seven"]=score(*different,model)
                trials.append(dict(reduction=mode,scope=scope,family=family,fit=stats,
                    aliases=aliases,windows=predictions,other_apertures=multi))
                print(mode,scope,family,round(model.get("period_h",0),4),
                    [round(v["model_rms_pp"],3) for v in predictions.values()],flush=True)
                if mode=="common":
                    for k,(ti,yi,gi) in data.items():
                        for tt,yy,pp in zip(ti,centered(yi,gi),centered(predict(ti,model),gi)):
                            folds.append(dict(scope=scope,model=family,window=k,hour=tt,
                                observed=yy,predicted=pp,residual=yy-pp))
    table("predictions.csv",folds)
    save("timing.json",dict(origin_utc=origin.isoformat(),trials=trials))
    log("long_period","succeeded",batch=BATCH,models=len(trials),sha256=sha(OUT/"timing.json"))
    return trials


def model_check(log):
    # Verify phase conventions, independent eclipse depths, and shift invariance.
    t=np.linspace(0,72,217)
    g=(t>=36).astype(int)
    examples=[dict(family="pulsation",frequency=1/9,coefficients=[.05,-.1,.025,.02]),
              dict(family="binary",frequency=1/18,width=.04,phase=.125,depth=[.30,.10])]
    for truth in examples:
        y=predict(t,truth)+1.+.12*g
        got=fit_grid(t,y,g,truth["family"])[0]
        result=score(t,y,g,got)
        check(abs(got["frequency"]-truth["frequency"])<.001 and result["model_rms_pp"]<1.,
              "model self-check: "+truth["family"])
        check(score(t,y,g,truth)["model_rms_pp"]<1e-9,"zero residual")
        log("synthetic_check","succeeded",batch=BATCH,family=truth["family"],
            input_period_h=1/truth["frequency"],grid_h=got["period_h"],rms_pp=result["model_rms_pp"])


def colors(log):
    color_photometry(log)


def analysis(log):
    import tarfile
    model_check(log)
    trials=timing(log)
    summary=[]
    for r in trials:
        best=r["aliases"][0]
        summary.append(dict(reduction=r["reduction"],scope=r["scope"],family=r["family"],
            period_h=best.get("period_h"),fit_rms_pp=r["fit"]["model_rms_pp"],
            **{k+"_rms_pp":m["model_rms_pp"] for k,m in r["windows"].items()},
            seven_rms_pp=r["other_apertures"].get("seven",{}).get("model_rms_pp")))
    table("models.csv",summary)
    check(len(rows(OUT/"bands.csv"))==8 and len(rows(OUT/"colors.csv"))==28,"color output")
    check(len(trials)==14,"model output")
    # Compact the scratch-only files, then recheck the tar members against the input seal.
    paths=sorted(p for d in ("headers","stamps") for p in (OUT/d).iterdir())
    product=OUT/"native_Q.tar"
    with tarfile.open(product,"w") as f:
        for path in paths:
            f.add(path,arcname=str(path.relative_to(OUT)))
    with tarfile.open(product) as f:
        check(len(f.getmembers())==len(paths),"missing native files")
        for p in paths:
            name=str(p.relative_to(OUT))
            check(hashlib.sha256(f.extractfile(name).read()).hexdigest()==sha(p),name)
    for p in paths:
        p.unlink()
    for d in ("headers","stamps"):
        (OUT/d).rmdir()
    log("sealed_inputs","succeeded",batch=BATCH,count=len(paths),sha256=sha(product))
    print("seven-band predicted RMS",[(r["scope"],r["family"],round(r["other_apertures"]["seven"]["model_rms_pp"],3))
         for r in trials if r["reduction"]=="common" and r["family"]!="linear"])

def harmonic(log):
    """Post-hoc check for a dominant second harmonic of the long-period fit."""
    base=read(checked(OUT,"timing.json"))
    epoch=datetime.fromisoformat(base["origin_utc"])
    rows_q=rows(checked(OUT,"photometry.csv"))
    other={}
    for band in NEW:
        rs=[r for r in rows_q if r["band"]==band and r["flux3_uJy"]]
        t=np.array([(datetime.fromisoformat(r["utc"])-epoch).total_seconds()/3600 for r in rs])
        y=np.array([float(r["flux3_uJy"]) for r in rs])
        other[band]=(t,y/np.median(y),np.repeat(band,len(rs)))
    pooled=tuple(np.concatenate([a[i] for a in other.values()]) for i in range(3))
    other["pooled"]=pooled
    prediction=rows(checked(OUT,"predictions.csv"))
    series={}
    for k in ("M0","M1","Q09","Q10"):
        rs=[r for r in prediction if r["scope"]=="joint" and r["model"]=="pulsation" and r["window"]==k]
        series[k]=(np.array([float(r["hour"]) for r in rs]),np.array([float(r["observed"]) for r in rs]),
                   np.repeat(k,len(rs)))
    result=[]
    sub=[]
    for scope in ("discovery","joint"):
        t,y,g=series["M0"] if scope=="discovery" else tuple(np.concatenate([a[i] for a in series.values()]) for i in range(3))
        long=next(m["aliases"][0] for m in base["trials"] if m["reduction"]=="common" and
                  m["scope"]==scope and m["family"]=="pulsation")
        short=fit_grid(t,y,g,"pulsation",short=True)
        binary=fit_grid(t,y,g,"binary",short=True)
        sinus=[]
        for freq in np.linspace(1/6,1/3,int(np.ceil(np.ptp(t)*64/6))+1):
            x=centered(wave(t,freq)[:,:2],g)
            c=np.linalg.lstsq(x,y,rcond=None)[0]
            sinus.append(dict(family="pulsation",frequency=freq,period_h=1/freq,coefficients=np.r_[c,0.,0.],
                              sse=np.sum((y-x@c)**2)))
        unique=[]
        for m in sorted(sinus,key=lambda a:a["sse"]):
            if all(abs(m["frequency"]-q["frequency"])>.8/np.ptp(t) for q in unique):
                unique.append(m)
            if len(unique)==8:
                break
        for kind,aliases in (("single",unique),("two_harmonics",short),("eclipses",binary),("long_wave",[long])):
            model=aliases[0]
            windows={k:score(*v,model) for k,v in series.items()}
            cross={k:score(*v,model) for k,v in other.items()}
            result.append(dict(scope=scope,kind=kind,fit=score(t,y,g,model),model=model,
                               windows=windows,unfitted_bands=cross))
            for j,a in enumerate(aliases):
                sub.append(dict(scope=scope,family=kind,rank=j+1,period_h=a["period_h"],
                    rms_pp=score(t,y,g,a)["model_rms_pp"],seven_rms_pp=score(*pooled,a)["model_rms_pp"]))
            print(scope,kind,"period",round(model["period_h"],5),"fit, M1, Q09, Q10, seven",
                  [round(float(v["model_rms_pp"]),3) for v in [score(t,y,g,model),windows["M1"],
                     windows["Q09"],windows["Q10"],cross["pooled"]]],flush=True)
    # Contrast at the two minima of the dominant second harmonic, with conditional
    # cluster-sandwich errors. No correction for selecting frequency or morphology.
    x=centered(wave(t,long["frequency"]),g)
    c=np.linalg.lstsq(x,y,rcond=None)[0]
    phase=(1.5*np.pi-np.arctan2(c[3],c[2]))/2
    h=np.array([2*np.sin(phase),2*np.cos(phase),0.,0.])
    influences=(y-x@c)*(x@np.linalg.solve(x.T@x,h))
    err={}
    for minutes in (30,60):
        labels=np.floor((t-t.min())*60/minutes).astype(int)
        err[str(minutes)]=100*np.linalg.norm(np.bincount(labels,weights=influences))
    contrast=dict(period_h=long["period_h"],fundamental_pp=100*np.linalg.norm(c[:2]),
        harmonic_pp=100*np.linalg.norm(c[2:]),alternating_pp=100*h@c,cluster_error_pp=err)
    print("contrast",contrast)
    table("short_aliases.csv",sub)
    save("harmonic.json",dict(contrast=contrast,results=result))
    log("harmonic_check","succeeded",batch=BATCH,models=len(result),sha256=sha(OUT/"harmonic.json"))


def audit(log):
    from roman_visit_precision import differential
    data=read(checked(OUT,"harmonic.json"))
    joint={r["kind"]:r["model"] for r in data["results"] if r["scope"]=="joint"}
    epoch=datetime.fromisoformat(read(checked(OUT,"timing.json"))["origin_utc"])
    def hours(rs):
        return np.array([(datetime.fromisoformat(r["utc"])-epoch).total_seconds()/3600 for r in rs])
    phot=rows(checked(OUT,"photometry.csv"))
    q=[]
    corrected=[]
    for band in NEW:
        rs=[r for r in phot if r["band"]==band and r["flux3_uJy"]]
        t=hours(rs)
        f=np.array([float(r["flux3_uJy"]) for r in rs])
        q.append((t,f/np.median(f),np.repeat(band,len(t))))
        row=dict(band=band,raw=ab(np.median(f)))
        for name in ["two_harmonics","eclipses"]:
            model=joint[name]
            mean=predict(np.arange(2048)*model["period_h"]/2048,model).mean()
            response=1+predict(t,model)-mean
            check(response.min()>0,band)
            row[name]=ab(np.median(f/response))
        corrected.append(row)
    table("phase_sensitivity.csv",corrected)
    tq,yq,gq=[np.concatenate([a[j] for a in q]) for j in range(3)]
    # A Q-only frequency search. Exclude F146 entirely. Center each band separately.
    profiles=[]
    for drop in ["none",*NEW]:
        i=gq!=drop
        models=[]
        for short in (True,False):
            models.extend(fit_grid(tq[i],yq[i],gq[i],"pulsation",short=short))
        best=min(models,key=lambda m:m["sse"])
        amp=np.linalg.norm(np.array(best["coefficients"]).reshape(2,2),axis=1)
        profiles.append(dict(excluded=drop,period_h=best["period_h"],dominant_h=best["period_h"]/(1+np.argmax(amp)),
            fundamental_pp=100*amp[0],harmonic_pp=100*amp[1],**score(tq[i],yq[i],gq[i],best)))
    table("Q_only.csv",profiles)
    print("Q only",profiles[0],flush=True)
    print("Q omissions",[round(float(r["dominant_h"]),4) for r in profiles[1:]])
    native=rows(checked(OUT,"M_native.csv"))
    tm=hours(native)
    with np.load(checked(OUT,"M_measurements.npz")) as z:
        raw,ids=z["rates"],z["source"]
    arm=np.array([int(r["arm"]) for r in native])
    comparison=[]
    for j,k in enumerate(ids):
        refs=[i for i in range(1,len(ids)) if i!=j]
        f,e,_=differential(raw,refs,np.flatnonzero(arm==0),True)
        sample=f[:,j]/np.nanmedian(f[arm==0,j])
        good=np.isfinite(sample)&np.isfinite(e[:,j])&(e[:,j]>0)&(arm>=0)
        check(good.sum()>20,str(k))
        x=centered(wave(tm[good],joint["two_harmonics"]["frequency"]),arm[good])
        y=centered(sample[good],arm[good])
        c=np.linalg.lstsq(x,y,rcond=None)[0]
        comparison.append(dict(source=str(k),n=int(good.sum()),fundamental_pp=100*np.linalg.norm(c[:2]),
            harmonic_pp=100*np.linalg.norm(c[2:]),rms_pp=100*np.std(y),
            residual_pp=100*np.std(y-x@c)))
    table("M_comparisons.csv",comparison)
    log("reference_check","succeeded",batch=BATCH,sha256=sha(OUT/"M_comparisons.csv"),count=len(ids)-1)
    log("independent_bands","succeeded",batch=BATCH,sha256=sha(OUT/"Q_only.csv"),n=len(tq))
    print("M amplitudes",[round(float(r["fundamental_pp"]),3) for r in comparison])


def run(job, func):
    check(network_disabled()==(job!="headers" and job not in NEW),"network mode")
    check(sha(PRIOR/"SHA256SUMS")==ROOT,"prior changed")
    OUT.mkdir(exist_ok=True)
    with progress_run(DB,"sprint8-"+job) as log:
        log("begin","succeeded",batch=BATCH,code_sha256=sha(Path(__file__)),seed=SEED)
        func(log)
    with closing(sqlite3.connect(DB)) as db:
        check(db.execute("pragma integrity_check").fetchall()==[("ok",)] and
              not db.execute("pragma foreign_key_check").fetchall(),"SQLite")
        check(db.execute("select distinct status from runs").fetchall()==[("succeeded",)],"ledger")
    sums=OUT/"SHA256SUMS"
    sums.write_text("".join(f"{sha(p)}  {p.relative_to(OUT)}\n" for p in sorted(OUT.rglob("*")) if p.is_file() and p!=sums))


if __name__=="__main__":
    name=sys.argv[1]
    run(name,globals()["pixels" if name in NEW else name])

