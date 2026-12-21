"""Prospective missing-minimum prediction test. Acquisition and science run separately."""
import csv
import json
import hashlib
import os
import sys
import sqlite3
import resource
from contextlib import closing
from datetime import datetime, timezone
from pathlib import Path
import numpy as np

from progress import progress_run, network_disabled, file_sha256 as sha
from roman_lmc_sprint7 import rows, check, read, SEED, BATCH
from roman_lmc_microstamps import header_tree, source_key, RemoteObject, filename
from roman_lmc_sprint9 import surfaces, contact_curve, predict_contact, center

OUT=Path("sprint11")
DB=OUT/"progress.sqlite3"
REG=OUT/"preregistration.json"
M=Path("sprint8")
S=Path("sprint9")
T=Path("out")
UID="wfi09-fresh-2986"
H=Path("outputs/roman-lmc-180283-review/20261212T140500Z/headers")
A=Path("outputs/roman-lmc-discovery/repeat-audit/repeat-micro-acquire_report.json")
SCENE=Path("tmp/roman-lmc-discovery/wfi09-fresh_pixels.npz")
EXISTING=SCENE.parent/"confirmation/targets/wfi09-fresh-2986_light_curve.csv"
MODELS=("contact","wave3","wave2")
LOCK="24069867f06ae903124611bff8a1740427d78f897a9389c8991852bf9e12e504"


def save(p,x):
    p.write_text(json.dumps(x,allow_nan=False,indent=2,default=lambda a:a.tolist())+"\n")


def seal(folder):
    manifest=folder/"SHA256SUMS"
    manifest.write_text("".join(f"{sha(f)}  {f.relative_to(folder)}\n" for f in sorted(folder.rglob("*"))
        if f.is_file() and f!=manifest))


def integrity(db):
    with closing(sqlite3.connect(db.resolve().as_uri()+"?mode=ro&immutable=1",uri=True)) as c:
        check(c.execute("pragma integrity_check").fetchall()==[("ok",)] and
              not c.execute("pragma foreign_key_check").fetchall(),"sqlite integrity")


def points():
    p={source_key(r):r for r in read(A)["points"] if r["patch"]=="wfi09-fresh" and
       (source_key(r)==UID or r["role"]=="reference")}
    return {k:p[k] for k in [UID]+sorted(set(p)-{UID})}


def header(v):
    path=H/(v+".asdf")
    return path if path.exists() else SCENE.parent/"repeat-audit/micro-headers"/path.name


def forecasts(times):
    fit=read(S/"parameters.json")["fit"]
    p=fit["contact"]
    curve=contact_curve(surfaces(p["q"],48),p["inclination"],120)[:,:,int(p["gravity_exponent"]*4)]
    def model(u):
        r={"contact":predict_contact(u,curve,p["phase"],p["brightness_ratio"],p["dilution"])}
        for k in (2,3):
            a=2*np.pi*u/4.2
            X=np.column_stack([f(j*a) for j in range(1,k+1) for f in (np.cos,np.sin)])
            r["wave"+str(k)]=X@fit["wave"+str(k)]["coefficients"]
        return r
    train=[r for r in rows(S/"predictions.csv") if r["window"]=="M0"]
    u=np.array([float(r["time_hr"]) for r in train])
    old=model(u)
    for k in MODELS:
        np.testing.assert_allclose(center(old[k]),[float(r[k]) for r in train],rtol=0,atol=1e-8)
    return {k:100*(y-old[k].mean()) for k,y in model(np.array(times)).items()}


def freeze(log):
    from astropy.coordinates import SkyCoord
    from astropy.time import Time
    import re
    from datetime import timedelta
    prior=read(T/"input/run.json")
    ref=rows(S/"visits.csv")
    origin=datetime.fromisoformat(ref[0]["utc"])
    ps=read(T/"positions.json")
    clock=lambda v:datetime.fromisoformat(ps[v]["mid"]).replace(tzinfo=timezone.utc)
    zero=clock(ref[0]["visit"])
    window=read(T/"windows.json")["minima"][1]
    vs=sorted(v for v in ps if not ps[v]["local"] and
              abs((clock(v)-zero).total_seconds()/3600-window["hour"])<=.504)
    check(vs==["0101802001001001"+str(i) for i in range(145,176)],"window")
    check(set(vs).isdisjoint({a["visit"] for a in rows(M/"M_native.csv")}),"train/test leak")
    seen={r["visit"] for r in rows(EXISTING)}&set(vs)
    check(seen=={vs[-3]},"earlier data")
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
            t_hr=t,phase_84_bjd=((bj-bj0)*24/8.4)%1,header_sha256=sha(path),origins=xy,primary=v not in seen))
    pred=forecasts([a["t_hr"] for a in plan])
    for i,r in enumerate(plan):
        r["expected_pp"]={k:p[i] for k,p in pred.items()}
    lock=dict(batch=BATCH,target=UID,icrs=coords,previous_receipt=sha(T/"verified/gate_receipt.json"),
        freeze_utc=datetime.now(timezone.utc).isoformat(),image=os.environ["IMAGE"],seed=SEED,
        code=sha(Path(__file__)),versions={str(f):sha(f) for f in (SCENE,A,EXISTING,M/"SHA256SUMS",S/"SHA256SUMS",T/"SHA256SUMS")},
        params=read(S/"parameters.json")["fit"],periods_hr=[8.4,4.2],origin_mid_utc=zero.isoformat(),origin_bjd_tdb=bj0,
        clock="Frozen Sprint 9 elapsed UTC, identical exposures. BJD phase recorded relative to same first midpoint.",
        stars=list(stars),visits=plan,excluded=sorted(seen),
        primary="8.4 h contact vs 4.2 h three-harmonic waveform. Two harmonics secondary. Predictions in pp relative to M0 mean.",
        extraction="Sprint 8 native target, PSF neighbor subtraction, 7 references, 3 px, original masks. Raw primary per Sprint 10. Ensemble sensitivity.",
        normalization="Divide by corresponding M0 median, subtract M0 mean in these units, multiply by 100. No new offset, phase or scale.",
        usable="All common finite positive-error extractions with >=5 references, no target DQ flags within 1.5 px. No flux cuts.",
        score="Unweighted predictive RMS pp. Secondary mean-centered shape RMS. Central depth = negative mean within 0.15 h of predicted minimum from M0 mean.",
        decision="At least 24 primary valid and 5 central. Descriptive lower RMS only. Require same RMS winner with gain and 30 min block sign p<0.01 two-sided for decisive support. Otherwise inconclusive. No tier change.",
        selection="All 31 missing-window visits. Prior confirmation visit 1173 excluded from primary and included in all-usable sensitivity.")
    save(REG,lock)
    print(BATCH,len(vs),plan[0]["mid_utc"],plan[-1]["mid_utc"],sha(REG),flush=True)
    log("frozen","succeeded",batch=BATCH,sha256=sha(REG))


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
            print(x["visit"],x["ok"],x["requested"],x["errors"],flush=True)
            log("range_receipt","succeeded",batch=BATCH,visit=x["visit"],acquired=x["ok"],
                requested=x["requested"],sha256=sha(folder/(x["visit"]+".json")))
    missing=[f.result()["visit"] for f in tasks if not f.result()["ok"]]
    save(OUT/"fetch.json",dict(missing=missing,requested=sum(f.result()["requested"] for f in tasks)))
    print("Missing",missing,flush=True)


def extract(plan,log):
    from photutils.psf import ImagePSF
    from roman_lmc_microstamps_science import measure_frame,frame_for,reference_shift
    from roman_visit_precision import differential
    stars=points()
    keys=list(stars)
    check(plan["stars"]==keys,"frozen stars")
    with np.load(SCENE) as z:
        models={"wfi09-fresh":[ImagePSF(z[k],oversampling=4) for k in ("fitted","truth")]}
    with np.load(M/"M_measurements.npz") as z:
        check(list(z["source"])==keys,"reference series")
        original=z["rates"]
    train=np.array([r["arm"]=="0" for r in rows(M/"M_native.csv")])
    check(train.sum()==208,"training normalization")
    raw=np.full((len(plan["visits"]),len(keys),3),np.nan)
    flags=[]
    for i,r in enumerate(plan["visits"]):
        v=r["visit"]
        stamp=OUT/"stamps"/(v+".npz")
        meta=read(stamp.with_suffix(".json"))
        check(meta["ok"] and meta["plan"]==sha(REG) and meta["stamp_sha256"]==sha(stamp)
              and meta["header_sha256"]==sha(header(v))==r["header_sha256"],v)
        _,w,identity=header_tree(header(v).read_bytes())
        check(identity==(v,"WFI09","F146"),v)
        with np.load(stamp) as z:
            frames={k:z[k] for k in z.files}
        check(np.array_equal(frames["origins"],r["origins"]),v)
        xy=np.asarray(w.invert(*np.array([s["sky_deg"][0] for s in stars.values()]).T,
                              with_bounding_box=False)).T-frames["origins"]
        offsets=[d for j in range(1,len(keys)) if
                 (d:=reference_shift(frame_for(frames,j),xy[j])) is not None]
        flag=None
        if len(offsets)>=3:
            x,y=xy[0]+np.median(offsets,axis=0)
            yy,xx=np.indices((51,51))
            flag=int(np.bitwise_or.reduce(frames["dq"][0][np.hypot(xx-x,yy-y)<=1.5]))
        flags.append(flag)
        for k,a in measure_frame(frames,w,keys,stars,models).items():
            raw[i,keys.index(k)]=a
    base=original[train]
    merged=np.concatenate([base,raw])
    f,e,_=differential(merged,np.arange(1,len(keys)),np.arange(len(base)),True)
    check(np.isclose(np.nanmedian(f[:len(base),0]),read(M/"M_inputs.json")["level"]),"same gain scale")
    def normalize(x,e):
        level=np.median(x[:len(base)])
        check(np.isfinite(level) and level>0,"reference level")
        return 100*(x[len(base):]-np.mean(x[:len(base)]))/level,100*e[len(base):]/level
    a,ae=normalize(merged[:,0,0],merged[:,0,1])
    b,be=normalize(f[:,0],e[:,0])
    n=np.isfinite(raw[:,1:,0]).sum(axis=1)
    ok=(n>=5)&np.isfinite(a+ae+b+be)&(ae>0)&(be>0)&np.array([x==0 for x in flags])
    np.savez_compressed(OUT/"rates.npz",rates=raw,stars=keys,train_median=np.median(base[:,0,0]),train_mean=np.mean(base[:,0,0]))
    log("photometry","succeeded",batch=BATCH,valid=int(ok.sum()),sha256=sha(OUT/"rates.npz"))
    return a,ae,b,be,n,flags,ok


def compare(t,obs,curves,mask,central):
    from itertools import product
    e={k:(obs-p)[mask] for k,p in curves.items()}
    def rms(x):
        return np.sqrt(np.mean(x**2))
    delta=e["contact"]**2-e["wave3"]**2
    blocks=np.floor((t[mask]-t.min())*2)
    costs=np.array([delta[blocks==k].sum() for k in np.unique(blocks)])
    signs=np.array(list(product((-1,1),repeat=len(costs))))
    p=np.mean(np.abs(signs@costs)>=abs(costs.sum())-1e-10)
    c=mask&central
    return dict(n=int(mask.sum()),central=int(c.sum()),rms_pp={k:rms(x) for k,x in e.items()},
        shape_rms_pp={k:rms(center(x)) for k,x in e.items()},mean_residual_pp={k:x.mean() for k,x in e.items()},
        depth_pp={k:-x[c].mean() if c.any() else None for k,x in dict(curves,observed=obs).items()},
        squared_loss_delta_pp2=delta.mean(),block_deltas=costs,blocks=len(costs),p_two_sided=p,
        p_floor=2/len(signs),leave_one_out_delta=(delta.sum()-delta)/max(1,len(delta)-1))


def analyze(log):
    check(not read(OUT/"fetch.json")["missing"],"incomplete acquisition")
    plan=read(REG)
    a,ae,b,be,n,flags,ok=extract(plan,log)
    vr=plan["visits"]
    t=np.array([r["t_hr"] for r in vr])
    curves={k:np.array([r["expected_pp"][k] for r in vr]) for k in MODELS}
    primary=ok&np.array([r["primary"] for r in vr])
    central=abs(t-read(T/"windows.json")["minima"][1]["hour"])<=.15
    check(primary.any(),"no usable holdout")
    scores={key:compare(t,x,curves,mask,central) for key,x,mask in
        [("raw",a,primary),("gain",b,primary),("all_raw",a,ok),("all_gain",b,ok)]}
    q=scores["raw"]
    d=q["squared_loss_delta_pp2"]
    winner="contact" if d<0 else "wave3" if d>0 else "tie"
    clear=(q["n"]>=24 and q["central"]>=5 and q["p_two_sided"]<.01 and
           d*scores["gain"]["squared_loss_delta_pp2"]>0)
    verdict=winner if clear else "INCONCLUSIVE"
    with (OUT/"visits.csv").open("w",newline="") as f:
        out=csv.writer(f)
        out.writerow(["visit","utc_mid","bjd_tdb","t_hr","phase_84","n_ref","core_dq","usable","primary","central",
            "raw_pp","raw_formal_pp","gain_pp","gain_formal_pp",*[k+"_pp" for k in MODELS]])
        for i,r in enumerate(vr):
            out.writerow([r["visit"],r["mid_utc"],r["bjd_tdb"],t[i],r["phase_84_bjd"],n[i],flags[i],
                ok[i],primary[i],central[i],*[x[i] if np.isfinite(x[i]) else None for x in (a,ae,b,be,*curves.values())]])
    data=dict(batch=BATCH,preregistration_commit=os.environ["COMMIT"],preregistration_sha256=sha(REG),
        results=scores,lower_rms=winner,verdict=verdict,previous_tier=read(T/"verified/gate_receipt.json")["stage_7_decision"]["tier"],
        visits_sha256=sha(OUT/"visits.csv"),download=read(OUT/"fetch.json"))
    save(OUT/"test.json",data)
    log("score","succeeded",batch=BATCH,sha256=sha(OUT/"test.json"),outcome=verdict)
    print("verdict",verdict)
    for k,r in scores.items():
        print(k,r["n"],r["central"],r["rms_pp"],r["shape_rms_pp"],r["depth_pp"],r["p_two_sided"])
    plot(t,a,b,primary,ok,curves)


def plot(t,raw,gain,primary,ok,curves):
    # Dependency-free SVG in the pinned science image.
    x=(t-read(T/"windows.json")["minima"][1]["hour"])*60
    elements=['<svg xmlns="http://www.w3.org/2000/svg" viewBox="0 0 960 650" role="img">',
        '<title>WFI09-2986 observed change and frozen predictions</title>',
        '<rect width="960" height="650" fill="white"/>',
        '<g font-family="Arial,sans-serif" fill="#153047">']
    def label(x,y,s,size=15,color="#153047",anchor="start"):
        elements.append(f'<text x="{x}" y="{y}" font-size="{size}" fill="{color}" text-anchor="{anchor}">{s}</text>')
    def X(a):
        return 490+a*13
    def line(xs,ys,color,w=2):
        pts=" ".join(f"{a:.2f},{b:.2f}" for a,b in zip(xs,ys))
        elements.append(f'<polyline points="{pts}" fill="none" stroke="{color}" stroke-width="{w}"/>')
    label(64,44,"WFI09-2986   /   A test of the missing minimum",28)
    label(64,72,"Roman WFI09 · F146   /   30 November 2026   /   Brightness relative to the training mean",16)
    labels=[("#a24516","8.4 h contact binary"),("#006c85","4.2 h pulsation waveform"),
            ("#153047","Primary visits"),("#707683","Prior overlap (open)")]
    for start,(col,name) in zip([66,300,566,760],labels):
        line([start,start+24],[105,105],col,4)
        label(start+32,110,name,15,col)
    for panel,(top,bottom,arr,title) in enumerate([
        (160,380,[raw[ok],curves["contact"],curves["wave3"]],"Flux change (percentage points)"),
        (445,565,[raw[primary]-curves[k][primary] for k in MODELS[:2]],"Observed minus predicted (percentage points)")]):
        label(65,top-13,title)
        vals=np.concatenate(arr)
        lo=np.floor((vals.min()-1)/5)*5
        hi=np.ceil((vals.max()+1)/5)*5
        def Y(val):
            return bottom-(val-lo)*(bottom-top)/(hi-lo)
        elements.append(f'<rect x="{X(-9)}" width="234" y="{top}" height="{bottom-top}" fill="#eef4f9"/>')
        for y in np.arange(lo,hi+1,5):
            label(77,Y(y)+5,f"{y:g}",14,anchor="end")
            line([86,894],[Y(y)]*2,"#a6b6c8" if y==0 else "#dce2e9",1)
        for k,(col,_) in zip(MODELS[:2],labels):
            if panel==0:
                line(X(x),Y(curves[k]),col,3)
            else:
                line(X(x[primary]),Y((raw-curves[k])[primary]),col)
        if panel==0:
            for j in np.flatnonzero(ok):
                fill="#153047" if primary[j] else "white"
                elements.append(f'<circle cx="{X(x[j])}" cy="{Y(raw[j])}" r="5" fill="{fill}" stroke="#153047" stroke-width="2"/>')
    for tick in range(-30,31,10):
        label(X(tick),590,str(tick),14,anchor="middle")
    label(490,622,"Minutes from predicted minimum   /   Shading marks the central ±9 minutes",16,anchor="middle")
    (OUT/"minimum.svg").write_text("\n".join(elements+["</g></svg>"]))

def report(log):
    import shutil
    import xml.etree.ElementTree as ET
    from jsonschema import Draft202012Validator
    plan=read(REG)
    prior=T/"verified/gate_receipt.json"
    check(sha(prior)==plan["previous_receipt"],"previous receipt")
    Draft202012Validator(read(T/"code/gate_schema.json")).validate(read(prior))
    ET.parse(OUT/"minimum.svg")
    data=read(OUT/"test.json")
    check(data["preregistration_sha256"]==sha(REG) and data["preregistration_commit"]==os.environ["COMMIT"]
          and data["visits_sha256"]==sha(OUT/"visits.csv"),"test provenance")
    visits=rows(OUT/"visits.csv")
    check(len(visits)==31 and [r["visit"] for r in visits]==[r["visit"] for r in plan["visits"]],"visits")
    for r in plan["visits"]:
        path=OUT/"stamps"/(r["visit"]+".npz")
        meta=read(path.with_suffix(".json"))
        check(sha(path)==meta["stamp_sha256"] and meta["ok"] and meta["plan"]==sha(REG),"receipt")
    res=data["results"]
    q=res["raw"]
    used=[x for x in visits if x["primary"]=="True"]
    dropped=[x for x in visits if x["usable"]!="True"]
    check(len(used)==q["n"] and all(x["visit"] not in plan["excluded"] for x in used),"primary")
    for k in MODELS:
        calc=np.array([float(x["raw_pp"])-float(x[k+"_pp"]) for x in used])
        np.testing.assert_allclose(np.sqrt(np.mean(calc**2)),q["rms_pp"][k],rtol=1e-12)
        np.testing.assert_allclose(np.std(calc),q["shape_rms_pp"][k],rtol=1e-12)
    code=OUT/"code"
    code.mkdir()
    with closing(sqlite3.connect(DB)) as db:
        for job,digest in db.execute("select replace(r.job,'sprint11-',''),json_extract(e.details,'$.code') from runs r join events e on e.run_id=r.id where e.stage='begin'"):
            path=Path(__file__) if job=="report" else Path("snapshots")/(job+".py")
            check(sha(path)==digest,job)
            shutil.copyfile(path,code/(job+".py"))
    check(sha(code/"freeze.py")==plan["code"],"freeze code")
    shutil.copyfile("scripts/run_roman_lmc_sprint11.sh",code/"replay.sh")
    txt=[f"# Sprint 11 · WFI09-2986 · {data['verdict']}","",
        "The 4.2-hour waveform predicts the brightness level better. The 8.4-hour contact model fits the local shape slightly better after removing a mean offset. One trough cannot determine the physical class.","",
        f"Local preregistration commit `{data['preregistration_commit']}`  ",
        f"SHA-256 `{sha(REG)}`  ",
        f"Run `{BATCH}` · prior v2026.2.3 tier `{data['previous_tier']}`. No regrading.","",
        "## Data and exclusions","",
        f"All 31 WFI09 F146 range extracts matched the planned ASDF headers ({data['download']['requested']:,} requested bytes). "
        "Each contains eight 51 × 51 stamps for 2986 and its seven references. Hashes cover the extracts and requested ranges only. "
        "Visit 1173 appeared in an older confirmation file and enters the sensitivity analysis only. "
        f"{len(dropped)} visits had insufficient reference registration and were excluded ({', '.join(r['visit'][-4:] for r in dropped)}). "
        f"The primary test uses {q['n']} measurements, including {q['central']} within nine minutes of the predicted trough.","",
        "## Predictive errors","",
        "All figures are in percentage points of the training median. Depth is the drop from the training mean in the central window. "
        "Scores use fixed Sprint 9 predictions. No amplitude, phase or zero point was fitted to the new data. "
        "The shape diagnostic removes the average residual and is secondary.","",
        f"Observed central depth **{q['depth_pp']['observed']:.2f} pp**, or {res['gain']['depth_pp']['observed']:.2f} pp after gain correction.","",
        "| Frozen model | Depth | Primary RMS | Shape RMS | Gain RMS | All usable RMS |","|---|---:|---:|---:|---:|---:|"]
    for k,name in [("contact","8.4 h contact"),("wave3","4.2 h three harmonics"),("wave2","4.2 h two harmonics (secondary)")]:
        txt.append(f"| {name} | {q['depth_pp'][k]:.2f} | {q['rms_pp'][k]:.2f} | {q['shape_rms_pp'][k]:.2f} | "
                   f"{res['gain']['rms_pp'][k]:.2f} | {res['all_raw']['rms_pp'][k]:.2f} |")
    txt+=["",f"Mean observed minus predicted flux is {q['mean_residual_pp']['contact']:+.2f} pp for contact and "
        f"{q['mean_residual_pp']['wave3']:+.2f} pp for three harmonics. "
        f"The exact two-sided paired squared-loss sign test has {q['blocks']} half-hour blocks, "
        f"p = {q['p_two_sided']:.3f} and a best attainable p = {q['p_floor']:.3f}. "
        "The preregistered p < 0.01 threshold was unreachable. At least eight independent nonzero blocks are necessary. "
        "New windows at both eclipse phases would help distinguish alternating depths. A Fourier waveform can also describe binary modulation.","",
        "## Reproduction","",
        f"Run `bash scripts/run_roman_lmc_sprint11.sh` from the repository with the sealed local inputs. "
        f"See `outputs/roman-verification/{BATCH}/` for the per-visit CSV, test JSON, minimum.svg, acquisition receipts, source snapshots and SQLite ledger. "
        "The pinned image used 1.5 CPUs, 2 GiB memory and swap combined and one numerical thread. Only acquisition had network access."]
    (OUT/"report.md").write_text("\n".join(txt)+"\n")
    log("report","succeeded",batch=BATCH,sha256=sha(OUT/"report.md"))


if __name__=="__main__":
    job=sys.argv[1]
    check(network_disabled()==(job!="fetch"),"network")
    check(sha(T/"SHA256SUMS")==LOCK and sha(S/"SHA256SUMS")==read(T/"input/run.json")["prior"] and
          sha(M/"SHA256SUMS")==read(S/"inputs.json")["prior"],"upstream manifest")
    check(sha(SCENE)==read(M/"M_inputs.json")["scene"] and sha(A)==read(M/"M_inputs.json")["manifest"],"inputs")
    OUT.mkdir(exist_ok=True)
    if job!="freeze":
        lock=read(REG)
        check(lock["batch"]==BATCH and sha(REG)==os.environ["PLAN_SHA"] and
              all(sha(Path(p))==digest for p,digest in lock["versions"].items()),"lock")
    with progress_run(DB,"sprint11-"+job) as log:
        log("begin","succeeded",batch=BATCH,code=sha(Path(__file__)),image=os.environ["IMAGE"],seed=SEED,
            preregistration_commit=os.environ.get("COMMIT"),preregistration_sha256=os.environ.get("PLAN_SHA"),
            cpu=1.5,memory_gib=2,offline=network_disabled())
        globals()[job](log)
        log("end","succeeded",batch=BATCH,peak_mib=resource.getrusage(resource.RUSAGE_SELF).ru_maxrss/1024)
    integrity(DB)
    seal(OUT)

