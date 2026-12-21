"""Two-PSF localization of the preselected Sprint 4 contrast groups."""
from collections import defaultdict
from contextlib import closing
import json
import sqlite3
import resource
import asdf
import numpy as np
from photutils.centroids import centroid_quadratic
from photutils.psf import ImagePSF

from roman_lmc_sprint5 import (Path,OUT,DB,BATCH,BASE,DISC,MICRO,validated,file_sha256,check,
    read,save,table,progress_run,prior,plan)
from progress import require_checkpointed_sqlite, write_sha256sums
from roman_lmc_offline_differences import localize

PRE=Path("tmp/roman-lmc-discovery")
HOLD=BASE/"roman-lmc-holdout/20261211T044638Z"
TRAIN=BASE/"roman-lmc-class-search/20261213T184714Z"
CAD=Path("data/roman-lmc-cadence")
STAGE=Path("tmp/roman-verification/sprint5")
verified={}


def verify(path,sha):
    if path not in verified:
        verified[path]=file_sha256(path)
    check(verified[path]==sha,path)
    return path


def load_psfs():
    models={}
    cadence={}
    for p in ["wfi09-development","wfi09-fresh","wfi01-cadence"]:
        meta=read(validated(DISC,p+"_extraction.json"))
        path=verify(PRE/(p+"_pixels.npz"),meta["checkpoint_sha256"])
        if p=="wfi01-cadence":
            verify(CAD/"manifest.json",meta["manifest_sha256"])
            with np.load(path) as z:
                cadence={k:z[k] for k in ["centers","xy","brightness","factor","visit"]}
            path=validated(TRAIN,"wfi01-cadence_psf_support.npz")
        with np.load(path) as z:
            check(not np.array_equal(z["fitted"],z["truth"]),"Identical PSF templates")
            models[p]=[ImagePSF(z[k],oversampling=4) for k in ("fitted","truth")]
    return models,cadence


def reference_shift(image,dq,center):
    x,y=np.rint(center).astype(int)
    box=np.s_[y-5:y+6,x-5:x+6]
    d=image[box]
    bad=(dq[box]!=0)|~np.isfinite(d)
    if d.shape!=(11,11) or bad[4:7,4:7].any():
        return None
    peak=centroid_quadratic(d,mask=bad,fit_boxsize=5)
    shift=peak+[x-5,y-5]-center
    return shift if np.isfinite(shift).all() and np.linalg.norm(shift)<2.5 else None


def wcs_for(v,meta):
    path=verify(PRE/"repeat-audit/micro-headers"/(v+".asdf"),meta["header_sha256"])
    with asdf.open(path,lazy_load=True) as f:
        return f["roman"]["meta"]["wcs"]


def micro_frames(needed):
    report=read(validated(MICRO,"repeat-micro-acquire_report.json"))
    points={r["patch"]+"-"+str(r["source"]):r for r in report["points"]}
    rows={r["visit"]:r for r in report["results"]}
    for v in sorted(needed["4732"]|needed["2986"]):
        r=rows[v]
        path=verify(PRE/"repeat-audit/micro-stamps"/(v+".npz"),r["stamp_sha256"])
        wcs=wcs_for(v,r)
        with np.load(path) as z:
            im,err,dq,origins=[z[k] for k in ("data","err","dq","origins")]
        keys=r["keys"]
        sky=[points[key]["sky_deg"] for key in keys]
        pixels=np.array(wcs.invert(*np.concatenate(sky).T,with_bounding_box=False)).T
        scenes=np.split(pixels,np.cumsum(list(map(len,sky)))[:-1])
        offsets=defaultdict(list)
        for j,key in enumerate(keys):
            if points[key]["role"]=="reference":
                shift=reference_shift(im[j],dq[j],scenes[j][0]-origins[j])
                if shift is not None:
                    offsets[points[key]["patch"]].append(shift)
        for s,p in [("4732","wfi09-development"),("2986","wfi09-fresh")]:
            if v not in needed[s]:
                continue
            key=p+"-"+s
            j=keys.index(key)
            check(len(offsets[p])>=3,(p,v,"insufficient reference stars"))
            shift=np.median(offsets[p],axis=0)
            yield s,v,(im[j],err[j],dq[j],origins[j]),scenes[j]+shift,1.,points[key]["scene"],p


def bright_frames(needed):
    freeze=validated(HOLD,"holdout_freeze.json")
    lock=read(freeze)
    receipt=read(validated(HOLD,"holdout_acquisition.json"))
    check(file_sha256(freeze)==receipt["freeze_sha256"],"Freeze changed")
    j=next(i for i,x in enumerate(lock["stars"]) if x["source"]==171961)
    source=lock["stars"][j]
    check(len(source["sky_deg"])==1 and source["crowding"]==0,"Changed bright scene")
    visits={x["visit"]:x for x in lock["visits"]}
    receipts={x["visit"]:x for x in receipt["results"]}
    for v in sorted(needed["171961"]):
        path=verify(Path("tmp/roman-lmc-holdout")/HOLD.name/"micro-stamps"/(v+".npz"),receipts[v]["sha256"])
        with np.load(path) as z:
            stamp=tuple(z[k][j].copy() for k in ("data","err","dq","origins"))
        wcs=wcs_for(v,visits[v])
        xy=np.array(wcs.invert(*np.array(source["sky_deg"]).T,with_bounding_box=False)).T
        yield "171961",v,stamp,xy,1.,[171961],source["patch"]


def cadence_frames(needed,c):
    index={v:i for i,v in enumerate(c["visit"])}
    visits={r["visit"]:r for r in read(CAD/"manifest.json")["verified"] if r["detector"]=="WFI01"}
    distance=np.linalg.norm(c["xy"]-c["xy"][264],axis=1)
    others=np.flatnonzero((distance>0)&(distance<=9)&(c["brightness"]>=.015*c["brightness"][264]))
    scene=[264]+sorted(others,key=lambda i:-c["brightness"][i])[:5]
    for v in sorted(needed["264"]):
        r=visits[v]
        i=index[v]
        path=verify(CAD/r["product"],r["cutout_sha256"])
        xy=c["centers"][i,scene]
        bounds=np.array(r["bounds"])
        x,y=np.rint(xy[0]-bounds).astype(int)
        check(min(x,y)>=10 and np.isfinite(xy).all(),(v,scene))
        box=np.s_[y-10:y+11,x-10:x+11]
        with asdf.open(path,lazy_load=True) as f:
            stamp=tuple(np.array(f[k][box]) for k in ("data","err","dq"))+(bounds+[x-10,y-10],)
        check(stamp[0].shape==(21,21),v)
        yield "264",v,stamp,xy,c["factor"][i],scene,"wfi01-cadence"


def run(log):
    groups=read(OUT/"groups.json")
    check(groups==read(STAGE/"groups.json"),"Visit selection changed")
    with closing(sqlite3.connect(DB)) as db:
        check(db.execute("select status from runs where job='sprint5-periods'").fetchall()==[("succeeded",)],"Missing timing run")
    models,cadence=load_psfs()
    needed=defaultdict(set)
    for g in groups.values():
        needed[g["source"]].update(g["high"]+g["low"])
    raw=defaultdict(dict)
    for blocks in [micro_frames(needed),bright_frames(needed),cadence_frames(needed,cadence)]:
        for s,v,*values in blocks:
            raw[s][v]=values
        print("Read", {s:len(r) for s,r in raw.items()},flush=True)
    save("native_inputs.json",{str(k):v for k,v in verified.items()})
    log("native","succeeded",batch=BATCH,source=file_sha256(Path(__file__)),
        manifest=file_sha256(OUT/"native_inputs.json"),files=len(verified))
    details={}
    rows=[]
    for name,g in groups.items():
        source=g["source"]
        ids=sorted(g["high"]+g["low"])
        hi,lo=([ids.index(v) for v in g[k]] for k in ("high","low"))
        stamps,xy,factors,scenes,patches=zip(*(raw[source][v] for v in ids))
        scene=scenes[0]
        check(all(list(z)==list(scene) for z in scenes) and len(set(patches))==1,name)
        pixels=dict(centers=np.stack(xy),factor=np.array(factors))
        details[name]={}
        for label,psf in zip(("PSF1","PSF2"),models[patches[0]]):
            result,image=localize(dict(enumerate(stamps)),hi,lo,1,pixels,0,list(range(1,len(scene))),psf,audit_pixels=True)
            for a in result["visit_masks"]:
                a["visit"]=ids[a["index"]]
            result["scene"]=scene
            if image is not None:
                np.savez_compressed(OUT/f"{name}-{label}.npz",**image)
            details[name][label]=result
            dx,dy=result.get("signed_target_dipole_px") or (None,None)
            row=dict(test=name,psf=label,high=result["high_visits"],low=result["low_visits"],
                     snr=result.get("significance",[None])[0],dx=dx,dy=dy,offset=result.get("target_apparent_dipole_pixels"),
                     status=result["status"],reason="|".join(result.get("failure_reasons",[])) or result.get("reason"),
                     best=scene[result["best_source"]] if "best_source" in result else None)
            rows.append(row)
            log("localization","succeeded",batch=BATCH,result=json.loads(json.dumps(row,default=lambda x:x.tolist())))
    table("localization.csv",rows)
    save("localization.json",details)
    log("archive","succeeded",batch=BATCH,peak_mib=resource.getrusage(resource.RUSAGE_SELF).ru_maxrss/1024,
        hashes={f.name:file_sha256(f) for f in sorted(OUT.iterdir()) if f.suffix in (".csv",".json",".npz")})


if __name__=="__main__":
    with progress_run(DB,"sprint5-localization") as log:
        run(log)
    with closing(sqlite3.connect(DB)) as db:
        check(db.execute("pragma integrity_check").fetchall()==[("ok",)] and
              not db.execute("pragma foreign_key_check").fetchall(),"SQLite integrity")
        check(db.execute("select status from runs").fetchall()==[("succeeded",)]*2,"Run ledger")
    require_checkpointed_sqlite(DB)
    write_sha256sums(OUT)

