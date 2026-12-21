"""Retrospective v2026.2.3 replay for the WFI09 fresh 2986 hypothesis."""
import csv
import json
import os
import re
import resource
import sqlite3
import sys
from contextlib import closing
from pathlib import Path
from datetime import datetime
from collections import Counter

import numpy as np
from progress import file_sha256 as sha, network_disabled, progress_run
from roman_lmc_sprint7 import check, read, rows, SEED, BATCH
from roman_verification import STAGES, verify, assess

A=Path("outputs/roman-lmc-180283-review/20261212T140500Z")
H=Path("tmp/roman-lmc-discovery/repeat-audit/micro-headers")
C=Path("docs/dataset/zenodo_wfi01_820_v1/provenance/calibration_receipts.json")
S7,S8,S9=map(Path,("result","sprint8","sprint9"))
OUT=Path("out")
INP=OUT/"input"
DB=OUT/"progress.sqlite3"
KEY="WFI09-2986"
R=4.2
LOCK="fea144b6a691a3c3d345b44acdcbbbc0f0e4a2316f63b047fd6ce7a47a70b540"


def save(p,d):
    p.write_text(json.dumps(d,default=lambda x:x.tolist(),allow_nan=False,indent=2)+"\n")


def seal(root):
    sums=root/"SHA256SUMS"
    sums.write_text("".join(f"{sha(f)}  {f.relative_to(root)}\n" for f in sorted(root.rglob("*"))
                            if f.is_file() and f!=sums))


def ledger(db):
    check(not list(db.parent.glob(db.name+"-*")),"sidecars")
    with closing(sqlite3.connect(db.resolve().as_uri()+"?mode=ro&immutable=1",uri=True)) as con:
        check(con.execute("pragma integrity_check").fetchall()==[("ok",)] and
              not con.execute("pragma foreign_key_check").fetchall(),"ledger integrity")


def header(v):
    p=H/(v+".asdf")
    return p if p.exists() else A/"headers"/p.name


def peak():
    return resource.getrusage(resource.RUSAGE_SELF).ru_maxrss/1024


def coverage(log):
    from roman_lmc_microstamps import header_tree
    s=read(S7/"coverage_inputs.json")["target"]
    m=rows(S9/"visits.csv")
    train,test=[[a["visit"] for a in m if a["arm"]==arm] for arm in ["0","1"]]
    check(len(set(train+test))==len(m)==402 and len(train)==208,"split")
    plan=dict(candidate_id=KEY,run_id=BATCH,icrs_coords=dict(ra_deg=s["ra_deg"],dec_deg=s["dec_deg"],epoch_year=2026.91),
        key_color_filters=["F062","F106","F158","F213"],schema_version="2026.2",policy_revision="2026.2.3",
        requires_morphology=False,discovery=train,holdout=test,seed=SEED,period_h=R,binary_h=2*R,
        controls=[2830,3373,3888,4375,4451,4922,6270],selection="all seven prior field references",
        shared_peak="positive detection in both M arms, gain corrected leave-one-out, Bonferroni .01/(7*4), F-test on 30-min bins",
        trial_factor=2,block_h=.5,split="positive signed projection per half, chronological and disjoint",
        signal="fixed 4.2 h sinusoid, second harmonic diagnostic",gp="Matérn 3/2 plus white, ±5 cycles, two harmonics",
        PL="Soszynski 2023 Table 2. CCM broad A_V 0 to 1.6, R_V 2.5/3.1/3.7, CALSPEC and blackbody",
        prior=LOCK,image=os.environ["IMAGE"],retrospective=True)
    INP.mkdir(parents=True)
    save(INP/"run.json",plan)
    log("freeze","succeeded",batch=BATCH,sha256=sha(INP/"run.json"))
    check(sha(A/"clock.csv")=="8f5acda7bd7bede6e023adb6fd9f51615c239987ae04e298790d48c56685413a","clock")
    clock=[r for r in rows(A/"clock.csv") if r["detector"]=="WFI09"]
    early=[r for r in read(S7/"headers.json") if r["dataset"]=="M"]
    foot=rows(S7/"footprints.csv")
    local={r["visit"] for r in rows(S8/"M_native.csv")}
    check(len(clock)==len({r["visit"] for r in clock})==579,"late")
    positions={}
    for r in clock:
        v=r["visit"]
        p=header(v)
        check(sha(p)==r["sha256"],v)
        raw=p.read_bytes()
        _,w,identity=header_tree(raw)
        check(identity==(v,"WFI09","F146"),v)
        xy=np.asarray(w.invert(s["ra_deg"],s["dec_deg"],with_bounding_box=False))
        positions[v]=dict(xy=xy,margin=float(np.minimum(xy,4087-xy).min()),mid=r["mid_utc"],
            local=v in local,used=v in train+test,sha256=r["sha256"],pa=float(r["pa_v3_deg"]))
    def stats(keys):
        t=np.sort([datetime.fromisoformat(positions[k]["mid"]).timestamp()/3600 for k in keys])
        if not len(t):
            return dict(n=0)
        runs=np.split(t,np.flatnonzero(np.diff(t)>5/60)+1)
        return dict(n=len(t),span_hr=np.ptp(t),longest_hr=max(np.ptp(r) for r in runs),
            spans_gt_1h=[float(np.ptp(r)) for r in runs if np.ptp(r)>1],cycles=int(max(np.ptp(r) for r in runs)/8.4))
    ok={v for v,r in positions.items() if r["margin"]>=26}
    check(set(train+test)<=ok,"coverage")
    save(OUT/"positions.json",positions)
    result=dict(all_late=stats(ok),not_in_s8_stamps=stats(ok-local),science=stats(train+test),
        early_nominal=sum(r["dataset"]=="M" and r["utc"].startswith("2026-11-17") and r["nominal"]=="True" for r in foot),
        early_wcs=[a.get("margin_px") for a in early],nominal=Counter(r["dataset"] for r in foot if r["nominal"]=="True"))
    save(OUT/"coverage.json",result)
    log("coverage","succeeded",batch=BATCH,sha256=sha(OUT/"coverage.json"))
    print("coverage metadata",result,flush=True)


def metadata(log):
    import requests
    from concurrent.futures import ThreadPoolExecutor
    import io
    from astropy.io.votable import parse_single_table
    from roman_lmc_source_820_pl import filter_info
    check(sha(C)=="54abc20517fcf80462f201fb48aa6b4c7f8c1acb47208022b4ae7d98cbe951ad","asset manifest")
    assets=read(C)["assets"]
    dest=OUT/"calibration"
    dest.mkdir()
    def get(k):
        a=assets[k].copy()
        errors=[]
        url=a["url"]
        for u in (url,url.replace("svo2.","svo.")):
            try:
                r=requests.get(u,timeout=(6,20))
                r.raise_for_status()
                check(len(r.content)<2e6,"size")
                p=dest/a["path"]
                p.write_bytes(r.content)
                if sha(p)!=a["sha256"]:
                    check(k.startswith(("F0","F1","F2","OGLE_")) or k in ("V","I"),"spectrum digest")
                    meta=filter_info(r.content)
                    check(meta["filter_id"]==requests.utils.unquote(url.split("ID=")[-1]),"identity")
                    a.update(archived_sha256=a["sha256"],sha256=sha(p),updated_profile=True)
                a.update(url=r.url,bytes=len(r.content),errors=errors)
                return k,a
            except Exception as exc:
                errors.append(str(exc)[:200])
        return k,dict(status="unavailable",errors=errors)
    with ThreadPoolExecutor(max_workers=4) as pool:
        response=dict(pool.map(get,[k for k in assets if k!="reddening"]))
    save(OUT/"assets.json",response)
    print("calibration",[(k,r["status"],r.get("updated_profile",False)) for k,r in response.items()])
    pos=read(INP/"run.json")["icrs_coords"]
    overlap={}
    for c in ["HST","JWST"]:
        try:
            r=requests.get("https://mast.stsci.edu/vo-sia/api/v0.1/query",params={
                "COLLECTION":c,"POS":f"CIRCLE {pos['ra_deg']} {pos['dec_deg']} {0.2/3600}","MAXREC":400},timeout=(7,25))
            r.raise_for_status()
            check(b'val' in r.content and b'QUERY_STATUS' in r.content and b'ERROR' not in r.content,"SIA error")
            tab=parse_single_table(io.BytesIO(r.content)).to_table()
            (OUT/(c+".xml")).write_bytes(r.content)
            overlap[c]=dict(rows=len(tab),url=r.url,sha256=sha(OUT/(c+".xml")))
        except Exception as exc:
            overlap[c]=dict(error=str(exc)[:200])
    print("overlap",overlap)
    save(OUT/"overlap.json",overlap)
    log("metadata","succeeded",batch=BATCH,sha256=sha(OUT/"assets.json"),overlap=overlap)

def retry(log):
    if (OUT/"stop.json").exists():
        return
    import requests
    from concurrent.futures import ThreadPoolExecutor
    pos=read(INP/"run.json")["icrs_coords"]
    ra,dec=pos["ra_deg"],pos["dec_deg"]
    queries={
        "cadc":"https://ws.cadc-ccda.hia-iha.nrc-cnrc.gc.ca/argus/sync",
        "mast":"https://mast.stsci.edu/vo-tap/api/v0.1/caom/sync",
        "esa_hst":"https://hst.esac.esa.int/tap-server/tap/sync",
        "esa_jwst":"https://jwst.esac.esa.int/server/tap/sync"}
    def fetch(item):
        name,url=item
        where="" if name.startswith("esa") else "obs_collection IN ('HST','JWST') AND "
        sql=f"SELECT TOP 200 obs_collection,obs_id,instrument_name FROM ivoa.obscore WHERE {where}INTERSECTS(s_region,CIRCLE('ICRS',{ra},{dec},{.2/3600}))=1"
        try:
            r=requests.get(url,params=dict(REQUEST="doQuery",LANG="ADQL",FORMAT="csv",QUERY=sql),timeout=(7,45))
            r.raise_for_status()
            table=list(csv.reader(r.content.decode('utf-8-sig').splitlines()))
            check([s.lower() for s in table[0]]==['obs_collection','obs_id','instrument_name'],"header")
            p=OUT/(name+"_coverage.csv")
            p.write_bytes(r.content)
            return name,dict(n=len(table)-1,counts=Counter(a[0] for a in table[1:]),sha256=sha(p),url=r.url)
        except Exception as exc:
            return name,dict(error=str(exc)[:180])
    with ThreadPoolExecutor(max_workers=4) as pool:
        results=dict(pool.map(fetch,queries.items()))
    save(OUT/"overlap_retry.json",results)
    log("overlap","succeeded",batch=BATCH,sha256=sha(OUT/"overlap_retry.json"))
    print("Archive status",[(k,v.get("counts",v.get("error"))) for k,v in results.items()])


def stage(idx,fields,log):
    import copy
    k=STAGES[idx]
    path=INP/(k+".json")
    db=INP/"progress.sqlite3"
    with progress_run(db,k) as event:
        with closing(sqlite3.connect(db)) as con:
            rid=con.execute("select max(id) from runs").fetchone()[0]
        save(path,dict(fields,sqlite_run_id=rid))
        event(k,"succeeded",batch=BATCH,sha256=sha(path))
    ledger(db)
    copyfields=copy.deepcopy(read(path))
    assess(idx,copyfields,read(INP/"run.json"))
    log(k,"succeeded",batch=BATCH,sha256=sha(path))
    if copyfields["status"]=="FAIL":
        save(OUT/"stop.json",dict(stage=k,reason=copyfields["reason"]))
        print("Hard stop",k,flush=True)
        return False
    return True


def bjd(paths,u):
    from roman_bjd_tdb import bjd_tdb_from_headers
    return bjd_tdb_from_headers(paths, u)


def basis(t,p=R):
    arg=2*np.pi*t/p
    return np.column_stack((np.ones(len(t)),np.cos(arg),np.sin(arg),np.cos(2*arg),np.sin(2*arg)))


def fit(x,y):
    return np.linalg.lstsq(x,y,rcond=None)[0]


def blockpower(t,y,p):
    from scipy.stats import f
    b=np.floor(2*(t-t.min()))
    i=np.isfinite(y)
    groups=[(b==v)&i for v in np.unique(b[i])]
    xx=np.array([basis(t[k],p)[:,:3].mean(0) for k in groups])
    yy=np.array([y[k].mean() for k in groups])
    check(len(yy)>5 and np.linalg.matrix_rank(xx)==3,"comparison support")
    sse=np.sum((yy-xx@fit(xx,yy))**2)
    return float(f.sf(max(0,(np.sum((yy-yy.mean())**2)/sse-1)*(len(yy)-3)/2),2,len(yy)-3))


def hygiene(log):
    from astropy.coordinates import SkyCoord
    from scipy.stats import f
    from roman_visit_precision import differential
    plan=read(INP/"run.json")
    files=sum(len((r/"SHA256SUMS").read_text().splitlines()) for r in [S7,S8,S9])
    if not stage(0,dict(status="WARN",network_disabled=True,docker_image_digest=os.environ["IMAGE"],
        cpu_limit=1.5,memory_limit_gib=2,peak_memory_mib=peak(),sqlite_integrity_ok=True,
        discovery_visit_ids=plan["discovery"],holdout_visit_ids=plan["holdout"],archived_files_verified=files,
        reason="Retrospective. The 4.2 h and 8.4 h hypotheses and split were previously inspected. No prior candidate-specific Git and file freeze."),log):
        return
    info=read(OUT/"positions.json")
    m=rows(S9/"visits.csv")
    vs=[r["visit"] for r in m]
    train=np.array([r["arm"]=="0" for r in m])
    s=plan["icrs_coords"]
    u=SkyCoord(s["ra_deg"],s["dec_deg"],unit="deg").cartesian.xyz.value
    bj,states=bjd([header(v) for v in vs],u)
    t=24*(bj-bj[0])
    check(min(t[~train])-max(t[train])>.5,"buffer")
    y=100*(np.array([float(r["flux"]) for r in m])-1)
    with np.load(S9/"frames.npz") as d:
        gain,xy,dq=d["gain"],d["centers"][:,0],d["dq"]
    with np.load(S8/"M_measurements.npz") as d:
        raw,ids=d["rates"],d["source"]
    check([int(a.split("-")[-1]) for a in ids[1:]]==plan["controls"],"refs")
    ref=np.arange(1,len(ids))
    lookup={r["visit"]:i for i,r in enumerate(rows(S8/"M_native.csv"))}
    order=np.array([lookup[v] for v in vs])
    refs=[]
    shared=[]
    cadence=np.median(np.diff(t))
    for j in ref:
        vals,_,_=differential(raw,ref[ref!=j],order[train],True)
        a=vals[order,j]
        refs.append(100*(a/np.nanmedian(a)-1))
        for period in [R,2*R,cadence,2*cadence]:
            pv=[blockpower(t[i],a[i],period) for i in [train,~train]]
            if max(pv)<.01/(7*4):
                shared.append([ids[j],period,pv])
    micro=read(Path("outputs/roman-lmc-discovery/repeat-audit/repeat-micro-acquire_report.json"))
    lock=read(S8/"M_inputs.json")
    frames={}
    for r in micro["results"]:
        v=r["visit"]
        path=Path("native")/(v+".npz")
        check(sha(path)==lock["stamps"][v][1],v)
        j=r["keys"].index("wfi09-fresh-2986")
        with np.load(path) as z:
            frames[v]=(z["dq"][j].astype(np.uint32),z["origins"][j])
    times={k:datetime.fromisoformat(v["mid"]).timestamp() for k,v in info.items()}
    expected=verified=sat=pers=0
    clean=[]
    flags=[]
    strict=[]
    for i,v in enumerate(vs):
        q,o=frames[v]
        check(np.array_equal(q,dq[i]),v)
        x,y0=xy[i]+o
        iy,ix=np.indices(q.shape)
        dist=np.hypot(ix-xy[i,0],iy-xy[i,1])
        ky,kx=np.where(dist<=1.5)
        flags.append(np.bitwise_or.reduce(q[ky,kx]))
        strict.append(not np.any(q[dist<=3.5]))
        prior=sorted((w for w in times if 0<times[v]-times[w]<=1800),key=times.get)
        expected+=len(prior)
        good=[]
        for w in prior:
            if w not in frames:
                continue
            d,b=frames[w]
            xx,yy=(kx+int(o[0]-b[0]),ky+int(o[1]-b[1]))
            if min(xx.min(),yy.min())<0 or max(xx.max(),yy.max())>=len(d):
                continue
            verified+=1
            mask=np.bitwise_or.reduce(d[yy,xx])
            sat+=int(bool(mask&2))
            pers+=int(bool(mask&32))
            if not mask&34:
                good.append(w)
        clean.append(bool(prior and len(prior)==len(good)))
    flags=np.array(flags)
    h=dict(lookback_minutes=30,expected_checks=expected,verified_checks=verified,prior_saturation_hits=sat,
        prior_persistence_hits=pers,current_saturation_hits=int(sum(flags&2>0)),
        current_persistence_hits=int(sum(flags&32>0)),clean_history_checks=[])
    X=basis(t)
    rawy=100*(raw[order,0,0]/np.median(raw[order[train],0,0])-1)
    rms=lambda a:np.std(a-X@fit(X,a))
    base,corr=rms(rawy),rms(y)
    gain_trial=corr
    if corr>base:
        y=rawy
        corr=base
    phase=np.column_stack([np.sin(2*np.pi*xy),np.cos(2*np.pi*xy)])
    design=np.column_stack([X,phase])
    coef=fit(design[train],y[train])
    adj=y-phase@coef[-4:]
    pp=f.sf(max(0,((rms(y)/np.std(y-design@fit(design,y)))**2-1)*(len(t)-9)/4),4,len(t)-9)
    w=np.linspace(1/24,1,4000)
    win=abs(np.exp(2j*np.pi*w[:,None]*t).mean(1))**2
    direct=[abs(np.exp(2j*np.pi*t/p).mean())**2 for p in (R,2*R)]
    coverage=read(OUT/"coverage.json")
    phase0=read(S9/"parameters.json")["fit"]["contact"]["phase"]%0.5
    origin=datetime.fromisoformat(m[0]["utc"]).timestamp()
    minima=[]
    for k in range(6):
        time=8.4*phase0+4.2*k
        window=[v for v in times if abs((times[v]-origin-34.625)/3600-time)<=.06*8.4]
        minima.append(dict(hour=time,n=len(window),science=len(set(window)&set(vs)),outside=len(set(window)-set(lookup))))
    coverage.update(minima=minima)
    save(OUT/"windows.json",coverage)
    save(OUT/"detector.json",dict(states=Counter(states),shared=shared,history=h,clean=int(sum(clean)),strict=int(sum(strict)),
        flags=Counter(map(int,flags)),max_window=win.max(),window_power=direct,subpixel_p=pp,baseline=base,corrected=corr,gain_trial=gain_trial,
        roll_range=np.ptp([info[v]["pa"] for v in vs]),gain_range=[gain.min(),gain.max()],gain_p=blockpower(t,gain,R),
        pointing=[blockpower(t,d,R) for d in xy.T],amplitude_ratio=np.linalg.norm(fit(X,adj)[1:3])/np.linalg.norm(fit(X,y)[1:3])))
    np.savez_compressed(OUT/"inputs.npz",bj=bj,t=t,y=y,train=train,strict=strict,clean=clean,
        adj=adj,refs=refs,frequencies=w,window=win)
    stage(1,dict(status="WARN",time_scale="BJD_TDB_MIDPOINT",bjd_converted_count=len(t),total_exposures_count=len(t),
        min_edge_margin_px=min(info[v]["margin"] for v in vs),persistence_history=h,
        saturation_or_persistence_flagged=bool(np.any(flags&34)),
        detrending_scatter_check=dict(baseline_scatter_pct=base,corrected_scatter_pct=corr),
        subpixel_correlation_p=pp,comparison_stars_shared_power_count=len({a[0] for a in shared}),window_function_alias_flagged=False,
        reason=f"{verified}/{expected} fixed-coordinate predecessor checks verified. Strict full-history stability needs review. "
        f"Raw RMS {base:.4f} pp, trial gain RMS {gain_trial:.4f} pp. Selected {'raw' if gain_trial>base else 'corrected'}. "
        f"{len(shared)} shared comparison peaks. BJD midpoint states {dict(Counter(states))}."),log)


def measurement(x,se,unit):
    return dict(value=x,err=se,unit=unit)


def local(t,y):
    from scipy.optimize import least_squares
    fn=lambda v:y-basis(t,v[0])@v[1:]
    v=least_squares(fn,np.r_[R,fit(basis(t),y)],bounds=([3.8]+[-np.inf]*5,[4.6]+[np.inf]*5))
    check(v.success,"period fit")
    c=np.linalg.inv(v.jac.T@v.jac)*sum(v.fun**2)/(len(t)-6)
    a=v.x[2:4]
    amp=np.linalg.norm(a)
    err=np.sqrt(a@c[2:4,2:4]@a)/amp
    return dict(detector="WFI09",usable_exposures=len(y),period_hr=measurement(v.x[0],np.sqrt(c[0,0]),"h"),
        semiamplitude_pct=measurement(amp,err,"%"),residual_scatter_pct=np.std(v.fun),amplitude_snr=amp/err)


def signed(t,y,train):
    from roman_block_null import block_sign_test
    good=np.isfinite(y)
    a,b=train&good,~train&good
    x=basis(t)
    pred=x[:,:3]@fit(x[a,:3],y[a])
    extended=x@fit(x[a],y[a])
    rms=lambda f:np.sqrt(np.mean((y[b]-f[b])**2))
    def slope(idx):
        v=pred[idx]-np.mean(pred[idx])
        return v@(y[idx]-np.mean(y[idx]))/(v@v)
    null=block_sign_test(t[b],(pred[b]-pred[b].mean())*(y[b]-y[b].mean()),modes=2,seed=SEED)
    return dict(n=[int(a.sum()),int(b.sum())],scale=slope(b),half_scales=[slope(i) for mask in (a,b)
        for i in np.array_split(np.flatnonzero(mask),2)],constant=rms(np.full(len(t),y[a].mean())),
        single=rms(pred),extended=rms(extended),test=null)


def timing(z,log):
    t,y,a=z["t"],z["y"],z["train"]
    r=signed(t,y,a)
    b=r["test"]
    controls=[signed(t,f,a) for f in z["refs"]]
    n=sum(min(c["half_scales"])>0 and c["test"]["outcome"]=="PASS" for c in controls)
    ok=min(r["half_scales"])>0
    fitall=local(t,y)
    save(OUT/"timing.json",dict(target=r,controls=controls,controls_passing=n,
        fits=[local(t[i],y[i]) for i in [a,~a]]+[fitall],errors="formal iid SE only"))
    status=b["outcome"]
    if status=="PASS":
        status="WARN"  # already inspected, no untouched epoch or same-path positive control
    return stage(2,dict(status=status,reason=f"4.2 h fixed, signed holdout scale {r['scale']:.4f}, "
        f"adjusted p {b['adjusted_p']:.6g}, {n}/7 references pass. Previously inspected arms, no fresh positive control replay.",
        discovery_exposures=int(a.sum()),holdout_exposures=int((~a).sum()),per_detector_fits=[fitall],
        cross_detector_period_sigma_diff=None,split_window_passed=ok,block_null_tests=[b],
        null_test_draws=b["draws"],null_test_exceedances=b["exceedances"],trials_factor_n=2,
        withheld_model_rms_pp={"single_frequency":r["single"],"two_frequency":r["extended"]},
        selected_complexity_model="two_frequency" if r["extended"]<r["single"] else "single_frequency"),log)


def epochs(z):
    from astropy.coordinates import SkyCoord
    s=read(INP/"run.json")["icrs_coords"]
    u=SkyCoord(s["ra_deg"],s["dec_deg"],unit="deg").cartesian.xyz.value
    q=[r for r in rows(S7/"Q_series.csv") if r["valid"]=="True" and float(r["radius"])==3]
    check(len(q)==46,"Q")
    bj,states=bjd([S7/"headers"/(r["visit"]+".asdf") for r in q],u)
    tq=(bj-z["bj"][0])*24
    yq=100*(np.array([float(r["relative_flux"]) for r in q])-1)
    eq=100*np.array([float(r["formal_error"]) for r in q])
    det=np.array([r["detector"] for r in q])
    ps=1/(1/R+np.arange(-5,6)/(z["t"].mean()-tq.mean()))
    np.savez_compressed(OUT/"epochs.npz",bj=bj,tq=tq,yq=yq,eq=eq,det=det,states=states,periods=ps)
    return ps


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



def spatial(z,ps,log):
    t=z["t"]
    with np.load(S9/"projection.npz") as p, np.load(S9/"frames.npz") as f:
        ids=list(map(str,p["ids"]))
        gains=f["gain"]
        rates=p["rates"]*gains[:,None,None]
        tr,inject,d,ap=p["transfer"],p["inject"],p["delta"],p["aper"]*gains[:,None]
        xy=f["centers"][:,0]
    X=basis(t)
    blk=np.floor(t*2)
    omit=[blk!=b for b in np.unique(blk)]
    rng=np.random.default_rng(SEED)
    extra=list(~np.eye(len(t),dtype=bool))
    extra+= [rng.random(len(t))>.1 for _ in range(100)]
    extra+= [z["strict"],z["clean"]]
    extra+= [abs(q%1-.5)<.45 for q in xy.T]
    diagnostics=[]
    ix=slice(1,3)
    constraints=[]
    for j in range(2):
        f=rates[:,j]
        b=fit(X,f)
        jk=np.array([fit(X[i],f[i]) for i in omit])
        loc=location(b,ix)
        cov=jack(np.array([location(c,ix) for c in jk]))
        cuts=np.array([location(fit(X[i],f[i]),ix) for i in omit+extra])
        gen=np.zeros_like(f)
        gen[:,[0,5,6]]=inject[:,j]*(X@b[:,0])[:,None]
        bias=location(fit(X,gen),ix)
        support=len(t)*np.log(np.var(f[:,:5],axis=0)/np.var(f[:,:5]-X@b[:,:5],axis=0))
        diagnostics.append(dict(offset=loc,cov=cov,bias=bias,log_ratio2=support,
            max_shift=np.max(np.linalg.norm(cuts-loc,axis=1)),deletions=cuts))
        if j==0:
            dx,dy=loc
            sx,sy=np.sqrt(np.diag(cov))
            row=dict(detector="WFI09",dx_px=dx,dy_px=dy,sigma_x_px=sx,sigma_y_px=sy,cov_xy_px2=cov[0,1],
                artificial_source_max_bias_px=np.linalg.norm(bias),
                jackknife_stable=diagnostics[0]["max_shift"]<=.15,
                neighbor_projections=[dict(neighbor_id=k,dx_px=x,dy_px=y) for k,(x,y) in zip(ids[1:],d[1:])])
            better=int(sum(support[1:]>support[0]))
    for p in ps:
        X=basis(t,p)
        data=rates[:,0,:5]
        beta=fit(X,data)
        jk=np.array([fit(X[i],data[i]) for i in omit])
        scale=fit(X,ap[:,0])[0]
        for k in range(1,len(ids)):
            # Express a 95% harmonic bound relative to the neighbor's fitted
            # DC flux. Use the transfer envelope across both PSFs and visits.
            ul=envelope(beta[ix,k],jack(jk[:,ix,k]))
            dc=abs(beta[0,k])
            check(dc>0 and scale>0,"DC scale")
            resp=tr[:,:,:,k].reshape(len(t),-1)
            coeff=max(abs(resp).max(),max(np.linalg.norm(np.linalg.pinv(X)[ix]@(X[:,ix]*v[:,None]),2)
                      for v in resp.T))
            constraints.append(dict(neighbor_id=ids[k],period_hr=p,transfer_coeff=coeff*dc/scale,
                neighbor_95pct_ul_pp=100*ul/dc))
    save(OUT/"spatial.json",dict(ids=ids,solutions=diagnostics))
    a=z["strict"]
    sf=local(t[a],z["y"][a])
    amp=np.linalg.norm(fit(basis(t),z["y"])[ix])
    largest=max(r["transfer_coeff"]*r["neighbor_95pct_ul_pp"] for r in constraints)
    return stage(3,dict(status="WARN",reason=f"4.2 h WFI09 offset {np.hypot(dx,dy):.4f} px. "
        f"Max individual bound {largest:.4f} pp vs {amp*.1:.4f} pp. Incomplete radius and cross-detector centroid tests.",
        per_detector_dia=[row],cross_detector_dia_to_dia=None,aperture_sweep_amplitude_range_pct=None,
        neighbor_10pct_injection_bleed_pp=10*max(r["transfer_coeff"] for r in constraints),
        neighbors_favoring_waveform_count=better,strict_mask_check=dict(performed=True,
        shifted_period_hr=sf["period_hr"]["value"],alias_cycle_offset=None,min_snr=sf["amplitude_snr"]),
        required_neighbor_ids=ids[1:],target_semiamplitude_pp=amp,neighbor_constraints=constraints),log)

def gridgp(t,y,e,det,group,ps):
    from itertools import product
    from scipy.linalg import cholesky,solve_triangular
    from scipy.special import softmax,logsumexp
    # Sparse Q detectors share the M noise prior and scale, with independent
    # processes and their own measured formal errors. Fit window zero points.
    const=np.eye(group.max()+1)[group]
    # Marginalize within each cycle-count bin as well as over GP parameters.
    offsets=np.arange(-10,11)/21
    periods=1/(1/ps[:,None]+offsets*(1/ps[6]-1/ps[5]))
    X=np.stack([np.column_stack((const,basis(t,p)[:,1:])) for p in periods.ravel()])
    x=np.column_stack((X.transpose(1,0,2).reshape(len(t),-1),y))
    dist=np.abs(t[:,None]-t)
    same=det[:,None]==det
    grid=np.array(list(product([.25,1,2,4],[.1,.5,1.5,4,9],[1,1.6,2.5,4])))
    ll=[]
    for sigma,rho,white in grid:
        r=np.sqrt(3)/rho*dist
        L=cholesky(same*(1+r)*np.exp(-r)*sigma**2+np.diag(white**2+e**2),lower=True)
        a=solve_triangular(L,x,lower=True)
        xx=a[:,:-1].reshape(len(t),len(X),-1).transpose(1,0,2)
        yy=a[:,-1]
        b=xx.transpose(0,2,1)
        normal=b@xx
        v=(b@yy)[:,:,None]
        diff=yy-((xx@np.linalg.solve(normal,v))[:,:,0])
        ll.append(-.5*(np.sum(diff**2,axis=1)+np.linalg.slogdet(normal)[1])-np.log(L.diagonal()).sum())
    ll=np.array(ll)
    joint=softmax(logsumexp(ll,axis=0)).reshape(periods.shape)
    ll=logsumexp(ll.reshape(len(grid),len(ps),-1),axis=-1)
    weights=softmax(logsumexp(ll,axis=1))
    near=(grid[:,1]>=R/2)&(grid[:,1]<=2*R)
    def quantiles(v):
        order=np.argsort(v)
        return v[order][np.searchsorted(np.cumsum(weights[order]),[.16,.50,.84])]
    return dict(periods=periods,joint=joint,loglikelihood=ll,grid=grid,prob=softmax(logsumexp(ll,axis=0)),
        excluded=softmax(logsumexp(ll[~near],axis=0)),intervals=[quantiles(x) for x in grid.T],
        probability_near=weights[near].sum())


def gp_evidence(z,ps):
    t=z["t"]
    with np.load(OUT/"epochs.npz") as q:
        tq,yq,eq,det=[q[k] for k in ("tq","yq","eq","det")]
    tests={}
    for name,i in [("primary",t==t),("strict_mask",z["strict"]),("clean_history",z["clean"]),
                   ("subpixel_corrected",t==t)]:
        y=z["adj" if name=="subpixel_corrected" else "y"]
        tests[name]=gridgp(np.r_[t[i],tq],np.r_[y[i],yq],np.r_[t[i]*0,eq],
            np.concatenate([np.repeat("WFI09",i.sum()),det]),
            np.r_[np.zeros(i.sum(),int),1+np.cumsum(np.r_[False,np.diff(tq)>2])],ps)
    main=tests["primary"]
    aliases=[dict(period_hr=p,alias_index_k=k-5,sensitivity_weight=main["excluded"][k],
             **{name+"_weight":o["prob"][k] for name,o in tests.items()}) for k,p in enumerate(ps)]
    sigma,rho,white=[m[1] for m in main["intervals"]]
    gps=[dict(detector=d,sigma_gp=sigma,rho_gp_hr=rho,sigma_white=white) for d in sorted(set(det)|{"WFI09"})]
    y=z["y"]
    phase=[]
    for i in (z["train"],~z["train"]):
        x=basis(t[i])
        c=fit(x,y[i])
        u,v=c[1:3]
        g=np.array([-v,u])/(u*u+v*v)/(2*np.pi)
        blocks=np.floor(2*t[i])
        cov=jack(np.array([fit(x[blocks!=b],y[i][blocks!=b])[1:3] for b in np.unique(blocks)]))
        phase.append([np.arctan2(v,u)/(2*np.pi),g@cov@g])
    ph=(phase[1][0]-phase[0][0]+.5)%1-.5
    err=np.sqrt(sum(v for _,v in phase))
    a=z["train"]
    clean=z["clean"]
    sens=dict(clean_train=int(sum(a&clean)),clean_holdout=int(sum(~a&clean)),
        max_weight_change=max(abs(main["prob"]-tests["clean_history"]["prob"])),
        amplitudes_pp=[np.linalg.norm(fit(basis(t[i]),y[i])[1:3]) for i in (~a,~a&clean)])
    if sum(clean&~a)>2:
        sens["signed"]=signed(t[a|clean],y[a|clean],a[a|clean])
    alt=read(S9/"sensitivity.json")["hold"]
    span=t.max()-tq.min()
    save(OUT/"gp.json",dict(solutions=tests,aliases=aliases,clean_history=sens,
        prior="Equal cell mass on listed (sigma pp, rho h, white pp) grid. Common scales, independent detectors. Flat linear coefficients.",
        fixed_phase=phase,span_hr=span,propagated_formal_cycles=span/R**2*local(t,y)["period_hr"]["err"]))
    return dict(status="WARN",reason=f"Conditional 11 bins, 21 frequencies each with tied jitter scales, "
        f"{span:.2f} h span. No continuous phase posterior or unique cycle count. 2P symmetry from Sprint 9.",
        kernel_name="Matern-3/2",gp_hyperparameters_by_detector=gps,
        gp_timescale_degenerate_with_period=main["probability_near"]>.5,
        phase_consistency_cycles=measurement(ph,err,"cycles"),
        binary_2p_odd_even_diff_pp=measurement(alt["signed_pp"],alt["cluster_se_30"],"pp"),
        alias_hypotheses=aliases,weights_are_conditional_only=True)


def scenes(log):
    """Conditional noise penalty for fitting nearby stars on a fixed scene."""
    import io,tarfile
    from roman_lmc_microstamps import header_tree
    scene=Path("tmp/roman-lmc-discovery/wfi09-fresh_pixels.npz")
    check(sha(scene)==read(S8/"M_inputs.json")["scene"],"scene")
    with np.load(scene) as d:
        sky=d["sky"].T
    dx=(sky-sky[2986])*[np.cos(np.deg2rad(sky[2986,1]))*3600/.11,3600/.11]
    ix=np.flatnonzero(np.linalg.norm(dx,axis=1)<10)
    ids=np.r_[2986,ix[ix!=2986]]
    results={}
    phot=rows(S8/"photometry.csv")
    with tarfile.open(S8/"native_Q.tar") as tar:
        def payload(v,k):
            path="headers/"+v+".asdf" if k=="h" else "stamps/"+v+".npz"
            return (S7/path).read_bytes() if band=="F146" else tar.extractfile(path).read()
        for row in rows(S8/"bands.csv"):
            band=row["band"]
            with np.load(S8/(band+"_apertures.npz")) as ap:
                ref=ap["ids"][1:]
            frames=[]
            profiles=[]
            for a in phot:
                if a["band"]!=band or not a["flux3_uJy"]:
                    continue
                v=a["visit"]
                _,w,ident=header_tree(payload(v,"h"))
                check(ident==(v,a["detector"],band),v)
                with np.load(io.BytesIO(payload(v,"d"))) as frame:
                    f,e,q,o=[frame[k] for k in ("data","err","dq","origin")]
                xy=np.array(w.invert(*sky[np.r_[ids,ref]].T,with_bounding_box=False)).T-o+[float(a["dx"]),float(a["dy"])]
                yy,xx=np.indices(f.shape)
                ok=(q==0)&np.isfinite(f+e)&(e>0)
                for x,y in xy[len(ids):]:
                    r=np.hypot(xx-x,yy-y)
                    sel=ok&(r<3.5)
                    bg=ok&(r>=3.5)&(r<=5)
                    if bg.sum()<10 or not ok[r<1.5].all():
                        continue
                    h=f[sel]-np.median(f[bg])
                    if h.sum()>10*np.linalg.norm(e[sel]):
                        profiles.append(np.stack((r[sel],h/h.sum())))
                x,y=xy[0]
                i=ok&(np.hypot(xx-x,yy-y)<12)
                frames.append((a,xy[:len(ids)],xx[i]-x,yy[i]-y,f[i],e[i].astype(float)))
            check(len(frames)==int(row["measured"]) and len(profiles)>10,"training")
            r,h=np.concatenate(profiles,axis=1)
            knots=np.arange(.125,3.5,.25)
            psf=np.array([np.median(h[abs(r-k)<.125]) for k in knots])
            check(np.isfinite(psf).all(),"PSF support")
            trials=[]
            for a,xy,x,y,f,e in frames:
                p=np.array([np.interp(np.hypot(x-u,y-v),knots,np.maximum(psf,0),right=0) for u,v in xy-xy[0]])
                visible=p.sum(1)>0
                check(visible[0],"target support")
                p=p[visible]
                design=np.column_stack([p.T,np.ones(len(x)),x,y])/e[:,None]
                small=design[:,[0,-3,-2,-1]]
                inv=np.linalg.inv(design.T@design)
                delta=inv[0,0]-np.linalg.inv(small.T@small)[0,0]
                check(delta>=-1e-10,"nested variance")
                scale=float(a["factor_uJy"])/float(a["ensemble"])
                trials.append([a["visit"],fit(design,f/e)[0]*scale,np.sqrt(max(0,delta))*scale,ids[~visible]])
            # Retain single-visit median covariance penalty without a sqrt(N) discount.
            results[band]=dict(profiles=len(profiles),xy_ids=ids,knots=knots,psf=psf,trials=trials,
                fit_uJy=np.median([x[1] for x in trials]),extra_uJy=np.median([x[2] for x in trials]))
            print("scene",band,len(trials),results[band]["fit_uJy"],results[band]["extra_uJy"],flush=True)
    save(OUT/"scene.json",results)
    log("field_psf","succeeded",batch=BATCH,sha256=sha(OUT/"scene.json"))

def luminosity(log):
    import roman_lmc_source_820_pl_science as pl
    pl.CALIBRATION=OUT/"calibration"
    assets=read(OUT/"assets.json")
    names=[*pl.ROMAN,"V","I","OGLE_V","OGLE_I"]
    profiles=[pl.passband(k,assets[k]) for k in names]
    weights=np.array([r[0] for r in profiles])
    zp=np.array([pl.AB_JY if k in pl.ROMAN else m["zero_point_jy"] for k,(_,m) in zip(names,profiles)])
    shapes,kind,library=pl.templates(assets)
    native,grid,evi,grad=pl.forward(shapes,weights,4,5)
    alt={a["band"]:a for a in rows(S8/"phase_sensitivity.csv")}
    sc=read(OUT/"scene.json")
    filters={}
    counts={}
    for a in rows(S8/"bands.csv"):
        k=a["band"]
        counts[k]=int(a["measured"])
        mag=float(a["ab_mag"])
        phase=max(float(a["visit_halfwidth_mag"]),.16)
        cov=pl.LOG_MAG*sc[k]["extra_uJy"]/float(a["median_uJy"])
        filters[k]=dict(filter=k,ab_mag=mag,total_err_mag=np.linalg.norm([float(a["err_mag"]),phase,cov]),
            photon_sky_err_mag=pl.LOG_MAG*float(a["formal_frac"]),neighbor_cov_err_mag=cov,
            psf_sys_err_mag=pl.LOG_MAG*.07,phase_offset_err_mag=phase,detected=True)
    rng=np.random.default_rng(SEED)
    tt=read(OUT/"gp.json")["span_hr"]
    results={}
    for case in ["raw","two_harmonics","eclipses","scene"]:
        mag=np.array([float(alt[k][case]) if case!="scene" else -2.5*np.log10(sc[k]["fit_uJy"]/3.631e9)
                      for k in pl.ROMAN])
        flux=3.631e9*10**(-.4*mag)
        sigma=flux*np.array([filters[k]["total_err_mag"] for k in pl.ROMAN])/pl.LOG_MAG
        for model in ("calspec","blackbody"):
            which=np.flatnonzero(kind==model)
            mags,summary=pl.sample(rng,grid,native,evi,grad,which,(flux,sigma),tuple(range(4)),None,zp,names)
            comparison,_=pl.compare(mags,R,.5/tt,rng)
            results[case+"_"+model]=dict(summary=summary,comparison=comparison,flux=flux,error=sigma)
    y=np.array([f["ab_mag"] for f in filters.values()])
    e=np.array([f["total_err_mag"] for f in filters.values()])
    x=np.column_stack((np.ones(len(y)),[int(k[1:])/100 for k in filters]))
    cov=np.linalg.inv(x.T@(x/e[:,None]**2))
    slope=measurement((cov@x.T@(y/e**2))[1],np.sqrt(cov[1,1]),"mag/um")
    save(OUT/"pl.json",dict(results=results,relations=pl.RIDGE,filters=filters,library=library,counts=counts,
         slope=slope,prior="CCM 0-1.6 Aref weighted uniformly in E(V-I), Rv 2.5,3.1,3.7; 0.2 mag ridge scatter",
         assumption="Apparent OGLE LMC ridges. Adopted distance modulus 18.49 for absolute magnitude illustration only."))
    log("luminosity","succeeded",batch=BATCH,sha256=sha(OUT/"pl.json"))


def physics(log):
    pl=read(OUT/"pl.json")
    s=pl["results"]["raw_calspec"]
    i=s["summary"]["ogle_instrument"]["I0"]["median"]
    predict=s["comparison"]["ogle_instrument"]["fundamental"]["I0"]["expected_mag"]
    overlap=read(OUT/"overlap_retry.json")
    hits=sum(overlap["esa_"+mission]["n"] for mission in ("hst","jwst"))
    context=read(S7/"catalog_match.json")["context"]
    return stage(5,dict(status="WARN",reason=f"8 finite-aperture bands. Synthetic I0 {i:.3f} vs LMC fundamental {predict:.3f} mag. "
        "Radial PSF check with fixed geometry, incomplete joint dither fit. ESA HST/JWST footprint rows "+str(hits)+".",
        scene_components_count=len(read(OUT/"scene.json")["F062"]["xy_ids"]),joint_multidither_forced_astrometry=False,
        oversampled_psf_used=True,filter_measurements=list(pl["filters"].values()),
        excluded_neighbor_catalog_photometry=[dict(catalog=c["catalog"],separation_arcsec=c["separation_arcsec"],
            reason="Unresolved counterpart association") for c in context],
        hst_jwst_archive_overlap=hits>0,excluded_physical_classes=[],viable_physical_classes=["binary","pulsator"],
        n_exposures_per_filter=pl["counts"],sed_slope_ab_per_um=pl["slope"],best_template_delta_chi2=None),log)


def catalogs(log):
    c=read(S7/"catalog_match.json")
    table=rows(S7/"catalogs.csv")
    check(len(set(a["catalog"] for a in table))==len(table)==c["catalogs_with_association_coverage"]==25
          and c["context_coverage_complete"] and all(a["status"]=="queried" for a in table),"catalogs")
    gp=read(OUT/"gp.json")
    centers=[1/(n*r["period_hr"]) for r in gp["aliases"] for n in [1,2]]
    hits=[a for a in c["context"] if a["variability_candidate_flag"] and
          any(abs(1/p-x)<1/gp["span_hr"] for p in a["catalog_periods_h"] for x in centers)]
    variables=sum(a["variability_candidate_flag"] for a in c["context"])
    check(sum(int(r["variable_2"]) for r in table)==c["variable_matches_within_2_arcsec"],"cone counts")
    save(OUT/"context.json",dict(catalogs=table,context=c["context"],frequency_matches=hits))
    stage(6,dict(status="PASS" if not variables else "WARN",catalogs_queried_count=len(table),
        reason=f"Reused sealed Sprint 7 cones. {variables} flagged variables in 5 arcsec, {len(hits)} period matches. "
        "No catalog association does not prove novelty.",association_cone_arcsec=2.,context_cone_arcsec=5.,
        known_variable_matches_within_association_cone=c["variable_matches_within_2_arcsec"],
        nearest_catalog_source_arcsec=min(a["separation_arcsec"] for a in c["context"]),
        period_or_2p_match_in_context_cone=bool(hits)),log)


def complete_history(z,log):
    # Retain the preliminary hygiene record intact, then link the measured
    # clean-history sensitivity into a separate, final evidence ledger.
    import shutil
    intake=OUT/"intake"
    INP.rename(intake)
    seal(intake)
    INP.mkdir()
    shutil.copyfile(intake/"run.json",INP/"run.json")
    def prior(i):
        fields=read(intake/(STAGES[i]+".json"))
        del fields["sqlite_run_id"]
        return fields
    if not stage(0,prior(0),log):
        return
    ps=epochs(z)
    model=gp_evidence(z,ps)
    history=read(OUT/"gp.json")["clean_history"]
    initial=prior(1)
    full,clean=history["amplitudes_pp"]
    a,b=history["signed"]["n"]
    initial["persistence_history"]["clean_history_checks"]=[dict(cohort=1,training_visits=a,holdout_visits=b,
        full_amplitude_pp=full,clean_amplitude_pp=clean,block_test=history["signed"]["test"],
        alias_weights=[dict(period_hr=r["period_hr"],full_weight=r["primary_weight"],clean_weight=r["clean_history_weight"])
                       for r in model["alias_hypotheses"]])]
    initial["reason"]=initial["reason"].replace("Strict full-history stability needs review.",
        f"{b} clean test visits. Amplitude {full:.3f} to {clean:.3f} pp, maximum weight change {100*history['max_weight_change']:.3f} pp.")
    if stage(1,initial,log) and timing(z,log) and spatial(z,ps,log) and stage(4,model,log):
        luminosity(log)
        if physics(log):
            catalogs(log)


def science(log):
    with np.load(OUT/"inputs.npz") as z:
        if not (OUT/"stop.json").exists():
            complete_history(z,log)
    seal(INP)
    data=verify(INP,OUT/"verified")
    check(data["run_id"]==BATCH,"receipt")
    print(data["stage_7_decision"])
    log("verified","succeeded",batch=BATCH,sha256=sha(OUT/"verified/gate_receipt.json"))

def report(log):
    import shutil
    from jsonschema import Draft202012Validator
    root=OUT/"verified"
    path=root/"gate_receipt.json"
    d=read(path)
    Draft202012Validator(read(Path("docs/protocols/gate_schema.json"))).validate(d)
    check(d["run_id"]==BATCH and d["candidate_id"]==KEY,"identity")
    for p in [root,INP,OUT/"intake"]:
        ledger(p/"progress.sqlite3")
    with closing(sqlite3.connect(DB)) as db:
        versions=dict(db.execute("select replace(r.job,'sprint10-',''),json_extract(e.details,'$.code') from runs r join events e on e.run_id=r.id where e.stage='begin'"))
    code=OUT/"code"
    code.mkdir()
    for job,digest in versions.items():
        src=Path("src/roman_lmc_sprint10.py") if job=="report" else Path("snapshots")/(job+".py")
        check(sha(src)==digest,job)
        shutil.copyfile(src,code/(job+".py"))
    for f in ["src/roman_verification.py","src/roman_block_null.py","docs/protocols/gate_schema.json",
              "docs/protocols/VERIFICATION_PROTOCOL.md","scripts/run_roman_lmc_sprint10.sh"]:
        shutil.copyfile(f,code/Path(f).name)
    if any(d[k]["status"] in ["SKIPPED","FAIL"] for k in STAGES):
        shutil.copyfile(root/"summary.md",OUT/"report.md")
        return
    s1,s2,s3,s4=[d[k] for k in STAGES[1:5]]
    w=read(OUT/"windows.json")
    pos=read(OUT/"positions.json")
    ref=rows(S9/"visits.csv")[0]["visit"]
    origin=datetime.fromisoformat(pos[ref]["mid"])
    windows=[]
    for name,mask in [("Measured",lambda r:r["used"]),("Outside Sprint 8",lambda r:not r["local"]),
                      ("All on silicon",lambda r:True)]:
        t=np.array([(datetime.fromisoformat(r["mid"])-origin).total_seconds()/3600
                    for r in pos.values() if r["margin"]>=26 and mask(r)])
        occ=np.histogram2d(t,t%8.4,bins=([0,8.4,16.8],np.linspace(0,8.4,25)))[0]>0
        windows.append(dict(sample=name,n=len(t),bins=occ.sum(axis=1),both=occ.all(0).sum(),occupied=occ))
    save(OUT/"phase_coverage.json",windows)
    gp=read(OUT/"gp.json")
    pl=read(OUT/"pl.json")["results"]
    fit=s2["per_detector_fits"][0]
    alias=next(r for r in s4["alias_hypotheses"] if r["alias_index_k"]==0)
    odd=s4["binary_2p_odd_even_diff_pp"]
    primary=pl["raw_calspec"]
    synthetic=primary["summary"]["ogle_instrument"]
    trial=primary["comparison"]["ogle_instrument"]
    a=w["all_late"]
    b=w["not_in_s8_stamps"]
    text=[f"# Sprint 10 · {KEY}", "",
        f"Run `{BATCH}` · v{d['policy_revision']} · **{d['stage_7_decision']['tier']}**","",
        "The changing light repeats near 4.2 hours. The data leave its cause open. No new exposures were requested.","",
        f"Receipt SHA-256 `{sha(path)}`. See `outputs/roman-verification/{BATCH}/verified/gate_receipt.json`.","",
        "| Gate | Status | Evidence |","|---|---|---|"]
    for key in STAGES:
        text.append(f"| {key} | {d[key]['status']} | {d[key]['reason']} |")
    text+=["","## Timing and localization","",
        f"Formal WFI09 fit on {fit['usable_exposures']} visits gives {fit['period_hr']['value']:.5f} ± {fit['period_hr']['err']:.5f} h "
        f"and {fit['semiamplitude_pct']['value']:.2f} ± {fit['semiamplitude_pct']['err']:.2f}% first-harmonic semiamplitude. "
        "The fit errors assume independent residuals. The half-hour signed block test uses the earlier 208 visits to predict 194 later visits. "
        f"Adding the harmonic lowers withheld RMS from {s2['withheld_model_rms_pp']['single_frequency']:.2f} to {s2['withheld_model_rms_pp']['two_frequency']:.2f} percentage points. "
        "The two-trial adjustment covers the specified timing hypotheses only. The earlier search involved more trials.","",
        "The localization uses the existing native-pixel PSF and moment operators with the frame gain undone. "
        "The leakage estimates cover linear transfers on the registered apertures. The observed time variation could still be diluted.","",
        f"The 4.2 h bin carries {100*alias['primary_weight']:.3f}% conditional weight across 11 cycle counts. "
        f"The required bin centers in hours are {s4['alias_periods_to_report_hr']}. "
        "The weights condition on a common two-harmonic model fitted to Dataset M and 46 Q F146 visits. "
        "The grid integrates 21 equal frequency steps per bin and 80 Matérn noise combinations, sharing noise scales across independent detector processes. "
        f"The formal period error alone propagates to {gp['propagated_formal_cycles']:.2f} cycles across the baseline. "
        f"The earlier test of alternating minima at 8.4 h gave {odd['value']:.2f} ± {odd['err']:.2f} percentage points. "
        "Even a unique brightness period would permit nearly equal eclipses.","",
        "## LMC period–luminosity test","",
        "Synthetic OGLE-system magnitudes from Roman F062, F106, F158 and F213 use CALSPEC spectra, CCM extinction with a 0–1.6 mag V-scale grid, "
        "three extinction laws (R_V 2.5, 3.1 and 3.7) and uniform color-excess weighting. "
        "The intervals contain the middle 68% of conditional draws. Uncertainty includes a 0.16 mag phase floor, the archived calibration and formal ERR terms, "
        "a PSF floor and a conditional neighbor covariance penalty from fitting the same local positions with a 0.25 px radial profile. "
        "Other bands remain in the eight-band slope and scene checks. No blended catalog colors enter the fit.","",
        "| Quantity | Inferred | Fundamental | First overtone |","|---|---:|---:|---:|"]
    for k in ("I0","V0","W_I"):
        r=synthetic[k]
        text.append(f"| {k} | {r['median']:.2f} ({r['p16']:.2f}–{r['p84']:.2f}) | {trial['fundamental'][k]['expected_mag']:.2f} | {trial['first_overtone'][k]['expected_mag']:.2f} |")
    values=[s["summary"]["ogle_instrument"]["I0"]["median"] for s in pl.values()]
    text+=["",f"At an illustrative LMC distance modulus of 18.49, the central absolute I magnitude is {synthetic['I0']['median']-18.49:.2f}. "
        f"Synthetic I0 medians span {min(values):.2f}–{max(values):.2f} across the raw, phase-corrected and scene fits with CALSPEC and blackbody spectra. "
        "These reductions share data. The object is fainter than both [OGLE LMC δ Scuti relations](https://acta.astrouw.edu.pl/Vol73/n2/pdf/pap_73_2_1.pdf#page=16) "
        "at 0.175 days. The 0.35-day alternative lies outside that classification range. Membership and binarity remain unproven.","",
        "## Coverage before acquisition","",
        f"The late M sequence spans {a['span_hr']:.2f} h, but gaps longer than five minutes break it into runs of at most {a['longest_hr']:.2f} h. "
        f"The {b['n']} visits outside the 438 Sprint 8 stamps reach {b['longest_hr']:.2f} h continuously. "
        "The early M pointings miss the target. The prior Q data provide a separated timing check. "
        "Counts below use 24 phase bins in each of two consecutive 8.4 h intervals starting at the first science midpoint. "
        "They measure sampling before any new quality cuts.","",
        "| Sample | Visits | First interval | Second interval | Bins in both |","|---|---:|---:|---:|---:|"]
    for r in windows:
        text.append(f"| {r['sample']} | {r['n']} | {r['bins'][0]}/24 | {r['bins'][1]}/24 | {r['both']}/24 |")
    text+=["","| Predicted trough (hours from first midpoint) | Measured | Outside stamps | On silicon |","|---:|---:|---:|---:|"]
    for r in w["minima"]:
        if r["n"]:
            text.append(f"| {r['hour']:.2f} | {r['science']} | {r['outside']} | {r['n']} |")
    text+=["","These ±0.504 h windows use the Sprint 9 contact template. The counts are predictions, not observed eclipses. "
        "The 31 visits at the missing trough offer a targeted follow-up after freezing the predicted depths. "
        "Do not treat that window as an independent pair of orbits.","",
        "The SQLite ledgers, source snapshots, phase coverage, likelihood grids, earlier data hashes and synthetic photometry accompany the receipt. "
        "All science ran offline with 1.5 CPUs, a 2 GiB memory and swap ceiling and one numerical thread. Only archive queries and calibration metadata or reference files used network access."]
    (OUT/"report.md").write_text("\n".join(text)+"\n")
    log("report","succeeded",batch=BATCH,sha256=sha(OUT/"report.md"))


if __name__=="__main__":
    job=sys.argv[1]
    check(network_disabled()==(job not in ("metadata","retry")),"network")
    check(sha(S9/"SHA256SUMS")==LOCK and sha(S8/"SHA256SUMS")==read(S9/"inputs.json")["prior"]
          and sha(S7/"SHA256SUMS")==read(S8/"plan.json")["prior"],"prior seal")
    OUT.mkdir(exist_ok=True)
    for root in [S7,S8,S9]:
        ledger(root/"progress.sqlite3")
    with progress_run(DB,"sprint10-"+job) as log:
        log("begin","succeeded",batch=BATCH,code=sha(Path(__file__)),image=os.environ["IMAGE"],seed=SEED,
            cpu=1.5,memory_gib=2,offline=network_disabled())
        globals()[job](log)
        log("end","succeeded",batch=BATCH,peak_mib=peak())
    ledger(DB)
    seal(OUT)

