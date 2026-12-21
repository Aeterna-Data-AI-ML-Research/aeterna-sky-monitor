"""Offline follow-up of the six exploratory objects in the Sprint 1 WFI09 roster."""
import csv
import json
import os
import re
from pathlib import Path
from contextlib import closing
import sqlite3
import numpy as np
from astropy.coordinates import SkyCoord
from astropy.time import Time
from astropy.table import Table
from astropy.utils import iers
from scipy.stats import f as f_dist
from roman_lmc_open_leads_verify import (preflight, digest, load, dump, seal_input, STAGES,
    screen_leads, peak_mib, park_rows, write_receipts, screening_document, render_screening, utc_now,
    unavailable, split_window, POLICY_REVISION, IMAGE, HOLD_BLOCKS_NEEDED)
from roman_lmc_receipts import identify, require, validate_final, check_db
from roman_verification import verify, SCHEMA
from roman_verification_timing import persistence, gp_profile, fit_linear, waves
from roman_verification_pixels import phase_maps
from progress import network_disabled, parse_sha256sums

iers.conf.auto_download = False
D = Path("outputs/roman-lmc-discovery")
T = Path("tmp/roman-lmc-discovery")
R = D/"repeat-audit"
A = Path("outputs/roman-lmc-180283-review/20261212T140500Z")
B = Path("outputs/roman-wfi09-blind45/20261214T110711Z")
S = Path("outputs/roman-verification/20261218T092605Z-sprint1")
O = Path("result")
Q = D/"target_followups/wfi09-fresh-8649"
archive = Path(os.environ["ROMAN_ARCHIVE"])
hashes = {}
verified = {}
seed = 20261212  # roman_block_null.block_sign_test default


def rows(p):
    with p.open() as f:
        return list(csv.DictReader(f))


def check(p, expected=None):
    actual = digest(p)
    require(actual == (expected or hashes[str(p)]), f"Bad digest for {p}")
    verified[str(p)] = actual
    return p


def verify_inputs():
    for root in (A, B, D, R, D/"confirmation", D/"offline-refinement", S):
        sums = parse_sha256sums((root/"SHA256SUMS").read_text())
        hashes.update({str(root/k): v for k,v in sums.items()})
    batch = load(check(S/"leads.json"))
    prev = load(check(S/"producer_summary.json"))
    keys = {r["candidate_id"] for r in prev if r["tier"] == "TIER_3_EXPLORATORY"}
    batch["leads"] = [r for r in batch["leads"] if r["candidate_id"] in keys]
    require(len(keys) == len(batch["leads"]) == 6, "Unexpected roster")
    for r in batch["leads"]:
        k = r["candidate_id"]
        doc = load(check(S/k/"verification/gate_receipt.json"))
        require(doc["run_id"] == r["run_id"] and doc["stage_7_decision"]["tier"] == "TIER_3_EXPLORATORY", k)
        p = r["patch"]
        check(T/f"{p}_pixels.npz",load(check(D/f"{p}_extraction.json"))["checkpoint_sha256"])
    check(B/"curves.npz")
    micro = load(check(R/"repeat-micro-acquire_report.json"))["results"]
    require(len(micro) == 438, "Unexpected microstamp count")
    for r in micro:
        check(T/"repeat-audit/micro-stamps"/(r["visit"]+".npz"),r["stamp_sha256"])
    return batch, micro


def clocks(micro):
    """Reuse checked midpoint UTC and project the archived ICRS state at each new position."""
    meta = {r["visit"]:r for r in rows(check(A/"clock.csv")) if r["detector"]=="WFI09"}
    external = {r["visit"]:r for r in micro}
    require(len(meta)==579 and set(external)<=set(meta),"Exposure census")
    pos = []
    for v,r in meta.items():
        root = T/"repeat-audit/micro-headers" if v in external else A/"headers"
        path = check(root/(v+".asdf"),r["sha256"])
        h = path.read_bytes()
        require(v.encode() in h and b"WFI09" in h, v)
        e = re.search(rb"\n    ephemeris: \{([^}]+)\}",h)[1].decode()
        fields = dict(x.strip().split(": ",1) for x in e.split(","))
        require(fields["ephemeris_reference_frame"]=="ICRS/BCRS" and fields["type"]==r["vector"],v)
        dt = float(r["ephem_dt_s"])
        require(abs(dt)<300,v)
        pos.append([float(fields["spatial_"+a])+dt*float(fields["velocity_"+a]) for a in "xyz"])
    mids = Time([r["mid_utc"] for r in meta.values()], scale="utc").tdb
    return meta,mids.jd,np.asarray(pos)


def times(lead, clock):
    meta,mids,pos = clock
    u = SkyCoord(lead["ra_deg"],lead["dec_deg"],unit="deg").cartesian.xyz.value
    bjds = mids + (pos@u)/299792.458/86400
    return dict(zip(meta, (bjds-2461374.5)*24))


def split(t,y,e,train,p):
    x = persistence(t,y,e,train,[p])
    x["halves"] = bool(split_window(t,y,e,train,p,x["coefficients"]))
    x["semiamplitude_pp"] = float(np.linalg.norm(x["coefficients"]))
    return x


def power(t,y,p):
    valid = np.isfinite(y)
    if valid.sum()<12:
        return None
    t,y = t[valid],y[valid]
    X = np.c_[np.ones(len(t)),waves(t,[p])]
    b = np.linalg.lstsq(X,y,rcond=None)[0]
    sse = np.sum((y-X@b)**2)
    improvement = np.sum((y-y.mean())**2)-sse
    return float(f_dist.sf(max(0,improvement)*(len(y)-3)/(2*max(1e-25,sse)),2,len(y)-3))


def harmonics(t,y,e,p):
    def model(periods):
        X = np.c_[np.ones(len(t)),waves(t,periods)]
        coef = np.linalg.lstsq(X/e[:,None], y/e,rcond=None)[0]
        rms = np.mean(((y-X@coef)/e)**2)
        return len(t)*np.log(rms)+X.shape[1]*np.log(len(t))
    return float(model([p,p/2,2*p,2*p/3])-model([p,p/2]))


def references(z, i, p, t, train, y):
    xy=z["centers"][:,i]
    loc=z["xy"]
    dist=np.linalg.norm(loc-loc[i],axis=1)
    ok=z["eligible"].astype(bool)&~z["saturated"].astype(bool)&(dist>12)
    flux=z["flux"]
    bright=z["brightness"]
    refs=np.where(ok)[0]
    refs=refs[np.argsort(dist[refs]/300 + abs(np.log(bright[refs]/bright[i])))]
    comp=[]
    for j in refs:
        if np.isfinite(flux[:,j]).mean()<.9: continue
        comp.append(int(j))
        if len(comp)==10:break
    ref=[dict(source=j, p_at_P=power(t,flux[:,j],p), p_at_2P=power(t,flux[:,j],2*p)) for j in comp]
    a=xy%1*2*np.pi
    X=np.c_[np.ones(len(t)),np.cos(a),np.sin(a)]
    test=~train&np.isfinite(y)
    fit=train&np.isfinite(y)&(t<t[test].min()-.5)
    if fit.sum()<6:raise ValueError("Missing buffered training data")
    b=np.linalg.lstsq(X[fit],y[fit],rcond=None)[0]
    new=y-(X@b-b[0])
    old_rms=float(y[test].std())
    new_rms=float(new[test].std())
    window=np.abs(np.exp(2j*np.pi*t/p).mean())**2
    return dict(comparisons=ref,window_at_P=window,train_after_buffer=int(fit.sum()),
                test_before_pp=old_rms,test_corrected_pp=new_rms,used_for_grade=False,
                edge_px=float(np.minimum(xy,4087-xy).min()),gain_p=power(t,z["factor"].reshape(len(t),-1)[:,0],p),
                x_p=power(t,xy[:,0],p),y_p=power(t,xy[:,1],p))


def stamp_quality(images,centers,vis):
    yy,xx=np.indices(images.shape[1:])
    radius=np.hypot(xx-centers[:,0,None,None],yy-centers[:,1,None,None])
    flags=np.bitwise_or.reduce(np.where(radius<=1.5,images.astype("uint32"),0),axis=(1,2))
    return dict(n=len(vis),saturation=int(np.sum(flags&2>0)),jumps=int(np.sum(flags&4>0)),
                persistence=int(np.sum(flags&32>0)),clean=int(np.sum(flags==0)))


def follow(lead,time,micro):
    k=lead["candidate_id"]
    if k.endswith(("-4732","-2986")):
        data=[r for r in rows(check(R/"microstamp_lightcurves.csv"))
              if r["source"]==str(lead["source"]) and r["patch"]==lead["patch"]]
        assert len(data)==438
        u=[(r["visit"],100*float(r["fractional_flux"]),100*float(r["fractional_error"])) for r in data if r["usable"]=="True"]
        label="micro"
    elif k.endswith("-8649"):
        data=rows(check(Q/"independent_lightcurve.csv"))
        norm=np.nanmedian([float(r["target_flux"]) for r in data])
        u=[(r["visit"],100*(float(r["target_flux"])/norm-1),100*float(r["target_error"])/norm) for r in data]
        label="scene"
    elif not k.endswith("-631"):
        data=rows(check(D/"confirmation/targets"/(k+"_light_curve.csv")))
        u=[(r["visit"],100*float(r["flux"]),100*float(r["error"])) for r in data if r["usable"]=="True"]
        label="confirmation"
    else:
        return "none",[]
    return label,[r for r in u if r[0] in time and np.isfinite(r[1:]).all() and r[2]>0]


def raw_samples(frames,k,time):
    j=list(frames["keys_order"]).index(k)
    im,err,dq=[frames[x][:,j] for x in ("data","err","dq")]
    xy=frames["xy"][:,j]-frames["origin"][:,j]
    vis=frames["visit"]
    q=stamp_quality(dq,xy,vis)
    flux=[]
    samples=[]
    yy,xx=np.indices(im.shape[1:])
    for v,a,b,d,c in zip(vis,im,err,dq,xy):
        if v not in time or not np.isfinite(c).all():continue
        radius=np.hypot(xx-c[0],yy-c[1])
        valid=(d==0)&np.isfinite(a)&np.isfinite(b)&(b>0)
        ap=radius<=3
        sky=(radius>6)&(radius<=10)&valid
        if not valid[radius<1.5].all() or valid[ap].mean()<.9 or sky.sum()<50:continue
        m=valid&ap
        f=(a[m]-np.median(a[sky])).sum()
        fe=np.sqrt(np.sum(b[m]**2)+m.sum()**2*np.median(b[sky])**2/sky.sum())
        flux.append((str(v),float(f),float(fe)))
        samples.append((str(v),time[v],a,b,d,(c-15)[None,:]))
    q["late_usable"]=len(flux)
    if flux:
        norm=np.median([f for v,f,e in flux])
        if norm>0:flux=[(v,100*(f/norm-1),100*e/norm) for v,f,e in flux]
        else:flux=[]
    return q,flux,samples


def phase_check(k,period,coef,tm,micro,samples):
    if k.endswith(("-4732","-2986")):
        samples=[]
        for r in micro:
            if k not in r["keys"]:continue
            v=r["visit"]
            j=r["keys"].index(k)
            with np.load(T/"repeat-audit/micro-stamps"/(v+".npz")) as z:
                c=z["centers"][j]-z["origins"][j]-25
                cut=[z[name][j,10:41,10:41] for name in ("data","err","dq")]
                samples.append((v,tm[v],*cut,c[None,:]))
    if len(samples)<20:return {"error":"Only %d usable independent native scenes"%len(samples)}
    try:
        m,_,_=phase_maps(samples,[period],coef)
        return m
    except (ValueError,np.linalg.LinAlgError) as exc:
        return dict(error=str(exc),n=len(samples))


def sed(k):
    if k!="wfi09-fresh-8649":return None
    points=rows(check(Q/"dataset_q_photometry.csv"))
    meta=load(check(Q/"dataset_q_manifest.json"))
    use=[r for r in points if r["ab_mag"] and np.isfinite(float(r["ab_mag"])) and float(r["ab_mag_error"])>0]
    assert all(r["cutout_sha256"]==meta[r["filter"]]["cutout_sha256"] for r in use)
    out=dict(status={r["filter"]:r["status"] for r in points},bands=len(use))
    if len(use)>1:
        w=np.array([1/float(r["ab_mag_error"])**2 for r in use])
        X=np.array([[1,int(r["filter"][1:])/100] for r in use])
        y=np.array([float(r["ab_mag"]) for r in use])
        cov=np.linalg.inv(X.T@(X*w[:,None]))
        out.update(chi2_flat=float(w@(y-np.average(y,weights=w))**2),dof=len(y)-1,
                   slope=float((cov@(X.T@(w*y)))[1]),slope_err=float(np.sqrt(cov[1,1])))
    return out


def catalog_scan(lead):
    target=SkyCoord(lead["ra_deg"],lead["dec_deg"],unit="deg")
    records=[]
    def add(name,sky,names,coverage):
        sep=target.separation(sky).arcsec
        hits=[dict(source=str(names[j]),separation_arcsec=float(sep[j])) for j in np.flatnonzero(sep<=5)]
        records.append(dict(name=name,coverage=coverage,hits=hits))
    paths=list(sorted(Path("data/ogle-lmc").glob("*-ident.dat"))) + [D/"catalogs/ogle_iii_lpv_ident.dat"]
    for file in paths:
        if str(file) in hashes:
            check(file)
            state="verified"
        else:
            state="cache_unverified"
        ids=[];positions=[]
        for line in file.read_text().splitlines():
            a=line.split()
            if not a or not a[0].startswith("OGLE"):continue
            if file.name=="hb-ident.dat":
                parts=a[2:8]
            else:
                pair=re.search(r"(\d+):(\d+):([\d.]+)\s+(-\d+):(\d+):([\d.]+)",line)
                if not pair:continue
                parts=pair.groups()
            h,m,s,d,n,z=map(float,parts)
            ids.append(a[0])
            positions.append((15*(h+m/60+s/3600),d-n/60-z/3600))
        add(file.name,SkyCoord(*np.array(positions).T,unit="deg"),ids,state)
    for file in sorted((D/"catalogs").glob(lead["patch"]+"_*.json")):
        doc=load(check(file))
        name=file.stem.split("_",1)[1]
        state=doc["status"]
        if "cone_deg" not in doc or target.separation(SkyCoord(*doc["cone_deg"],unit="deg")).arcsec+5>doc["radius_arcsec"]:
            state="incomplete_5arcsec_cone"
        if not doc.get("tables"):
            records.append(dict(name=name,coverage=state,hits=[]))
        for meta in doc.get("tables",[]):
            table=Table.read(check(file.parent/meta["file"],meta["sha256"]),format="ascii.ecsv")
            if not len(table):
                records.append(dict(name=name,coverage=state,hits=[]))
                continue
            if "RA_ICRS" in table.colnames:
                ra,dec=np.array(table["RA_ICRS"]),np.array(table["DE_ICRS"])
                if "pmRA" in table.colnames:
                    mx,my=[np.nan_to_num(np.ma.asarray(table[k],float).filled(np.nan)) for k in ("pmRA","pmDE")]
                    ra+=mx*10.9/3.6e6/np.cos(np.deg2rad(dec))
                    dec+=my*10.9/3.6e6
                sky=SkyCoord(ra,dec,unit="deg")
            else:
                ra,dec=table["RAJ2000"],table["DEJ2000"]
                sky=SkyCoord(ra,dec,unit=("hourangle","deg") if ra.dtype.kind in "SUO" else "deg")
            names=next((table[k] for k in ("Source","EROS-ID","Star","MACHO","OGLE","ID","Name") if k in table.colnames),np.arange(len(table)))
            add(name,sky,names,state)
    return records


def history(samples,tm):
    frames={v:(dq,origin,center) for v,dq,origin,center in samples}
    counts=dict(expected=0,verified=0,flagged=0,immediate_clean=0)
    clean=[]
    for v,(dq,origin,c) in frames.items():
        x,y=np.rint(c).astype(int)
        yy,xx=np.mgrid[y-2:y+3,x-2:x+3]
        mask=np.hypot(xx-c[0],yy-c[1])<=1.5
        xx,yy=xx[mask],yy[mask]
        preds=sorted((j for j in tm if 0<tm[v]-tm[j]<=.5),key=tm.get)
        counts["expected"]+=len(preds)
        good=[]
        for j in preds:
            if j not in frames:continue
            q,o,_=frames[j]
            a,b=xx-o[0],yy-o[1]
            if a.min()<0 or b.min()<0 or a.max()>=q.shape[1] or b.max()>=q.shape[0]:continue
            counts["verified"]+=1
            if np.any(q[b,a].astype(np.uint32)&34):counts["flagged"]+=1
            else:good.append(j)
        if preds and preds[-1] in good:
            counts["immediate_clean"]+=1
            if len(preds)==len(good):clean.append(v)
    return dict(**counts,fully_clean=clean)


def measure(lead,clock,micro,frames):
    k=lead["candidate_id"];p=lead["period_hours"];patch=lead["patch"];i=int(lead["source"])
    tm=times(lead,clock)
    print("Checking",k,flush=True)
    with np.load(T/f"{patch}_pixels.npz") as z:
        assert np.allclose(z["sky"][:,i],[lead["ra_deg"],lead["dec_deg"]],rtol=0,atol=1e-7)
        visits=list(map(str,z["visit"]))
        assert set(visits)==set(lead["discovery_visit_ids"]+lead["holdout_visit_ids"])
        tr=np.isin(visits,lead["discovery_visit_ids"])
        flux=z["flux"][:,i]
        e=z["error"][:,i].astype(float)
        t=np.array([tm[v] for v in visits])
        norm=np.nanmedian(flux[tr])
        y=100*(flux.astype(float)/norm-1);e=100*e/norm
        ok=np.isfinite(y)&np.isfinite(e)&(e>0)
        refs=references(z,i,p,t,tr,y)
        flags=z["flags"][:,i]
        centers=z["centers"][:,i]
        strict=flags==0
        refs.update(roll_p=power(t,np.array([float(clock[0][v]["pa_v3_deg"]) for v in visits]),p),
                    aggregate_dq_nonzero=int(np.count_nonzero(flags)))
    original=split(t[ok],y[ok],e[ok],tr[ok],p)
    native,raw,samples=raw_samples(frames,k,tm)
    label,ext=follow(lead,tm,micro)
    if label=="none":label,ext="native45",raw
    ext=sorted([r for r in ext if r[0] not in visits],key=lambda r:tm[r[0]])
    power_extra=len(ext)>=12
    if power_extra:
        train_ids=visits
        test_ids=[r[0] for r in ext]
        train=np.r_[np.ones(ok.sum(),bool),np.zeros(len(ext),bool)]
        times_all=np.r_[t[ok],[tm[v] for v in test_ids]]
        yy=np.r_[y[ok],[r[1] for r in ext]]
        ee=np.r_[e[ok],[r[2] for r in ext]]
        test=split(times_all,yy,ee,train,p)
    else:
        train_ids=lead["discovery_visit_ids"];test_ids=lead["holdout_visit_ids"]
        test=original
    assert set(train_ids).isdisjoint(test_ids) and len(test_ids)==len(set(test_ids))
    print(k,label,len(ext),test["components"],flush=True)
    with np.load(check(D/"candidate_native_stamps"/f"{patch}_{i}.npz")) as z:
        core=stamp_quality(z["dq"],z["native_center"]-z["native_origin"],z["visit"])
    j=list(frames["keys_order"]).index(k)
    hist=[(str(v),q,o,c) for v,q,o,c in zip(frames["visit"],frames["dq"][:,j],frames["origin"][:,j],frames["xy"][:,j])
          if v in tm and np.isfinite(c).all() and np.all(c>=15) and np.all(c<4073)]
    if label=="micro":
        for a in micro:
            v=a["visit"]
            if k not in a["keys"]:continue
            j=a["keys"].index(k)
            with np.load(T/"repeat-audit/micro-stamps"/(v+".npz")) as z:
                hist.append((v,z["dq"][j],z["origins"][j],z["centers"][j]))
    past=history(hist,tm)
    phase=phase_check(k,p,test["coefficients"],tm,micro,samples)
    gp=gp_profile(t[ok],y[ok],e[ok],[p],np.zeros(ok.sum()),strict[ok])
    print(k,"GP",gp["converged"],"DIA",str(phase.get("modes",phase.get("error")))[:125],flush=True)
    cat=catalog_scan(lead)
    return dict(source=k,period=p,original=original,primary=test,additional_source=label,additional_usable=len(ext),
                raw45=native,discovery_core=core,diagnostics=refs,history=past,phase=phase,gp=gp,sed=sed(k),catalog=cat,
                delta_bic_2P_minus_P=harmonics(t[ok],y[ok],e[ok],p),train=train_ids,holdout=test_ids,
                bjd_tdb={v:float(tm[v]/24+2461374.5) for v in train_ids+test_ids})


def grade(r,lead,root):
    k=r["source"];p=r["period"]
    x=r["primary"];a=x["components"][0];b=a["block_test"]
    past=r["history"]
    refs=r["diagnostics"]
    prov=dict(status="WARN",docker_image_digest=IMAGE,network_disabled=True,cpu_limit=1.5,memory_limit_gib=2,
              peak_memory_mib=peak_mib(),sqlite_integrity_ok=True,archived_files_verified=len(verified),
              discovery_visit_ids=r["train"],holdout_visit_ids=r["holdout"],
              reason="Retrospective WFI09 follow-up. Original search and follow-up data previously inspected. No preregistration.")
    n=len(r["bjd_tdb"])
    hygiene=dict(status="UNAVAILABLE",time_scale="BJD_TDB_MIDPOINT",bjd_converted_count=n,total_exposures_count=n,
        min_edge_margin_px=refs["edge_px"],
        reason=f"Midpoint BJD_TDB for {n}/{n}. Verified {past['verified']}/{past['expected']} within-block predecessor checks on available native scenes. Full detector history and clean-history alias stability unavailable.")
    status=b["outcome"]
    if status=="PASS":
        status="UNAVAILABLE" if x["halves"] else "FAIL"
    timing=dict(status=status,discovery_exposures=len(r["train"]),holdout_exposures=len(r["holdout"]),
        block_null_tests=[b],null_test_draws=b["draws"],null_test_exceedances=b["exceedances"],trials_factor_n=1,
        split_window_passed=x["halves"],selected_complexity_model="single_frequency",
        withheld_model_rms_pp={"single_frequency":x["full_rms_pp"]},
        reason=f"{r['additional_source']} fixed P={p:.8g} h, signed scale {a['signed_scale']:.4g}, p={b['p']:.6g}, {b['active_blocks']} active half-hour blocks. Split halves passed={x['halves']}. No independent period SE.")
    phase=r["phase"]
    spatial=unavailable(f"Native phase check: {str(phase.get('error') or phase['modes'][0].get('error') or phase['modes'][0].get('radial_px'))}. No validated wing leakage bound.")
    gp=r["gp"]["aliases"][0]
    aliases=[dict(period_hr=v,primary_weight=w,strict_mask_weight=u,alias_index_k=j-2)
             for j,(v,w,u) in enumerate(zip(gp["primary"]["peaks"],gp["primary"]["weights"],gp["strict"]["weights"]))]
    gpstage=dict(status="UNAVAILABLE",alias_hypotheses=aliases,weights_are_conditional_only=True,
                 reason="Profiled Matérn 3/2 diagnostics on discovery sequence only. No joint posterior or full alias sensitivity.")
    color=unavailable("No verified target-band photometry in this snapshot." if r["sed"] is None
                      else "Eight filters. Seven scene fits require review. No calibrated SED classification.")
    catalog=unavailable("Local catalog cone checks only. Full catalog coverage and context periods at P and 2P incomplete.")
    stages={}
    for name,v in zip(STAGES,[prov,hygiene,timing,spatial,gpstage,color,catalog]):
        stages[name]=v
        if v["status"]=="FAIL":break
    plan=dict(schema_version="2026.2",policy_revision=POLICY_REVISION,candidate_id=k,run_id=lead["run_id"],
              icrs_coords={x:lead[x] for x in ("ra_deg","dec_deg","epoch_year")},input_sha256=lead["input_sha256"],
              requires_morphology=False,seed=seed,producer_sha256=digest(__file__),
              key_color_filters=["F146"],reference="BJD_TDB - 2461374.5",scope="Sprint 2 retrospective follow-up")
    seal_input(root/"input",plan,stages)
    verify(root/"input",root/"verification")
    sha,tier=validate_final(root,lead,digest(SCHEMA))
    rejected=tier=="TIER_4_REJECTED"
    return dict(candidate_id=k,lead_id=k,patch=lead["patch"],period_hours=p,ra_deg=lead["ra_deg"],dec_deg=lead["dec_deg"],
                tier=tier,bucket="rejected" if rejected else "parked",why="did_not_repeat" if rejected else "need_more_photos",
                visits_available=b["active_blocks"],visits_needed=7,run_id=lead["run_id"],
                receipt_path=str(archive/k/"verification/gate_receipt.json"),receipt_sha256=sha)


def main():
    require(network_disabled(),"Offline execution required")
    O.mkdir()
    batch,micro=verify_inputs()
    preflight(batch)
    clock=clocks(micro)
    for row in batch["leads"]:row.pop("input_sha256",None)
    dump(O/"roster.json",batch)
    catalog=identify(batch,archive.name)
    catalog["roster_sha256"]=digest(O/"roster.json")
    frames=dict(np.load("tmp/roman-verification/sprint2-inputs/native45.npz"))
    fmeta=load(check(B/"manifest.json"))
    assert [(f["visit"],f["sha256"]) for f in fmeta]==list(zip(frames["visit"],frames["sha"]))
    details=[]
    for lead in catalog["leads"]:
        r=measure(lead,clock,micro,frames)
        dest=O/lead["candidate_id"]
        dest.mkdir()
        dump(dest/"measurements.json",json.loads(json.dumps(r,default=lambda a:a.tolist(),allow_nan=False)))
        details.append(r)
    dump(O/"verified_inputs.json",verified)
    results=[]
    for lead,r in zip(catalog["leads"],details):
        dest=O/lead["candidate_id"]
        lead["input_sha256"]={"measurements.json":digest(dest/"measurements.json"),
                              "verified_inputs.json":digest(O/"verified_inputs.json"),
                              "roster.json":catalog["roster_sha256"]}
        results.append(grade(r,lead,dest))
    dump(O/"leads.json",catalog)
    dump(O/"producer_summary.json",results)
    ledger=O/"progress.sqlite3"
    park_rows(ledger,[dict(v,updated_utc=utc_now()) for v in results if v["bucket"]=="parked"])
    write_receipts(ledger,results)
    with closing(sqlite3.connect(ledger)) as db,db:
        db.execute("CREATE TABLE measurements(run_id TEXT PRIMARY KEY,sha256 TEXT,block_p REAL,active_blocks INTEGER,signed_scale REAL)")
        for lead,r in zip(catalog["leads"],details):
            z=r["primary"]["components"][0];b=z["block_test"]
            db.execute("INSERT INTO measurements VALUES(?,?,?,?,?)",(lead["run_id"],lead["input_sha256"]["measurements.json"],b["p"],b["active_blocks"],z["signed_scale"]))
        check_db(db)
    doc=screening_document(catalog["leads"],results,archive/"progress.sqlite3")
    dump(O/"screening.json",doc)
    lines=["# WFI09 retrospective follow-up", "", f"Batch {archive.name} under policy {POLICY_REVISION}.",
           "","| Candidate | S0 | S1 | S2 | S3 | S4 | S5 | S6 | Tier | Usable test visits | Active blocks | p | Signed scale |",
           "| --- | --- | --- | --- | --- | --- | --- | --- | --- | --- | --- | --- | --- |"]
    for v,r in zip(results,details):
        k=v["candidate_id"]
        doc=load(O/k/"verification/gate_receipt.json")
        z=r["primary"]["components"][0];b=z["block_test"]
        codes=" | ".join(doc[g]["status"] for g in STAGES)
        lines.append(f"| [{k}]({k}/verification/gate_receipt.json) | {codes} | {v['tier']} | {r['primary']['holdout_visits']} | {b['active_blocks']} | {b['p']:.5g} | {z['signed_scale']:.4g} |")
    lines+=["","Stage 0 is retrospective. No candidate can be promoted on these data.",
            "The period was fixed from Sprint 1. Phase was estimated on the original sequence before testing separate visits.",
            "The signed scale compares the held-out variation to the predicted waveform. A negative value indicates anticorrelation.",
            "One-sided 30-minute sign flips use the protocol cutoff p < 0.01. Active blocks below seven are underpowered.",
            "Supplemental measurements.json files include original-split results, detector diagnostics, phase maps, GP profiles and local catalog checks.",
            "Diagnostic checks after a formal veto are separate from the grade. They cannot reverse a rejection.",
            f"Peak process memory {peak_mib():.1f} MiB. No network access."]
    (O/"report.md").write_text("\n".join(lines)+"\n")
    print("\n".join(lines),flush=True)
    (O/"SHA256SUMS").write_text("".join(f"{digest(p)}  {p.relative_to(O)}\n" for p in sorted(O.rglob("*")) if p.is_file()))


if __name__=="__main__":
    main()

