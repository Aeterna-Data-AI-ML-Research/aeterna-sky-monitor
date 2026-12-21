"""Offline Sprint 5. Reuse frozen timing splits and the native difference operator."""
from contextlib import closing
import csv
import json
import os
from pathlib import Path
import resource
import sqlite3
import numpy as np
from roman_lmc_sprint4 import (OUT,DB,BATCH,BASE,DISC,MICRO,KNOWN,FIELD,check,read,save,table,
                              dataset,micro_curves,verify,file_sha256,progress_run,parse_sha256sums)
S4 = BASE/"roman-verification/20261218T102319Z-sprint4"
RR = DISC/"catalogs/rrlyr_RRab.dat"
IDS = {"wfi09-development-4732":"4732", "wfi09-fresh-2986":"2986",
       "S7b1da2a833f9b126":"171961", "Sf87955fc4e9cd9ef":"264"}


def validated(root,name):
    path=root/name
    check(file_sha256(path)==parse_sha256sums((root/"SHA256SUMS").read_text())[str(name)],path)
    return path


def prior():
    check(file_sha256(S4/"SHA256SUMS")=="524df4b025a1ae548170601cedfe84328c689fbdd89429c43a70e62d1c1bd9ac","Sprint 4 drift")
    for name in ("diagnostics.json","scores.csv","controls.csv"):
        validated(S4,name)
    return {d["summary"]["uid"]:d for d in read(S4/"diagnostics.json") if d["summary"]["group"]!="prior"}


def plan():
    old=prior()
    with np.load(FIELD/"canonical.npz") as z:
        visits=z["visits"]
    data=[x for x in dataset(FIELD) if x["uid"] in IDS]+list(micro_curves())
    with (MICRO/"microstamp_lightcurves.csv").open() as f:
        micro=sorted({r["visit"] for r in csv.DictReader(f)})
    check(len(micro)==438,"Wrong microstamp schedule")
    groups={}
    for x in data:
        uid=x["uid"]
        if uid not in IDS:
            continue
        number=IDS[uid]
        series=np.array(micro) if uid.startswith("wfi") else visits
        if uid.startswith("wfi"):
            with (MICRO/"microstamp_lightcurves.csv").open() as f:
                series=np.array([r["visit"] for r in sorted((r for r in csv.DictReader(f)
                    if r["patch"]+"-"+r["source"]==uid),key=lambda r:r["utc"])])
        d=old[uid]
        for arm,key in enumerate(("discovery","confirm")):
            ix=np.flatnonzero(x["arm"]==arm)
            check(np.array_equal(x["v"][ix],d[key+"_visits"]),uid)
            ordered=ix[np.argsort(x["y"][ix],kind="stable")]
            k=min(12,len(ix)//3)
            high=ordered[-k:]
            low=ordered[:k]
            def ids(idx):
                return series[x["v"][idx]].tolist()
            groups[number+"-"+key]=dict(source=number,arm=key,high=ids(high),low=ids(low))
            if number=="4732":
                dip=d["confirmation"]["dip"][("discovery","holdout")[arm]]
                i,j=dip["start"],dip["stop"]
                groups[number+"-dip-"+key]=dict(source=number,arm=key,low=ids(ix[i:j]),
                    high=ids(np.r_[ix[i-4:i],ix[j:j+4]]))
    check(len(groups)==10,"Missing target")
    for g in groups.values():
        check(set(g["high"]).isdisjoint(g["low"]),"Overlapping contrast")
    save("groups.json",groups)
    return groups

from roman_lmc_class_a2 import (FLOOR, MIN_PERIOD, residual_beta, bic_gain, fit_sines,
                                adjacent_scatter, periodic_scan, periodic_holdout)
import math

FOLLOW=BASE/"roman-lmc-followup/20261211T052729Z"


def expanded(t,y,noise,cycles):
    # Same oversampling, detrending comparison and residual noise as class_a2.
    span=float(np.ptp(t))
    upper=min(16.,span/cycles)
    grid=np.linspace(1/upper,1/MIN_PERIOD,math.ceil((1/MIN_PERIOD-1/upper)*span*8)+1)
    scale=max(FLOOR,noise)
    sn,x,z=fit_sines(t,y/scale,grid)
    best=int(np.argmax(sn))
    p=float(1/grid[best])
    cosine=x[best]*scale
    sine=z[best]*scale
    wave=cosine*np.cos(2*np.pi*t/p)+sine*np.sin(2*np.pi*t/p)
    centered=wave-wave.mean()
    residual=y-y.mean()-centered
    beta=residual_beta(t,residual)
    return dict(period_h=p,cos_coef=cosine,sin_coef=sine,period_ceiling_h=upper,
                upper_boundary_flag=p>=.98*upper,boundary_veto=False,
                raw_scan_snr=float(sn[best]),train_snr=float(np.linalg.norm(centered)/beta['calibrated_noise']) if beta else None,
                discovery_noise=beta,discovery_trend_delta_bic=bic_gain(t,y,residual,2))


def scan_series(x,prior_row):
    t,v,y,arm=(x[k] for k in ("t","v","y","arm"))
    old=prior_row["summary"]
    d,h=arm==0,arm==1
    if old["group"]=="quiet":
        d &= t>=t[0]+1.75
    check(np.array_equal(v[d],prior_row["discovery_visits"]) and
          np.array_equal(v[h],prior_row["confirm_visits"]) and
          set(v[d]).isdisjoint(v[h]) and t[h][0]-t[d][-1]>=.5-1e-9,x["uid"])
    td,th=t[d]-t[d][0],t[h]-t[d][0]
    yd,yh=y[d]-np.median(y[d]),y[h]-np.median(y[d])
    noise=adjacent_scatter(td,yd)
    result=[]
    for label,cycles in (("6h",None),("16h",1.25),("partial",.75)):
        m=None
        if noise is not None:
            m=periodic_scan(td,yd,noise) if cycles is None else expanded(td,yd,noise,cycles)
        r=periodic_holdout(th,yh,m,th[0]-td[-1]>24.) if m else {}
        passed=bool(r.get("passed"))
        if cycles is None:
            check(passed==old["period_pass"] and r.get("period_h")==old["discovery_period_h"],x["uid"])
        result.append(dict(uid=x["uid"],group=old["group"],source=old["source"],field=old["field"],
            mode=label,ogle=old["ogle"],n_train=len(td),n_test=len(th),span_h=float(np.ptp(td)),
            held_span_h=float(np.ptp(th)),gap_h=float(th[0]-td[-1]),ceiling_h=r.get("period_ceiling_h"),
            period_h=r.get("period_h"),boundary=r.get("upper_boundary_flag"),train_sn=r.get("train_snr"),
            test_sn=r.get("holdout_snr"),train_bic=r.get("discovery_trend_delta_bic"),
            test_bic=r.get("holdout_trend_delta_bic"),null_p=(r.get("exact_holdout_null") or {}).get("p"),
            passed=passed))
    return result


def periods(log):
    old=prior()
    results=[]
    for folder in (KNOWN/"blind_stage_b",FIELD):
        for x in dataset(folder):
            if x["uid"] in old:
                results.extend(scan_series(x,old[x["uid"]]))
    for x in micro_curves():
        results.extend(scan_series(x,old[x["uid"]]))
    table("periods.csv",results)
    check(len(results)==(1409+11+4+5)*3,"Roster drift")
    log("blind_periods","succeeded",batch=BATCH,sha256=file_sha256(OUT/"periods.csv"),n=len(results))
    truth={}
    for line in validated(DISC,"catalogs/rrlyr_RRab.dat").read_text().splitlines():
        if line.startswith("OGLE-"):
            fields=line.split()
            truth[fields[0]]=[24*float(fields[3])]
    rrd=read(validated(FOLLOW,"targeted_catalogs/ogle_rrd_rows.json"))
    for line in rrd["matched_rows"]:
        fields=line.split()
        truth[fields[0]]=[24*float(line[i:i+9]) for i in (37,103)]
        short,long=truth[fields[0]]
        check(0<short<long<24 and .7<short/long<.8,"Invalid RRd fields")
    for x in read(KNOWN/"ground_truth_sealed.json")["targets"]:
        if "RRLYR" in str(x["catalog_id"]):
            truth[x["catalog_id"]]=x["period_hours_catalog"]
    rr=[]
    for row in results:
        if "RRLYR" not in str(row["ogle"]):
            continue
        # Prefer the sealed validation series for a duplicate, never count it twice.
        if any(r["ogle"]==row["ogle"] and r["mode"]==row["mode"] for r in rr):
            continue
        ref=truth.get(row["ogle"],[])
        agree=any(abs(row["period_h"]/p-1)<.10 for p in ref) if ref else None
        rr.append(dict(row,truth_h="|".join(str(p) for p in ref),matches=agree,
                       recovered=bool(row["passed"] and agree) if ref else None))
    table("rr.csv",rr)
    summary=[]
    for mode in ("6h","16h","partial"):
        q=[r for r in results if r["mode"]==mode and r["group"]=="quiet"]
        stars=[r for r in rr if r["mode"]==mode]
        known=[r for r in stars if r["truth_h"]]
        check(len(q)==300 and len(stars)==9,"Control or RR count mismatch")
        item=dict(mode=mode,known=len(known),peak_matches=sum(r["matches"] for r in known),
                  correct_repeats=sum(r["recovered"] for r in known),rr_timing_pass=sum(r["passed"] for r in stars),
                  quiet_pass=sum(r["passed"] for r in q),quiet_n=len(q))
        summary.append(item)
        log("period_benchmark","succeeded",batch=BATCH,**item)
        print(item,flush=True)
    return summary

