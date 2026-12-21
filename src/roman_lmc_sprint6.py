"""Offline Sprint 6 diagnostics, separate from production verification."""
import csv
import hashlib
import os
import resource
import sqlite3
from contextlib import closing
from pathlib import Path

import numpy as np
from astropy.coordinates import SkyCoord
from astropy.table import Table
from astropy import units as u
from scipy.ndimage import map_coordinates, maximum_filter

from roman_lmc_sprint4 import (BASE, BATCH, DB, DISC, FIELD, KNOWN, MICRO, OUT, SEED,
    catalog, check, dataset, file_sha256, mad, micro_curves, progress_run, read,
    save, table, variability, verify)
from roman_lmc_sprint5 import prior, validated, bic_gain, residual_beta
from roman_lmc_sprint5_pixels import (HOLD, STAGE, load_psfs, micro_frames,
    bright_frames, verified, wcs_for)

S5 = BASE/"roman-verification/20261218T104011Z-sprint5"
OPT = Path("tmp/roman-lmc-nonperiodic/ogle-12010")
UID = {"2986":"wfi09-fresh-2986", "171961":"S7b1da2a833f9b126"}
PHASE = np.arange(48)/48


def rows(path):
    with path.open() as f:
        return list(csv.DictReader(f))


def templates():
    ref = "OGLE-LMC-RRLYR-12010"
    line, = [s.split() for s in validated(OPT,"RRab.dat").read_text().splitlines() if s.startswith(ref+" ")]
    t, mag, err = np.loadtxt(validated(OPT,"ogle_I.dat")).T
    use = np.isfinite(t+mag+err) & (err>0)
    zero = float(line[5]) + (2450000 if np.median(t)>2e6 else 0)
    def fourier(p):
        a = 2*np.pi*p[:,None]*np.arange(1,7)
        return np.column_stack([np.ones(len(p)), np.cos(a), np.sin(a)])
    beta = np.linalg.lstsq(fourier((t[use]-zero)/float(line[3]))/err[use,None],
                           mag[use]/err[use],rcond=None)[0]
    p = np.arange(4096)/4096
    flux = 10**(-.4*(fourier(p)@beta-beta[0]))
    save("template.json",dict(reference=ref,rows=use.sum(),coefficients=beta,days=float(line[3])))
    return {"sine":np.cos(2*np.pi*p), "RRab":flux,
            "mild_skew":np.cos(2*np.pi*p)-.18*np.sin(4*np.pi*p)}


def project(wave,phase):
    a = wave[np.rint(4096*phase).astype(int)%4096]
    a -= a.mean(axis=-1,keepdims=True)
    return a/np.maximum(np.linalg.norm(a,axis=-1,keepdims=True),1e-12)


def block_null(t,y,basis):
    # Repeat the phase maximization under every sign assignment (sample if B > 14).
    _,ind = np.unique(np.floor(2*(t-t[0])),return_inverse=True)
    n = int(ind.max()+1)
    if n<8:
        return None
    a = np.zeros((n,len(basis)))
    np.add.at(a,ind,basis.T*y[:,None])
    if n<=14:
        signs = 2*((np.arange(1<<n)[:,None]>>np.arange(n))&1)-1
    else:
        signs = np.random.default_rng(SEED).choice([-1,1],(16384,n))
    k = int(((signs@a).max(axis=1)>=a.sum(axis=0).max()-1e-12).sum())
    return (k+int(n>14))/(len(signs)+int(n>14))


def timing(x,base,waves):
    t,v,y,arm = (x[k] for k in ("t","v","y","arm"))
    d,h = arm==0,arm==1
    if base["summary"]["group"]=="quiet":
        d &= t>=t[0]+1.75
    check(np.array_equal(v[d],base["discovery_visits"]) and np.array_equal(v[h],base["confirm_visits"])
          and set(v[d]).isdisjoint(v[h]) and min(t[h])-max(t[d])>=.5-1e-9,x["uid"])
    td,th = t[d]-t[d][0],t[h]-t[d][0]
    yd,yh = y[d]-y[d].mean(),y[h]-y[h].mean()
    free = th[0]-td[-1]>24
    ceiling = min(16,np.ptp(td)/.75)
    check(ceiling>4,x["uid"])
    freq = np.linspace(1/ceiling,.25,1+int(np.ceil((.25-1/ceiling)*np.ptp(td)*16)))
    grid = (freq[:,None,None]*td+PHASE[:,None]).reshape(-1,len(td))
    fits = {}
    for name,w in waves.items():
        basis = project(w,grid)
        scores = basis@yd
        j = np.argmax(scores)
        f,phase = freq[j//48],PHASE[j%48]
        fit = scores[j]*basis[j]
        resid = yd-fit
        noise = residual_beta(td,resid)
        fits[name] = dict(shape=name,period_h=1/f,phase=phase,ceiling_h=ceiling,
            projection=scores[j],train_bic=bic_gain(td,yd,resid,2),
            train_sn=scores[j]/noise["calibrated_noise"] if noise else None)
    for mode in ("sine","asymmetric"):
        best = max((r for k,r in fits.items() if (k=="sine")==(mode=="sine")),key=lambda r:r["projection"])
        phases = PHASE if free else np.array([best["phase"]])
        mat = project(waves[best["shape"]],th/best["period_h"]+phases[:,None])
        j = np.argmax(mat@yh)
        score = mat[j]@yh
        resid = yh-score*mat[j]
        noise = residual_beta(th,resid)
        sn = score/noise["calibrated_noise"] if noise else None
        bic = bic_gain(th,yh,resid,int(free))
        passed = (best["train_sn"] or 0)>=5 and (sn or 0)>=4.5 and best["train_bic"]>10 and bic>10
        p = block_null(th,yh,mat) if free and passed else None
        yield dict(uid=x["uid"],mode=mode,**best,free_phase=free,test_sn=sn,test_bic=bic,null_p=p,
                   passed=bool(passed and (not free or (p is not None and p<.01))))

def benchmark(roster,old,log):
    archived = rows(validated(S5,"rr.csv"))
    truth = {r["uid"]:r for r in archived if r["mode"]=="16h"}
    quiet = {k for k,r in old.items() if r["summary"]["group"]=="quiet"}
    check(len(truth)==9 and len(quiet)==300 and not quiet.intersection(truth),"benchmark roster")
    waves = templates()
    checks = []
    for x in roster:
        if x["uid"] in (quiet|truth.keys()|set(UID.values())):
            checks.extend(timing(x,old[x["uid"]],waves))
    check(len({r["uid"] for r in checks})==311 and len(checks)==622,"roster")
    table("timing.csv",checks)
    log("blind_timing","succeeded",batch=BATCH,sha=file_sha256(OUT/"timing.csv"))
    rrc = {s.split()[0]:24*float(s.split()[3]) for s in validated(OPT,"RRc.dat").read_text().splitlines() if s.startswith("OGLE-")}
    results = []
    for r in archived+checks:
        if r["uid"] not in truth:
            continue
        star = truth[r["uid"]]
        periods = list(map(float,star["truth_h"].split("|"))) if star["truth_h"] else [rrc[star["ogle"]]]
        passed = str(r["passed"])=="True"
        match = any(abs(float(r["period_h"])/p-1)<.1 for p in periods)
        results.append(dict(ogle=star["ogle"],mode=r["mode"],truth_h="|".join(map(str,periods)),
            period_h=r["period_h"],shape=r.get("shape","sine"),matched=match,passed=passed,recovered=passed and match))
    table("rr.csv",results)
    summary = []
    baseline = rows(validated(S5,"periods.csv"))
    for label in ("6h","16h","partial","sine","asymmetric"):
        q = [r for r in baseline+checks if r["mode"]==label and r["uid"] in quiet]
        rr = [r for r in results if r["mode"]==label]
        check(len(q)==300 and len(rr)==9,label)
        summary.append(dict(mode=label,matched=sum(r["matched"] for r in rr),passed=sum(r["passed"] for r in rr),
                            recovered=sum(r["recovered"] for r in rr),alerts=[r["uid"] for r in q if str(r["passed"])=="True"]))
    print("RR",summary,flush=True)
    save("benchmark.json",summary)
    log("score","succeeded",batch=BATCH,summary=summary)


def sky_checks(positions,log):
    sky = SkyCoord(list(positions.values()),unit="deg")
    names,dist = catalog(sky)
    report = {s:dict(icrs=positions[s],nearest_ogle=name,ogle_arcsec=sep,cones={})
              for s,name,sep in zip(positions,names,dist)}
    for f in sorted((DISC/"catalogs").glob("wfi09-fresh_*.json")):
        info = read(f)
        key = f.stem.split("_",1)[1]
        check(info["status"]=="queried",key)
        center = SkyCoord(*info["cone_deg"],unit="deg")
        for s,c in zip(positions,sky):
            margin = info["radius_arcsec"]-center.separation(c).arcsec
            report[s]["cones"][key] = dict(margin=margin,complete=margin>=2,hits=[])
        for part in info["tables"]:
            path = f.parent/part["file"]
            check(file_sha256(path)==part["sha256"],path)
            a = Table.read(path)
            check(len(a)==part["rows"],path)
            if "RA_ICRS" in a.colnames:
                ra,dec = np.array(a["RA_ICRS"]),np.array(a["DE_ICRS"])
                pmx,pmy = [np.nan_to_num(np.ma.filled(a[k],np.nan)) for k in ("pmRA","pmDE")]
                points = SkyCoord(ra+pmx*10.9/(3600000*np.cos(np.deg2rad(dec))),dec+pmy*10.9/3600000,unit="deg")
            else:
                ra = a["RAJ2000"]
                points = SkyCoord(ra,a["DEJ2000"],unit=(u.hourangle,u.deg) if ra.dtype.kind in "SUO" else u.deg)
            for s,c in zip(positions,sky):
                sep = c.separation(points).arcsec
                for j in np.flatnonzero(sep<=2):
                    report[s]["cones"][key]["hits"].append(dict(id=str(a["Source"][j] if "Source" in a.colnames else a[j]),arcsec=sep[j]))
    report["2986"]["cached"] = [r for r in rows(MICRO/"live_catalog_summary.csv") if r["lead"]==UID["2986"]]
    save("catalogs.json",report)
    log("catalog","succeeded",batch=BATCH,sha=file_sha256(OUT/"catalogs.json"))
    print("catalog",[(s,r["nearest_ogle"],r["ogle_arcsec"],[(k,d["complete"],d["hits"]) for k,d in r["cones"].items()]) for s,r in report.items()],flush=True)


def context(roster):
    with np.load(FIELD/"canonical.npz") as z:
        visits = z["visits"]
    audit = read(MICRO/"repeat-micro-acquire_report.json")
    micro = sorted(r["visit"] for r in audit["results"])
    full = sorted((r for r in rows(MICRO/"microstamp_lightcurves.csv") if r["patch"]=="wfi09-fresh" and r["source"]=="2986"),key=lambda r:r["utc"])
    check(sorted(r["visit"] for r in full)==micro,"micro IDs")
    pos = {"2986":next(r["sky_deg"][0] for r in audit["points"] if r["patch"]=="wfi09-fresh" and r["source"]==2986)}
    targets = {}
    for s,uid in UID.items():
        x, = [r for r in roster if r["uid"]==uid]
        if s=="171961":
            pos[s]=[x["meta"]["ra_deg"],x["meta"]["dec_deg"]]
        targets[s] = dict(x,ids=(visits if s=="171961" else np.array([r["visit"] for r in full]))[x["v"]])
    return visits,audit,pos,targets

def diagnostics(roster,old,visits,audit,pos,targets,log):
    quiet = [x for x in roster if x["field"]=="WFI09" and x["uid"] in old and old[x["uid"]]["summary"]["group"]=="quiet"]
    check(len(quiet)==180,"WFI09 comparison roster")
    matrix = np.full((len(quiet),len(visits)),np.nan)
    for i,x in enumerate(quiet):
        matrix[i,x["v"]] = x["y"]-np.median(x["y"][x["arm"]==0])
    comparison = {v:np.median(col[np.isfinite(col)]) for v,col in zip(visits,matrix.T) if np.isfinite(col).sum()>=10}
    geo = {}
    for r in audit["results"]:
        v = r["visit"]
        w = wcs_for(v,r)
        geo[v] = np.array(w.invert(*np.array(list(pos.values())).T,with_bounding_box=False)).T
    check(len(geo)==438,"headers")
    results = {}
    series = {}
    for j,(s,x) in enumerate(targets.items()):
        ids,t,y,arm = (x[k] for k in ("ids","t","y","arm"))
        key = int.from_bytes(hashlib.sha256(x["uid"].encode()).digest()[:4],"little")
        def evaluate(mask,flux):
            return [dict(n=len(index),**variability(t[index],flux[index],SEED+key+a))
                    for a in range(2) for index in [np.flatnonzero((arm==a)&mask)]]
        cm = np.array([comparison.get(i,np.nan) for i in ids])
        xy = np.array([geo[i][j] if i in geo else [np.nan,np.nan] for i in ids])
        angle = 2*np.pi*xy
        features = np.column_stack([cm,xy,np.sin(angle),np.cos(angle)])
        good = np.isfinite(features).all(axis=1)
        d,h = good&(arm==0),good&(arm==1)
        check(min(d.sum(),h.sum())>100 and set(ids[d]).isdisjoint(ids[h]),s)
        features = (features-features[d].mean(0))/features[d].std(0)
        check(np.isfinite(features[good]).all(),s)
        beta = np.linalg.lstsq(features[d],y[d]-y[d].mean(),rcond=None)[0]
        model = features@beta
        scale = np.linalg.lstsq(features[d,:1],y[d]-y[d].mean(),rcond=None)[0][0]
        def corr(mask):
            return np.corrcoef(np.column_stack((y,model,features))[mask].T)[0,1:]
        results[s]=dict(raw=evaluate(arm>=0,y),common=evaluate(np.isfinite(cm),y-features[:,0]*scale),
            restricted=evaluate(good,y),corrected=evaluate(good,y-model),
            corr_order=["predicted","common","x","y","sin_x","sin_y","cos_x","cos_y"],
            train_r=corr(d),holdout_r=corr(h),coefficients=beta,
            holdout_rms_ratio=np.std((y-model)[h])/np.std(y[h]))
        series[s]={v:(a,f,r) for v,a,f,r in zip(ids,arm,y,y-model) if a>=0 and np.isfinite(r)}

        sensitivity = {}
        for ref,sub in (("all",matrix),("even",matrix[::2]),("odd",matrix[1::2])):
            rates = {v:np.median(col[np.isfinite(col)]) for v,col in zip(visits,sub.T) if np.isfinite(col).sum()>=5}
            gain = np.array([rates.get(i,np.nan) for i in ids])
            all_good = np.isfinite(gain)
            disc = all_good & (arm==0)
            gain -= gain[disc].mean()
            slope = np.linalg.lstsq(gain[disc,None],y[disc]-y[disc].mean(),rcond=None)[0][0]
            sensitivity[ref] = dict(slope=slope,full=evaluate(all_good,y-gain*slope),
                restricted=evaluate(all_good&good,y-gain*slope))
        results[s]["gain_sensitivity"]=sensitivity
        results[s]["missing_headers"]=[str(v) for v in ids if v not in geo]
        print("sensitivity",s,[(k,[(r["n"],r["ratio"]) for r in a["full"]+a["restricted"]]) for k,a in sensitivity.items()],flush=True)
        if s=="171961":
            from roman_lmc_sprint5 import FOLLOW
            matches = {}
            for role in ("develop","holdout"):
                path = validated(FOLLOW,role+"_flux.npz")
                with np.load(path) as z:
                    if int(s) in z["source"]:
                        vi = z["visits"].astype(str)
                        matches[role] = dict(sha256=file_sha256(path),archive=len(vi),
                            common=len(set(ids)&set(vi)),only_canonical=sorted(set(ids)-set(vi)))
            results[s]["followup_visit_crosscheck"]=matches
            print("archive IDs",[(k,r["archive"],r["common"]) for k,r in matches.items()],flush=True)

    a,b = series.values()
    for i in range(2):
        shared = sorted(v for v in a.keys()&b.keys() if a[v][0]==b[v][0]==i)
        results["shared"+str(i)]=dict(n=len(shared),correlations=[
            np.corrcoef([a[v][k] for v in shared],[b[v][k] for v in shared])[0,1] for k in [1,2]])
    short = rows(DISC/"candidate_light_curves/wfi09-fresh_2986.csv")
    other = [r for r in short if r["visit"] not in geo and np.isfinite(float(r["flux"])) and int(r["dq"])==0]
    results["additional_2986"]=dict(total=len(short),disjoint_clean=len(other))
    if len(other)>=12:
        a = np.array([float(r["utc_epoch_seconds"])/3600 for r in other])
        b = np.array([float(r["flux"]) for r in other])
        results["additional_2986"].update(variability(a,b/np.median(b)-1,SEED))
    save("variability.json",results)
    save("headers.json",{str(p):v for p,v in verified.items()})
    log("detector","succeeded",batch=BATCH,comparisons=len(quiet),headers=len(geo),sha=file_sha256(OUT/"variability.json"))


def first():
    OUT.mkdir()
    with progress_run(DB,"sprint6-timing") as log:
        verify()
        check(file_sha256(S5/"SHA256SUMS")=="2beadc0811c29e7ed061cf9b44cd4643feb3475d359e1dff125ea8b42492a4f0","S5 drift")
        save("references.json",{str(p):file_sha256(p) for p in (S5/"SHA256SUMS",OPT/"SHA256SUMS")})
        log("inputs","succeeded",batch=BATCH,image=os.environ["IMAGE"],seed=SEED)
        roster = [*dataset(KNOWN/"blind_stage_b"),*dataset(FIELD),*micro_curves()]
        old = prior()
        visits,audit,pos,targets = context(roster)
        benchmark(roster,old,log)
        sky_checks(pos,log)
        diagnostics(roster,old,visits,audit,pos,targets,log)
    seal(1)


def seal(count):
    with closing(sqlite3.connect(DB)) as db:
        check(db.execute("pragma integrity_check").fetchall()==[("ok",)] and
              not db.execute("pragma foreign_key_check").fetchall(),"SQLite integrity")
        check(db.execute("select status from runs").fetchall()==[("succeeded",)]*count,"Run ledger")
    (OUT/"SHA256SUMS").write_text("".join(f"{file_sha256(f)}  {f.name}\n" for f in sorted(OUT.iterdir()) if f.name!="SHA256SUMS"))

def find_scene(raw):
    yy,xx = np.mgrid[-13:14,-13:14]
    stack = []
    shifts = []
    for stamp,xy,*_ in raw.values():
        im,err,dq,origin = stamp
        shifts.append(xy-xy[0])
        x,y = xy[0]-origin
        plane = map_coordinates(np.where((dq==0)&np.isfinite(im),im,np.nan),[yy+y,xx+x],
                                order=1,cval=np.nan)
        stack.append(plane)
    data = np.ma.median(np.ma.masked_invalid(stack),axis=0).filled(np.nan)
    radius = np.hypot(xx,yy)
    sky = data[(radius>=8)&np.isfinite(data)]
    check(len(sky)>100,"background")
    threshold = np.median(sky)+5*mad(sky)
    maxima = maximum_filter(np.nan_to_num(data,nan=-np.inf),3)
    peaks = np.argwhere((data==maxima)&(data>threshold)&(radius<=11)&(radius>=2.5))
    delta = list(np.median(shifts,axis=0))
    for j,i in sorted(peaks,key=lambda k:-data[tuple(k)]):
        offset = np.array([xx[j,i],yy[j,i]],float)
        if np.min(np.linalg.norm(delta-offset,axis=1))>1.5:
            delta.append(offset)
    return np.array(delta),data


def fit_frames(raw,models,delta,groups,s):
    from roman_lmc_offline_differences import native_inputs
    fits = {}
    for v,(stamp,xy,_,scene,patch) in raw.items():
        positions = np.vstack((xy,xy[0]+delta[len(scene):]))
        frames = [native_inputs(stamp,positions,p,1.) for p in models[patch]]
        check(all(f is not None for f in frames),v)
        for j,f in enumerate(frames):
            a,b = f[-2:]
            check(np.linalg.matrix_rank(a)==len(delta),v)
            op = np.linalg.pinv(a)
            # Inject each other PSF through this visit's ERR, DQ and sky projection.
            transfer = op[0]@frames[1-j][-2]
            fits[v,j] = (op@b,np.sum(op*op,axis=1),transfer)
    for arm in ("discovery","confirm"):
        name = s+"-"+arm
        group = groups[name]
        for j in (0,1):
            high,low = [np.array([fits[v,j] for v in group[k]]) for k in ("high","low")]
            def mean_var(samples):
                return np.maximum(samples[:,0].var(0,ddof=1),samples[:,1].mean(0))/len(samples)
            diff = high[:,0].mean(0)-low[:,0].mean(0)
            err = np.sqrt(mean_var(high)+mean_var(low))
            # Conservative absolute envelope for linear cross-talk plus static leakage drift.
            coeff = np.abs(np.vstack((high[:,2],low[:,2]))).max(0)
            drift = np.abs(high[:,2].mean(0)-low[:,2].mean(0))
            static = np.abs(np.vstack([high[:,0],low[:,0]]).mean(0))
            bound = (np.abs(diff)+1.96*err)*coeff+static*drift
            yield dict(source=s,arm=arm,psf=j+1,offsets=delta,n_neighbors=len(delta)-1,
                       contrast=diff,error=err,snr=diff[0]/err[0],transfer=coeff[1:],
                       leakage=bound[1:],leakage_fraction=bound[1:].sum()/abs(diff[0]) if len(delta)>1 else None)


def second():
    groups = read(validated(S5,"groups.json"))
    check(groups==read(STAGE/"groups.json"),"Selection changed")
    baseline = read(validated(S5,"localization.json"))
    manifest = read(OUT/"inputs.json")
    check(manifest["batch"]==BATCH and manifest["sha256"]["src/roman_lmc_sprint6.py"]==
          file_sha256(Path(__file__)),"Batch or code mismatch")
    check(read(OUT/"references.json")[str(S5/"SHA256SUMS")]==file_sha256(S5/"SHA256SUMS"),"S5 drift")
    with progress_run(DB,"sprint6-leakage") as log:
        models,_ = load_psfs()
        need = {"4732":set()}
        for s in UID:
            need[s] = {v for g in groups.values() if g["source"]==s for k in ("high","low") for v in g[k]}
            check(len(need[s])==48,s)
        data = {s:{} for s in UID}
        for gen in (micro_frames(need),bright_frames(need)):
            for s,v,*r in gen:
                data[s][v]=r
        save("native_inputs.json",{str(k):v for k,v in verified.items()})
        log("native","succeeded",batch=BATCH,source=file_sha256(Path(__file__)),verified=len(verified))
        records = []
        for s,raw in data.items():
            check(set(raw)==need[s],s)
            train = groups[s+"-discovery"]
            delta,image = find_scene({v:raw[v] for v in train["high"]+train["low"]})
            np.save(OUT/(s+"-stack.npy"),image)
            print(s,delta,flush=True)
            for r in fit_frames(raw,models,delta,groups,s):
                ref = baseline[s+"-"+r["arm"]]["PSF"+str(r["psf"])]
                r.update(original_offset=ref["target_apparent_dipole_pixels"],original_status=ref["status"])
                records.append(r)
                print(s,r["arm"],r["psf"],r["snr"],r["leakage_fraction"],flush=True)
            if len(delta)==1:
                # Sensitivity at four hypothetical locations, never reported as detected neighbors.
                trials = []
                for offset in ([3.,0.],[-3.,0.],[0.,3.],[0.,-3.]):
                    trials.extend(fit_frames(raw,models,np.vstack((delta,offset)),groups,s))
                save(s+"-hypothetical.json",trials)
                print("hypothetical worst",max(r["leakage_fraction"] for r in trials))
            log("leakage","succeeded",batch=BATCH,star=s,neighbors=int(len(delta)-1),n=len(raw))
        save("leakage.json",records)
        log("archive","succeeded",batch=BATCH,sha=file_sha256(OUT/"leakage.json"),
            peak_mib=resource.getrusage(resource.RUSAGE_SELF).ru_maxrss/1024)
    seal(2)

