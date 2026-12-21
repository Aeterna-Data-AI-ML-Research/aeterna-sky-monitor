"""Outcome-blind catalog and control selection, then short-window scanner diagnostics."""
from roman_lmc_sprint3 import (np, Path, verify, load, save, write_csv, archive, progress_run, require,
    scan, file_sha256, parse_catalog, batch, patches, D, K, O, DB, S1, S2)
from progress import require_checkpointed_sqlite, write_sha256sums
from scipy.optimize import linear_sum_assignment
from scipy.stats import chi2
from astropy.coordinates import SkyCoord
from astropy.table import Table
from contextlib import closing
import resource
import sqlite3
import json
from collections import Counter

def ogle():
    ids, sky, period = [], [], {}
    for f in sorted(Path("data/ogle-lmc").glob("*-ident.dat"))+[D/"catalogs/ogle_iii_lpv_ident.dat"]:
        names,pos = parse_catalog(f.read_bytes())
        ids.extend(names)
        sky.append(pos)
    for f in ("dsct_dsct.dat","rrlyr_RRab.dat"):
        for line in (D/"catalogs"/f).read_text().splitlines():
            if line.startswith("OGLE-"):
                a=line.split()
                period[a[0]]=24*float(a[3])
    return np.asarray(ids), SkyCoord(sky), period


def independent():
    lib={}
    with closing(sqlite3.connect(DB)) as db:
        events=db.execute("select details from events where stage='quiet_frames' and status='succeeded'").fetchall()
    require(len(events)==len(patches),"Missing quiet controls")
    for row in events:
        ev=json.loads(row[0])
        p=ev["patch"]
        require(ev["batch"]==batch,"Quiet batch mismatch")
        path=O/(p+"-quiet.npz")
        verify(path,ev["sha256"])
        with np.load(path) as data:
            lib[p]=dict(data)
    return lib


def quiet_test(a, lib, control):
    """No scanner outcomes or shared visits enter the quiet preselection."""
    require(set(lib["visits"]).isdisjoint(a["visit"]),"overlap")
    require(not control[lib["refs"]].any(),"calibrator overlap")
    stats={}
    for i,j in enumerate(lib["indices"]):
        if not control[j]:continue
        y,e=lib["rates"][:,i,:].T/lib["factor"]
        use=np.isfinite(y)&np.isfinite(e)&(e>0)
        n=int(use.sum())
        if n<12:continue
        u=np.average(y[use],weights=1/e[use]**2)
        if u<=0:continue
        value=float(np.sum(((y[use]-u)/e[use])**2))
        prob=float(chi2.sf(value,n-1))
        if prob>=.05:
            stats[int(j)]=dict(reference_index=int(i),quiet_visits=n,quiet_p=prob,
                               quiet_rms_pp=float(100*np.std(y[use])/u))
    return stats


def features(a,ix):
    return np.c_[np.log(a["brightness"][ix]),np.log1p(a["ratio"][ix]),
                 np.log(a["snr"][ix]),np.mean(np.isfinite(a["flux"][:,ix]),axis=0)]


def select(p,a,cat,lib,cases):
    ids,sky,period=cat
    coords=SkyCoord(*a["sky"],unit="deg")
    index,separation,_=coords.match_to_catalog_sky(sky)
    reverse=sky[index].match_to_catalog_sky(coords)[0]
    n=len(index)
    known=np.flatnonzero(a["eligible"] & (separation.arcsec<=.30)&(reverse==np.arange(n)))
    quiet=a["eligible"] & ~a["saturated"] & (a["role"]==2) & ~a["reserved"] & (separation.arcsec>5)
    quiet[a["trials"]]=False
    quiet[cases]=False
    for f in sorted((D/"catalogs").glob(p+"_*.json")):
        if "gaia_dr3_sources" in f.name:continue
        info=load(f)
        require(info["status"]=="queried",f)
        center=SkyCoord(*info["cone_deg"],unit="deg")
        quiet &= coords.separation(center).arcsec+5<=info["radius_arcsec"]
        for table in info["tables"]:
            df=Table.read(f.parent/table["file"],format="ascii.ecsv")
            if len(df):quiet &= coords.match_to_catalog_sky(scan.catalog_coordinates(df))[1].arcsec>5
    stats=quiet_test(a,lib[p],quiet)
    rows=[]
    for j in known:
        name=str(ids[index[j]])
        rows.append(dict(patch=p,source=int(j),cohort="known",anchor=name,sep=float(separation.arcsec[j]),
                         truth=period.get(name),training=bool(a["role"][j]==0 and not a["reserved"][j] and j not in a["trials"])))
    for j in cases:
        rows.append(dict(patch=p,source=int(j),cohort="case",anchor=p+"-"+str(j)))
    def match(anchors,pool,k,group):
        anchors=np.repeat(np.asarray(anchors,int),k)
        if not len(anchors) or not len(pool):return
        x=features(a,anchors);y=features(a,pool)
        delta=(x[:,None,:]-y[None,:,:])/np.array([.30,.35,.35,.10])
        cost=np.sum(delta**2,axis=2)
        require(np.isfinite(cost).all(),"Invalid matching features")
        left,right=linear_sum_assignment(cost)
        for l,r in zip(left,right):
            j=int(pool[r])
            anchor=int(anchors[l])
            row=dict(patch=p,source=j,cohort=group,anchor=str(ids[index[anchor]]) if group!="case_control" else p+"-"+str(anchor),
                     distance=float(np.sqrt(cost[l,r])),brightness_ratio=float(np.exp(y[r,0]-x[l,0])),
                     crowding_delta=float(y[r,1]-x[l,1]),snr_ratio=float(np.exp(y[r,2]-x[l,2])),
                     coverage_delta=float(y[r,3]-x[l,3]))
            if group=="quiet":
                if cost[l,r]>9:continue
                row.update(stats[j])
            rows.append(row)
    pool=np.flatnonzero(quiet)
    match(known,pool,20,"control")
    match(known,np.array(sorted(stats),int),20,"quiet")
    match(cases,pool,10,"case_control")
    print(p,"known",len(known),"pool",len(pool),"quiet",len(stats),"matched",Counter(x["cohort"] for x in rows),flush=True)
    return rows


def annotate(row, scored):
    j=row["source"]
    x=scored.get(j)
    period=row.get("truth")
    found=x["period"] if x else None
    in_range=bool(.3<=period<=min(8,x["baseline"]/2)) if x and period else None
    agree=bool(found and abs(found/period-1)<.1) if period else None
    r=dict(patch=row["patch"],source=j,cohort=row["cohort"],anchor=row["anchor"],sep=row.get("sep"),
           training=row.get("training"),truth=period,trial=found,searchable=in_range,period_agrees=agree,
           winner=x["winner"] if x else None,alert=bool(x and x["alert"]),
           queued=bool(x and x.get("rank",999)<=50),score=x["score"] if x else None,
           periodic_z=x["z"][1] if x else None,threshold=x["threshold"] if x else None,
           periodic_alert=bool(x and x["z"][1]>=x["threshold"]),split=x["repeat"]["status"] if x else "unscored",
           split_alert=bool(x and x["alert"] and x["repeat"]["status"]=="split_period_supported"),
           baseline=x["baseline"] if x else None)
    for key in ("brightness_ratio","snr_ratio","crowding_delta","coverage_delta","distance","reference_index","quiet_visits","quiet_p","quiet_rms_pp"):
        r[key]=row.get(key)
    return r


def corr(x,y):
    valid=np.isfinite(x)&np.isfinite(y)
    if valid.sum()<8 or np.std(x[valid])==0 or np.std(y[valid])==0:return None
    return float(np.corrcoef(x[valid],y[valid])[0,1])


def autopsy(a,x,case,prior,follow,score):
    j=x["source"];p=x["period"]
    t=a["time"];f=a["flux"][:,j];e=a["error"][:,j]
    xc,yc=a["centers"][:,j].T
    use=np.isfinite(f)&np.isfinite(e)&(e>0)
    trial=case["candidate_id"]
    measurements=load(S2/trial/"measurements.json") if trial in follow else None
    b=measurements["primary"]["components"][0] if measurements else None
    peers=[q for q in score.values() if q["period"] and round(q["period"],3)==round(p,3)]
    correlations=[corr(f,a["flux"][:,q["source"]]) for q in peers if q["source"]!=j]
    m=scan.measures(t,f,e)
    return dict(candidate=trial,period=p,baseline=x["baseline"],cycles=x["baseline"]/p,
                grid_index=round((1/p-2/x["baseline"])*5*x["baseline"]),same_period=len(peers),
                same_period_alerts=sum(q["alert"] for q in peers),same_period_scored=len(score),
                median_peer_r=float(np.nanmedian([v for v in correlations if v is not None])) if correlations else None,
                detector=x["winner"],score=x["score"],periodic_z=x["z"][1],threshold=x["threshold"],
                ls_power=x["power"],split=x["repeat"]["status"],phase_gap=x["repeat"].get("phase_difference_cycles"),
                archived_disposition=prior["disposition"],persistence_proxy=prior["artifacts"]["preceding_bright_footprint"].get("fraction"),
                chi2=m["chi2"],stetson_j=m["stetson_j"],crowding=float(a["ratio"][j]),
                gain_r=corr(f,a["factor"]),dx_r=corr(f,xc),dy_r=corr(f,yc),
                n_valid=int(use.sum()),dq_fraction=float(np.mean(a["flags"][use,j]!=0)),
                reason=case["why"] if not b else "failed_phase_transfer",
                independent_n=measurements["primary"]["holdout_visits"] if b else None,
                independent_p=b["block_test"]["p"] if b else None,signed_scale=b["signed_scale"] if b else None,
                rms_flat=measurements["primary"]["flat_rms_pp"] if b else None,
                rms_locked=measurements["primary"]["full_rms_pp"] if b else None)


def evaluate():
    # Numeric integrity for the offline scanner replay before loading outcomes.
    from roman_lmc_sprint3 import preflight, verified
    previous=load(O/"inputs.json")
    preflight()
    require(load(O/"inputs.json")==previous,"Inputs changed since scan")
    with closing(sqlite3.connect(DB)) as db:
        runs=db.execute("select details from events where stage='replay' and status='succeeded'").fetchall()
    require(len(runs)==3,"Missing replay")
    for row in runs:
        ev=json.loads(row[0])
        require(ev["batch"]==batch,"Batch mismatch")
        verify(O/(ev["patch"]+".json"),ev["sha256"])
    cat=ogle()
    lib=independent()
    cases=load(S1/"producer_summary.json")
    follow={r["candidate_id"] for r in load(S2/"producer_summary.json")}
    old={(r["patch"],r["source"]):r for r in load(D/"candidate_vetting.json")["candidates"]}
    panel=[]
    for p in patches:
        panel+=select(p,archive(p),cat,lib,[int(r["candidate_id"].split("-")[-1]) for r in cases if r["patch"]==p])
    save(O/"panel.json",panel)
    save(O/"audit_inputs.json",dict(files=verified,source=file_sha256(Path(__file__))))
    pairs=[];results=[];audit=[];summary=[]
    for p in patches:
        a=archive(p)
        scored={x["source"]:x for x in load(O/(p+".json"))}
        members=[r for r in panel if r["patch"]==p]
        results.extend(annotate(r,scored) for r in members)
        for r in cases:
            if r["patch"]!=p:continue
            j=int(r["candidate_id"].split("-")[-1])
            audit.append(autopsy(a,scored[j],r,old[p,j],follow,scored))
        candidates=[q for q in members if q["cohort"]=="case"]
        for ix,q in enumerate(candidates):
            for r in candidates[:ix]:
                i,j=q["source"],r["source"]
                if round(scored[i]["period"],3)!=round(scored[j]["period"],3):continue
                f,g=a["flux"][:,i],a["flux"][:,j]
                pairs.append(dict(patch=p,first=i,second=j,period_hr=scored[i]["period"],r=corr(f,g),
                                  max_gap_frames=int(abs(np.nanargmax(f)-np.nanargmax(g))),
                                  min_gap_frames=int(abs(np.nanargmin(f)-np.nanargmin(g)))))
        all_alerts=[q for q in scored.values() if q["alert"]]
        summary.append(dict(patch=p,eligible=int(a["eligible"].sum()),scored=len(scored),alert=len(all_alerts),
                            queued=min(50,len(all_alerts)),variability=sum(q["winner"]=="variability" for q in all_alerts),
                            periodic=sum(q["winner"]=="periodic" for q in all_alerts),
                            split_supported=sum(q["repeat"]["status"]=="split_period_supported" for q in all_alerts),
                            half_span_peaks=sum(q["period"] is not None and abs(q["period"]-q["baseline"]/2)<1e-7 for q in scored.values())))
    for fname,items in [("benchmark",results),("cases",audit),("shared_pairs",pairs),("replay",summary)]:
        write_csv(O/(fname+".csv"),items)
    return results,audit,pairs,summary


def duration_test():
    """Isolate the period-window constraint on the separate validation archive."""
    rows=[]
    targets={r["alias"]:r for r in load(K/"ground_truth_sealed.json")["targets"]}
    with np.load(K/"blind_stage_b/canonical.npz") as data:
        require(len(targets)==len(data["offsets"])-1==19,"Sealed panel drift")
        names=load(K/"blind_stage_b/ingest.json")["stars"]
        for i,alias in enumerate(data["fields"]):
            require(names[i]["star_uid"]==str(alias) and names[i]["visits"]==np.diff(data["offsets"])[i],"Alias mismatch")
            row=targets[str(alias)]
            if not (str(row["catalog_id"]).startswith("OGLE-") or row["expected_class"]=="quiet"):
                continue
            sl=slice(*data["offsets"][i:i+2])
            t,y,e=[data[key][sl] for key in ["t","y","error"]]
            require(np.all(np.diff(t)>0),alias)
            period=(row.get("period_hours_catalog") or [None])[0]
            factors=(1.,.5,2.) if row["expected_class"].startswith("ECL") else (1.,)
            for name in ["short","full"]:
                idx=np.arange(len(t))
                if name=="short" and len(t):
                    longest=max(scan.blocks(t,.5),key=lambda g:np.ptp(t[g]))
                    idx=longest[t[longest]-t[longest[0]]<=4.098336]
                args=(t[idx],1+y[idx],e[idx])
                m=scan.measures(*args) if len(idx) else None
                trial=m["period_hours"] if m else None
                limit=min(scan.MAX_PERIOD_HOURS,m["phased_baseline_hours"]/2) if m else None
                supported=scan.periodic_repeat(*args,m)["status"] if m else "no_coverage"
                rows.append(dict(star=row["exact_id"],object_class=row["expected_class"],window=name,
                    n=len(idx),period_hr=period,max_period_hr=limit,trial_hr=trial,split=supported,
                    searchable=bool(limit and any(scan.MIN_PERIOD_HOURS<=period*k<=limit for k in factors)) if period else None,
                    correct=bool(trial and any(abs(trial/period-k)<.10*k for k in factors)) if period else None))
    write_csv(O/"window_test.csv",rows)
    return rows


def summarize(rows,audit,pairs,summary,windows):
    require(len(audit)==14 and len({x["candidate"] for x in audit})==14,"Wrong cohort")
    require(len({x["anchor"] for x in rows if x["cohort"]=="known"})==sum(x["cohort"]=="known" for x in rows),"Duplicated OGLE match")
    counts=[]
    lines=[f"# Sprint 3 · Scanner benchmark · {batch}","",
           "The scanner reports a periodogram maximum even for general variability alerts. "
           "A peak is a trial frequency. Verification asks whether it predicts other visits.","",
           "## Archived WFI09 search","",
           "Group | N | Alerts | Queued | Period score passes | Alert + split support | Both period checks",
           "---|---:|---:|---:|---:|---:|---:"]
    for key in ("known","known_external","control","quiet","case","case_control"):
        group=[x for x in rows if (x["cohort"]=="known" and not x["training"] if key=="known_external" else x["cohort"]==key)]
        require(group,key)
        n=len(group)
        alerts=sum(x["alert"] for x in group)
        item=dict(group=key,n=n,alerts=alerts,queued=sum(x["queued"] for x in group),
                  periodic=sum(x["periodic_alert"] for x in group),
                  split=sum(x["split_alert"] for x in group),
                  both=sum(x["split_alert"] and x["periodic_alert"] for x in group))
        counts.append(item)
        lines.append(" | ".join(map(str,item.values())))
    write_csv(O/"counts.csv",counts)
    lines+=["","Known stars are reciprocal OGLE matches within 0.30 arcsec. The external subset excludes scanner calibration stars. "
            "Period truth is limited to the archived DSCT and RRab period files. See benchmark.csv for every object.",
            "", "Controls are unsaturated held-out stars outside the 5 arcsec cached variable cones, matched within each patch using "
            "log brightness, log(1 + crowding), log qualification S/N and coverage. A global assignment minimizes squared differences "
            "scaled by 0.30, 0.35, 0.35 and 0.10 respectively. There are up to 20 per known variable and 10 per rejected case. "
            "The quiet group is rematched within distance 3 after requiring at least 12 independent positive-error visits "
            "and constant-flux chi-square p ≥ 0.05 on those visits. Independent F146 apertures use disjoint calibration stars. "
            "Groups overlap, so never pool their counts. Non-detection of variability does not prove constancy. "
            "The measured alert fraction is a proxy for false alarms, not a false discovery probability.","",
            "## Rejected hypotheses","",
            "ID | Period (h) | Split check | Same grid peak (rounded) | Disposition | Follow-up p",
            "---|---:|---|---:|---|---:"]
    for r in audit:
        p=r["independent_p"]
        lines.append(f'{r["candidate"]} | {r["period"]:.6f} | {r["split"]} | {r["same_period"]} | '
                     +("shared period screen | —" if p is None else f'failed transfer | {p:.6g}'))
    lines+=["","Sprint 1 grouped repeated periods within patch after rounding to 0.001 h. "
            "Shared pairs include correlated and anticorrelated curves. A grid collision alone does not establish an instrumental origin. "
            "Sprint 2 required one-sided fixed-waveform p < 0.01 on disjoint visits. No new gate or tier was assigned.","",
            "## Duration test","",
            "The separate 19-object archive contributes OGLE stars and four reference controls only. "
            "Use the first 4.098336 hours of the longest block, then all available data. The scanner searches the longest block only. "
            "Compare peaks within 10% of P (also P/2 or 2P for eclipses). No patch-calibrated alert threshold is transferred here.",
            "","Window | OGLE with data | Truth in search range | Peak agrees | Quiet split-supported",
            "---|---:|---:|---:|---:"]
    for name in ("short","full"):
        group=[r for r in windows if r["window"]==name and r["n"]]
        pos=[r for r in group if r["period_hr"]]
        neg=[r for r in group if not r["period_hr"]]
        lines.append(f'{name} | {len(pos)} | {sum(x["searchable"] for x in pos)} | {sum(x["correct"] for x in pos)} | '
                     f'{sum(x["split"]=="split_period_supported" for x in neg)}/{len(neg)}')
    lines+=["","See inputs.json, audit_inputs.json, quiet_frames.json and the SQLite events for inputs and hashes. "
            "Detailed outputs use hours for periods and spans, arcsec for separations, fractions for coverage, "
            "percentage points for RMS and dimensionless scores, ratios, correlations and probabilities. Blank cells indicate missing or inapplicable data."]
    (O/"report.md").write_text("\n".join(lines)+"\n")
    print("\n".join(lines[:12]+lines[-5:]))
    return counts


def run():
    with progress_run(DB,"sprint3-audit") as log:
        rows,audit,pairs,summary=evaluate()
        windows=duration_test()
        counts=summarize(rows,audit,pairs,summary,windows)
        with closing(sqlite3.connect(DB)) as db, db:
            db.execute("""CREATE TABLE benchmark(batch TEXT, cohort TEXT, patch TEXT, source INTEGER,
                        alert INTEGER, detail TEXT, PRIMARY KEY(batch,cohort,patch,source))""")
            db.executemany("INSERT INTO benchmark VALUES(?,?,?,?,?,?)",
                           [(batch,r["cohort"],r["patch"],r["source"],r["alert"],json.dumps(r,allow_nan=False,default=lambda x:x.tolist())) for r in rows])
        for item in counts:
            log("benchmark","succeeded",batch=batch,**item)
        for item in audit:
            log("autopsy","succeeded",batch=batch,**json.loads(json.dumps(item,default=lambda x:x.tolist())))
        log("summary","succeeded",batch=batch,peak_mib=resource.getrusage(resource.RUSAGE_SELF).ru_maxrss/1024,
            hashes={f.name:file_sha256(f) for f in sorted(O.iterdir()) if f.suffix in [".md",".csv",".json"]})
    with closing(sqlite3.connect(DB)) as db:
        require(db.execute("PRAGMA integrity_check").fetchall()==[("ok",)] and
                not db.execute("PRAGMA foreign_key_check").fetchall(),"Ledger integrity")
        require(db.execute("SELECT status FROM runs").fetchall()==[("succeeded",)]*3,"Run failed")
    require_checkpointed_sqlite(DB)
    write_sha256sums(O)


if __name__=="__main__":
    run()

