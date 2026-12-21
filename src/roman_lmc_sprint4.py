"""Sprint 4 retrospective long-window scanner benchmark. No gate promotions."""
import csv
from collections import defaultdict, Counter
from contextlib import closing
from datetime import datetime
import hashlib
import json
import os
from pathlib import Path
import resource
import sqlite3

from astropy.coordinates import SkyCoord
import numpy as np
from scipy.optimize import linear_sum_assignment
from scipy.stats import beta

from catalog_match import parse_catalog
from progress import file_sha256, network_disabled, parse_sha256sums, progress_run, require_checkpointed_sqlite, write_sha256sums
from roman_lmc_class_a2 import class_scan, holdout_gate, adjacent_scatter, mad

OUT = Path("result")
DB = OUT/"progress.sqlite3"
BATCH = os.environ["BATCH"]
SEED = 20261213
BASE = Path("outputs")
FIELD = BASE/"roman-lmc-class-search/20261213T174013Z"
KNOWN = BASE/"roman-known-objects-validation/20261213T205947Z/phase_a"
PREV = BASE/"roman-verification/20261218T100145Z-sprint3"
DISC = BASE/"roman-lmc-discovery"
MICRO = DISC/"repeat-audit"


def check(ok, text):
    if not ok:
        raise ValueError(text)


def read(path):
    return json.loads(path.read_text())


def serialize(value):
    return json.dumps(value, default=lambda x:x.tolist(), sort_keys=True, allow_nan=False)


def save(name, data):
    (OUT/name).write_text(serialize(data)+"\n")


def table(name, rows):
    with (OUT/name).open("w",newline="") as f:
        w = csv.DictWriter(f,fieldnames=list(rows[0]))
        w.writeheader()
        w.writerows(rows)


def verify():
    check(network_disabled(), "Offline required")
    check(file_sha256(PREV/"SHA256SUMS")=="ce39618ae19b26ff6aa47773ecf54a2eafa0237416690fd1496fb74121d8745f","Sprint 3 changed")
    hashes = {}
    for root in (FIELD,KNOWN,PREV,MICRO,DISC):
        manifest = parse_sha256sums((root/"SHA256SUMS").read_text())
        for f in root.rglob("*"):
            if not f.is_file() or f.name=="SHA256SUMS" or (root==DISC and MICRO in f.parents):
                continue
            digest = file_sha256(f)
            check(manifest[str(f.relative_to(root))]==digest,f)
            hashes[str(f)] = digest
    for f,h in read(PREV/"inputs.json")["local_ogle_ident_sha256"].items():
        check(file_sha256(f)==h,f)
        hashes[f] = h
    for f in sorted(Path("src").glob("*.py")):
        hashes[str(f)] = file_sha256(f)
    save("inputs.json",dict(batch=BATCH,seed=SEED,sha256=hashes,image=os.environ["IMAGE"]))


def catalog(sky):
    names,coords = [],[]
    files = sorted(Path("data/ogle-lmc").glob("*-ident.dat"))+[DISC/"catalogs/ogle_iii_lpv_ident.dat"]
    for path in files:
        ids,pos = parse_catalog(path.read_bytes())
        names.extend(ids)
        coords.append(pos)
    ix,dist,_ = sky.match_to_catalog_sky(SkyCoord(coords))
    return np.array(names)[ix],dist.arcsec


def dataset(path):
    with np.load(path/"canonical.npz") as data:
        a = dict(data)
    meta = read(path/"ingest.json")["stars"]
    check(len(meta)==len(a["offsets"])-1,"Wrong roster")
    for i,(lo,hi) in enumerate(zip(a["offsets"],a["offsets"][1:])):
        if hi==lo:
            continue
        row = meta[i]
        t,v,y,e,arm = [a[key][lo:hi] for key in ("t","visit","y","error","arm")]
        check(row["visits"]==len(t) and np.all(np.diff(t)>0) and np.isfinite(y).all(),row)
        ix = lo+np.flatnonzero(arm==0)[0]
        field = str(a["fields"][a["field"][ix]])
        if path!=FIELD:
            check(row["star_uid"]==field,"Alias order drift")
        yield dict(uid=row["star_uid"],field=field,source=int(a["source"][ix]),rule=row["rule"],
                   t=t,v=v,y=y,e=e,arm=arm,meta=row)


def long_field():
    rows = [x for x in dataset(FIELD) if len(x["t"])>=150 and np.ptp(x["t"])>=12]
    xy = SkyCoord([x["meta"]["ra_deg"] for x in rows],[x["meta"]["dec_deg"] for x in rows],unit="deg")
    ids,dist = catalog(xy)
    near = xy.match_to_catalog_sky(xy,nthneighbor=2)[1].arcsec
    external = read(KNOWN/"ground_truth_sealed.json")["targets"]
    validation = SkyCoord([x["ra_deg"] for x in external],[x["dec_deg"] for x in external],unit="deg")
    ext_dist = xy.match_to_catalog_sky(validation)[1].arcsec
    with (FIELD/"star_provenance.csv").open() as f:
        mapping = {(r["field"],r["source"]):r["star_uid"] for r in csv.DictReader(f)}
    for i,x in enumerate(rows):
        x.update(ogle=ids[i],sep=dist[i],near=near[i],external=ext_dist[i])
    check(len(set(x["uid"] for x in rows))==len(rows),"Duplicate UID")
    return rows,mapping


def screening(x):
    t,y,arm = x["t"],x["y"],x["arm"]
    select = (t<t[0]+1.25)&(arm==0)
    discovery = (t>=t[0]+1.75)&(arm==0)
    hold = arm==1
    if select.sum()<20 or discovery.sum()<50 or hold.sum()<40:
        return None
    z = y[select]
    diff = adjacent_scatter(t[select],z)
    if diff is None or diff<=0:
        return None
    noise = max(diff,.001)
    a,b = np.array_split(z,2)
    trend = abs(np.median(a)-np.median(b))/(noise*np.sqrt(1/len(a)+1/len(b)))
    ok = (mad(z)<=1.5*noise and np.max(abs(z-np.median(z)))<=5*noise and trend<3)
    return dict(uid=x["uid"],field=x["field"],selection_n=len(z),selection_end=float(t[select][-1]),
                train_n=int(discovery.sum()),test_n=int(hold.sum()),noise=diff,scatter=mad(z),
                drift_snr=trend,formal=float(np.median(x["e"][select])),quiet=bool(ok),
                nearest_ogle_arcsec=float(x["sep"]),nearest_panel_arcsec=float(x["external"]),
                nearest_local_arcsec=float(x["near"]))


def select_controls(rows):
    # Assign by detector coverage, formal fractional error and visit support, without scanner scores.
    pool = []
    for x in rows:
        r = screening(x)
        if r and r["quiet"] and x["sep"]>5 and x["near"]>1 and x["external"]>5:
            pool.append(r)
    print("Quiet pool",len(pool),Counter(r["field"] for r in pool),flush=True)
    check(len(pool)>=300,"Not enough distinct quiet references")
    anchors = []
    for x in dataset(KNOWN/"blind_stage_b"):
        if int(x["uid"].split("-")[-1])<=12:
            e = x["e"][x["arm"]==0]
            anchors.append((x["uid"],np.median(e),len(e),sum(x["arm"]==1)))
    check(len(anchors)==11,"Panel changed")
    repeats = [anchors[i%len(anchors)] for i in range(300)]
    a = np.array([v[1:] for v in repeats])
    b = np.array([[r["formal"],r["train_n"],r["test_n"]] for r in pool])
    cost = np.sum(np.log(a[:,None,:]/b[None,:,:])**2,axis=2)
    left,right = linear_sum_assignment(cost)
    picked = [dict(pool[j],anchor=repeats[i][0],error_ratio=b[j,0]/a[i,0],
                   distance=np.sqrt(cost[i,j])) for i,j in zip(left,right)]
    check(len(set(r["uid"] for r in picked))==300,"Quiet sample reuse")
    table("controls.csv",picked)
    return {r["uid"] for r in picked}


def variability(t,y,seed):
    """Broad variability without a fitted period. Test temporal order of 10-minute bins."""
    diff = adjacent_scatter(t,y)
    ratio = mad(y)/max(diff,.001) if diff is not None else None
    groups = np.floor((t-t[0])*6).astype(int)
    labels = np.unique(groups)
    links = np.flatnonzero(np.diff(labels)==1)
    out = dict(ratio=ratio,bins=len(labels),links=len(links),p=None,passed=False)
    if len(links)<10 or ratio is None or ratio<1.5:
        return out
    series = np.array([np.median(y[groups==k]) for k in labels])
    series -= np.median(series)
    scale = mad(series)
    if scale==0:
        return out
    series = np.clip(series/scale,-4,4)
    # Positive time-order correlation without bridging empty time bins.
    def score(u):
        return np.sum(u[...,links]*u[...,links+1],axis=-1)
    observed = score(series)
    rng = np.random.default_rng(seed)
    perm = rng.permuted(np.tile(series,(4095,1)),axis=1)
    p = (1+int((score(perm)>=observed-1e-12).sum()))/4096
    out.update(p=p,passed=bool(p<.01 and observed>0))
    return out


def evaluate(x,group,trim=False):
    t,v,y,arm = (x[k] for k in ("t","v","y","arm"))
    d = arm==0
    h = arm==1
    if trim:
        pre = d & (t<t[0]+1.25)
        d &= t>=t[0]+1.75
        check(set(v[pre]).isdisjoint(v[d|h]) and t[d][0]-t[pre][-1]>=.5,x["uid"])
    check(set(v[d]).isdisjoint(v[h]) and t[h][0]-t[d][-1]>=.5-1e-9,x["uid"])
    check(len(np.unique(v))==len(v) and min(d.sum(),h.sum())>=12,x["uid"])
    # Fit only on discovery. The scorer sorts times and uses the first retained time as zero.
    model = class_scan(t[d],v[d],y[d],arm[d])
    key = int.from_bytes(hashlib.sha256(x["uid"].encode()).digest()[:4],"little")
    broad = variability(t[d],y[d],SEED+key)
    use = d|h
    result = holdout_gate(t[use],v[use],y[use],arm[use],model,flares_enabled=False)
    repeated = variability(t[h],y[h],SEED+key+1) if broad["passed"] else {}
    per = result["periodic"] or {}
    null = per.get("exact_holdout_null") or {}
    periodic = bool(per.get("passed"))
    dip = bool((result["dip"] or {}).get("passed"))
    change = bool(repeated.get("passed"))
    proposed = bool((per.get("train_snr") or 0)>=5 and per["discovery_trend_delta_bic"]>10)
    check(not periodic or proposed,"Period leakage")
    info = dict(uid=x["uid"],group=group,field=x["field"],source=x["source"],
                n_discovery=int(d.sum()),n_confirm=int(h.sum()),discovery_h=float(np.ptp(t[d])),
                confirm_h=float(np.ptp(t[h])),gap_h=float(t[h][0]-t[d][-1]),
                discovery_period_h=per.get("period_h"),train_snr=per.get("train_snr"),
                holdout_snr=per.get("holdout_snr"),period_proposed=proposed,period_pass=periodic,
                free_phase=per.get("heldout_phase_free"),null_p=null.get("p"),
                dip_proposed=bool(model["discovery_boxes"]),dip_pass=dip,
                variability_proposed=broad["passed"],variability_pass=change,
                variability_only=change and not (periodic or dip),
                any_proposed=proposed or bool(model["discovery_boxes"]) or broad["passed"],
                any_pass=periodic or dip or change,ogle=x.get("ogle") if x.get("sep",99)<=.3 else None,
                ogle_sep=x.get("sep"),catalog_period_h=None,period_agrees=None,alias=None)
    detail = dict(summary=info,discovery=model,confirmation=result,variability=[broad,repeated],
                  discovery_visits=v[d],confirm_visits=v[h])
    return info,detail


def micro_curves():
    with (PREV/"cases.csv").open() as f:
        previous = {r["candidate"]:r for r in csv.DictReader(f)}
    groups = defaultdict(list)
    with (MICRO/"microstamp_lightcurves.csv").open() as f:
        for row in csv.DictReader(f):
            uid = row["patch"]+"-"+row["source"]
            if uid in previous:
                groups[uid].append(row)
    for uid,rows in sorted(groups.items()):
        rows.sort(key=lambda r:r["utc"])
        check(len(rows)==len({r["visit"] for r in rows})==438,uid)
        use = np.array([r["usable"]=="True" for r in rows])
        clock = np.array([datetime.fromisoformat(r["utc"]).timestamp()/3600 for r in rows])[use]
        clock -= clock[0]
        cut = .6*clock[-1]
        arm = np.where(clock<=cut,0,np.where(clock>=cut+.5,1,-1))
        yield dict(uid=uid,field=rows[0]["patch"],source=int(rows[0]["source"]),
                   t=clock,v=np.arange(len(rows))[use],arm=arm,
                   y=np.array([float(r["fractional_flux"]) for r in rows])[use])


def benchmark(log):
    rows,mapping = long_field()
    chosen = select_controls(rows)
    log("freeze","succeeded",batch=BATCH,controls=file_sha256(OUT/"controls.csv"),
        distinct=len(chosen),plan=file_sha256(Path(__file__)))
    results = []
    details = []
    def add(x,group,trim=False):
        info,detail = evaluate(x,group,trim)
        results.append(info)
        details.append(detail)
        return info

    # Scores are frozen before comparing against the labels and published periods.
    panel = [add(x,"panel") for x in dataset(KNOWN/"blind_stage_b")]
    truth = {r["alias"]:r for r in read(KNOWN/"ground_truth_sealed.json")["targets"]}
    for item in panel:
        label = truth[item["uid"]]
        item["source"] = label["exact_id"]
        item["field"] = label["detector"]
        if str(label["catalog_id"]).startswith("OGLE-"):
            item["group"] = "known"
            item["ogle"] = label["catalog_id"]
            p = label["period_hours_catalog"][0]
            item["catalog_period_h"] = p
            found = item["discovery_period_h"]
            factors = (1,.5,2) if label["expected_class"].startswith("ECL") else (1,)
            match = next((k for k in factors if found and abs(found/p-k)<.1*k),None)
            item["alias"] = match
            item["period_agrees"] = bool(match and item["period_pass"])
        else:
            item["group"] = "reference" if label["expected_class"]=="quiet" else "prior"
    log("sealed_panel","succeeded",batch=BATCH,measured=len(panel),
        missing=sorted(set(truth)-{r["uid"] for r in panel}))
    print("Panel timing complete",flush=True)
    cases = list(micro_curves())
    for x in cases:
        add(x,"retest")
    for i,x in enumerate(rows):
        # Quiet controls appear only in their buffered benchmark arm.
        if x["uid"] in chosen:
            add(x,"quiet",True)
        else:
            add(x,"field")
        if (i+1)%250==0:
            print("Processed",i+1,flush=True)
            log("scan","succeeded",batch=BATCH,processed=i+1)
    with (PREV/"cases.csv").open() as f:
        coverage = []
        for r in csv.DictReader(f):
            patch,j = r["candidate"].rsplit("-",1)
            uid = mapping.get((patch,j))
            ref = next((z for z in results if z["uid"]==r["candidate"] or z["uid"]==uid),None)
            coverage.append(dict(candidate=r["candidate"],previous_h=r["period"],long_uid=uid,
                                 retested=ref is not None,period_h=ref["discovery_period_h"] if ref else None,
                                 periodic=ref["period_pass"] if ref else None,
                                 variability=ref["variability_pass"] if ref else None,dip=ref["dip_pass"] if ref else None))
    table("previous.csv",coverage)
    table("scores.csv",results)
    save("diagnostics.json",details)
    return results


def summarize(results,log):
    rows = []
    for group in ("known","reference","quiet","field","prior","retest"):
        r = [z for z in results if z["group"]==group]
        counts = {k:sum(bool(z[k]) for z in r) for k in ("period_proposed","period_pass","dip_proposed",
                  "dip_pass","variability_proposed","variability_pass","variability_only","any_proposed","any_pass")}
        rows.append(dict(group=group,n=len(r),**counts))
        log("outcomes","succeeded",batch=BATCH,**rows[-1])
        print(rows[-1],flush=True)
    table("counts.csv",rows)
    q = next(r for r in rows if r["group"]=="quiet")
    check(q["n"]==300,"Incomplete benchmark")
    upper = beta.ppf(.95,q["any_pass"]+1,300-q["any_pass"]) if q["any_pass"]<300 else 1.
    with closing(sqlite3.connect(DB)) as db, db:
        db.execute("""CREATE TABLE scores(batch TEXT, cohort TEXT, uid TEXT, periodic INTEGER,
                       dip INTEGER, variability INTEGER, detail TEXT, PRIMARY KEY(batch,cohort,uid))""")
        db.executemany("INSERT INTO scores VALUES(?,?,?,?,?,?,?)",
                       [(BATCH,x["group"],x["uid"],x["period_pass"],x["dip_pass"],x["variability_pass"],
                         serialize(x)) for x in results])
    save("summary.json",dict(batch=BATCH,scanner_counts=rows,quiet_binomial_upper95=upper,
                             peak_rss_mib=resource.getrusage(resource.RUSAGE_SELF).ru_maxrss/1024))
    log("complete","succeeded",batch=BATCH,records=len(results),
        sha256={f.name:file_sha256(f) for f in sorted(OUT.iterdir()) if f.suffix in (".csv",".json")})


def main():
    OUT.mkdir()
    with progress_run(DB,"sprint4-long-window") as log:
        verify()
        log("preflight","succeeded",batch=BATCH,network="none",threads=1,cpus=1.5,memory_gib=2,
            inputs=file_sha256(OUT/"inputs.json"))
        summarize(benchmark(log),log)
    with closing(sqlite3.connect(DB)) as db:
        check(db.execute("pragma integrity_check").fetchall()==[("ok",)] and
              not db.execute("pragma foreign_key_check").fetchall(),"SQLite check")
        check(db.execute("select status from runs").fetchall()==[("succeeded",)],"Run status")
    require_checkpointed_sqlite(DB)
    write_sha256sums(OUT)


if __name__=="__main__":
    main()

