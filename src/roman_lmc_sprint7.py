"""Sprint 7. WFI09 fresh 2986, local timing and isolated catalog acquisition."""
import csv
from collections import Counter
from contextlib import closing
from datetime import datetime, timezone
import json
import os
from pathlib import Path
import sqlite3
import sys

import numpy as np
from progress import file_sha256 as sha, network_disabled, parse_sha256sums, progress_run

BATCH = os.environ["BATCH"]
OUT = Path("result")
DB = OUT/"progress.sqlite3"
S6 = Path("outputs/roman-verification/20261218T111021Z-sprint6")
META = Path("outputs/roman-independent-transits/metadata")
SEED = 20261213
SIAF = Path("data/kepler-ngc6811/roman_siaf.xml")
ROOT = "e482043c13493c3b9ab6492305242841204ea960c2202aa6067725dd3b065d3c"


def check(test, message):
    if not test:
        raise ValueError(message)


def read(path):
    return json.loads(path.read_text())


def save(name, data):
    (OUT/name).write_text(json.dumps(data, default=lambda v:v.tolist(), allow_nan=False,indent=2)+"\n")


def table(name, rows):
    with (OUT/name).open("w",newline="") as f:
        w = csv.DictWriter(f,fieldnames=list(rows[0]))
        w.writeheader()
        w.writerows(rows)


def rows(path):
    with path.open(encoding="utf-8-sig") as f:
        return list(csv.DictReader(f))


def checked(root,name):
    p = root/name
    check(sha(p)==parse_sha256sums((root/"SHA256SUMS").read_text())[name],str(p))
    return p


def target():
    check(sha(S6/"SHA256SUMS")==ROOT,"Sprint 6 seal changed")
    a,b = read(checked(S6,"catalogs.json"))["2986"]["icrs"]
    return dict(ra_deg=a,dec_deg=b,source=2986,patch="wfi09-fresh")


def coverage(log):
    from kepler_overlap_cutouts import apertures, nominal_margins
    s = target()
    sky = np.array([s["ra_deg"],s["dec_deg"]])
    detectors = apertures(SIAF)
    check(len(detectors)==18,"detectors")
    scale = np.array([3600*np.cos(np.deg2rad(sky[1])),3600.])
    details = []
    hashes = {str(SIAF):sha(SIAF),str(S6):ROOT}
    for path in sorted(META.glob("visits_*.csv")):
        hashes[str(path)] = sha(path)
        for r in rows(path):
            if r.get("exposure_type")!="WFI_IMAGE":
                continue
            if not all(r.get(k) for k in ("pa_v3","wfi_cen_ra","wfi_cen_dec")):
                continue
            if abs(float(r["wfi_cen_dec"])-sky[1])>1:
                continue
            margins = nominal_margins(r,detectors,np.zeros((1,2)),sky_origin=sky,sky_scale=scale)[:,0]
            i = int(np.argmax(margins))
            details.append(dict(dataset=path.stem[7:],visit=r["visit_id"],utc=r["start_utc"],filters=r["filters"],
                nearest=list(detectors)[i],margin_arcsec=margins[i],nominal=bool(margins[i]>=0)))
    m = [r for r in details if r["dataset"]=="M"]
    check(len(m)==len(set(r["visit"] for r in m))==795,"M inventory")
    counts = Counter((r["dataset"],r["utc"][:10],r["nearest"],r["nominal"]) for r in details if r["dataset"]=="M" or r["margin_arcsec"]>=-15)
    print("footprints",counts.most_common(20),flush=True)
    print("M margins",[(k,min(z),max(z)) for k in sorted({r["utc"][:10] for r in m})
                       for z in [[r["margin_arcsec"] for r in m if r["utc"][:10]==k]]],flush=True)
    table("footprints.csv",details)
    save("coverage_inputs.json",dict(batch=BATCH,target=s,hashes=hashes,image=os.environ["IMAGE"]))
    log("footprints","succeeded",batch=BATCH,visits=len(m),sha256=sha(OUT/"footprints.csv"))


def fetch(log):
    import roman_lmc_source_820_catalogs as q
    import roman_lmc_repeat_catalogs as repeat
    from roman_lmc_class_b_catalogs import ROSTER
    q.OUT = OUT
    q.RECEIPTS = OUT/"catalog_receipts"
    q.evidence = lambda:(target(),None,None,{"sprint6":ROOT})
    # Archive only remote queries here. Offline OGLE-IV scans are added at assessment.
    q.CLASSES = ()
    repeat.RADIUS = 5/3600
    q.RADIUS = 5.
    def record(stage,status,**kwargs):
        log(stage.replace("source_820","fresh_2986"),status,batch=BATCH,**kwargs)
    q.query(record)
    report = read(OUT/"catalog_queries.json")
    report["requested_radius_arcsec"]=2.
    report["catalogs"]["aavso_vsx"]["query_radius_arcsec"]=5.
    save("catalog_queries.json",report)
    check(len(report["catalogs"])==18 and set(report["catalogs"])<=ROSTER,"catalog list")
    for k,r in report["catalogs"].items():
        print(k,r["status"],len(r["matches"]),r.get("error","")[:120],flush=True)
    log("remote_receipts","succeeded",batch=BATCH,sha256=sha(OUT/"catalog_queries.json"))

def headers(log):
    from concurrent.futures import ThreadPoolExecutor
    import requests
    from roman_lmc_microstamps import RemoteObject,header_tree
    from roman_lmc_source_820_catalogs import tap_cone, OGLE
    s = target()
    sky = (s["ra_deg"],s["dec_deg"])
    foot = rows(OUT/"footprints.csv")
    q = [r for r in foot if r["dataset"]=="Q" and r["filters"]=="F146×1" and r["nominal"]=="True"]
    early = [r for r in foot if r["dataset"]=="M" and r["utc"].startswith("2026-11-17")]
    check(len(q)==51 and len(early)==216,"nominal coverage changed")
    (OUT/"headers").mkdir()
    def probe(r):
        pid = "1006" if r["dataset"]=="Q" else "1018"
        v,det = r["visit"],r["nearest"]
        key = f"r{v}_0001_{det.lower()}_f146_cal.asdf"
        url = f"https://stpubdata.s3.us-east-1.amazonaws.com/roman/public/{pid}/L2/{key}"
        errors = []
        for host in (url,url.replace("s3.us-east-1","s3")):
            try:
                with requests.Session() as session:
                    a = RemoteObject(session,host)
                    prefix,w,identity = header_tree(a.read(0,131072))
                check(identity==(v,det,"F146"),identity)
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
    with ThreadPoolExecutor(max_workers=4) as pool:
        result = list(pool.map(probe,[early[0],early[107],early[-1],*q]))
    save("headers.json",result)
    print("WCS",Counter((r["dataset"],r["utc"][:10],r["usable"],"center" in r) for r in result))
    print("early",[(r.get("margin_px"),r["errors"][:1]) for r in result[:3]],"Q",result[3])
    log("WCS","succeeded",batch=BATCH,verified=sum("center" in r for r in result),
        available=sum(r["usable"] for r in result),sha256=sha(OUT/"headers.json"))
    if read(OUT/"catalog_queries.json")["catalogs"]["ogle_ocvs"]["status"]!="queried":
        try:
            query = tap_cone((OGLE,OGLE+"?"),"ogle.objects_all AS a",
                    "a.object_id,a.raj2000 AS ra,a.dej2000 AS dec,a.ogle_vartype,a.subtype,a.period",
                    "a.raj2000,a.dej2000",s,OUT/"catalog_receipts","ogle-retry",radius=5.001)
            retry = dict(status="queried",matches=query)
        except (OSError,RuntimeError,ValueError) as exc:
            retry = dict(status="unavailable",matches=[],error=str(exc))
        save("ogle_retry.json",retry)
        print("OCVS retry",retry)
        log("ogle_retry","succeeded",batch=BATCH,availability=retry["status"])

def pixels(log):
    from concurrent.futures import ThreadPoolExecutor
    import requests
    from roman_lmc_microstamps import RemoteObject
    from roman_lmc_microstamps_transport import read_stamps
    plan = read(checked(OUT,"headers.json"))
    selected = [r for r in plan if r["dataset"]=="Q" and r["usable"]]
    check(len(selected)==49 and len(set(r["visit"] for r in selected))==49,"header set")
    (OUT/"stamps").mkdir(exist_ok=True)
    def obtain(r):
        v = r["visit"]
        prefix = OUT/"headers"/(v+".asdf")
        check(sha(prefix)==r["header_sha256"] and r["margin_px"]>=45,v)
        check(r["url"].endswith("/1006/L2/r"+v+"_0001_"+r["nearest"].lower()+"_f146_cal.asdf"),v)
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
    with ThreadPoolExecutor(max_workers=4) as pool:
        for a in pool.map(obtain,selected):
            results.append(a)
            log("stamp","succeeded" if a["status"]=="ok" else "failed",batch=BATCH,**{k:v for k,v in a.items() if k!="status"})
            if len(results)%8==1 or a["status"]!="ok":
                print(len(results),a,flush=True)
    save("stamps.json",results)
    print("cutouts",Counter(a["status"] for a in results),sum(a["requested"] for a in results))
    log("pixels","succeeded",batch=BATCH,sha256=sha(OUT/"stamps.json"))

def catalogs(log):
    from astropy.coordinates import SkyCoord
    from astropy.time import Time
    from catalog_match import parse_catalog, CLASSES
    from roman_lmc_class_b_catalogs import ROSTER,match
    from roman_lmc_sprint4 import PREV
    source = target()
    center = SkyCoord(source["ra_deg"],source["dec_deg"],unit="deg")
    report = read(checked(OUT,"catalog_queries.json"))
    check(report["source"]==source,"wrong catalog position")
    queries = report["catalogs"]
    if queries["ogle_ocvs"]["status"]!="queried":
        queries["ogle_ocvs"] = read(checked(OUT,"ogle_retry.json"))
    locked = read(checked(PREV,"inputs.json"))["local_ogle_ident_sha256"]
    for name in CLASSES:
        path = Path("data/ogle-lmc")/(name+"-ident.dat")
        check(sha(path)==locked[str(path)],str(path))
        ids,sky = parse_catalog(path.read_bytes())
        sep = center.separation(sky).arcsec
        k = int(sep.argmin())
        queries["ogle_iv_"+name] = dict(status="queried",sha256=sha(path),n=len(ids),
            nearest_arcsec=sep[k],nearest=ids[k],matches=[dict(id=ids[i],ra_deg=sky.ra.deg[i],
            dec_deg=sky.dec.deg[i]) for i in np.flatnonzero(sep<=5)])
    check(set(queries)==ROSTER and all(r["status"]=="queried" for r in queries.values()),"missing catalogs")
    result = match(source,queries,Time("2026-11-30T00:00:00"),{k:5. for k in queries})
    summary = []
    for name,group in sorted(queries.items()):
        context = [r for r in result["context"] if r["catalog"]==name]
        nearby = [r for r in context if r["within_association"]]
        nearest = context[0] if context else {}
        summary.append(dict(catalog=name,source="verified local" if "sha256" in group else "live",
            status=group["status"],within_5=len(context),within_2=len(nearby),
            variable_2=sum(bool(r["variability_candidate_flag"]) for r in nearby),
            nearest_id=nearest.get("identifier",group.get("nearest")),
            nearest_arcsec=nearest.get("separation_arcsec",group.get("nearest_arcsec")),
            nearest_px=nearest["separation_arcsec"]/.11 if context else None))
    save("catalog_match.json",result)
    save("catalog_inputs.json",queries)
    table("catalogs.csv",summary)
    print("catalogs",result["novelty_status"],[r for r in summary if r["within_5"]],flush=True)
    log("catalogs","succeeded",batch=BATCH,total=len(summary),verdict=result["novelty_status"],
        variables=result["variable_matches_within_2_arcsec"],sha256=sha(OUT/"catalogs.csv"))


def irregular(t,y,seed):
    from roman_lmc_sprint4 import variability, mad
    t = t-t.min()
    line = np.column_stack((np.ones(len(t)),t))
    resid = y-line@np.linalg.lstsq(line,y,rcond=None)[0]
    # Check for ordered residuals beyond a linear trend on a 30-min block scale.
    idx = np.floor(2*t).astype(int)
    bins = np.array([i for i in np.unique(idx) if (idx==i).sum()>=3])
    adjacent = np.flatnonzero(np.diff(bins)==1)
    result = dict(n=len(t),span_h=np.ptp(t),scatter=mad(y),p90_p10=np.ptp(np.percentile(y,[10,90])),
        raw=variability(t,y,seed),detrended=variability(t,resid,seed),blocks=len(bins),
        links=len(adjacent),p=None,passed=False)
    if len(adjacent)<10:
        return result
    z = np.array([np.median(resid[idx==i]) for i in bins])
    z = z-np.mean(z)
    def score(a):
        return np.sum(a[...,adjacent]*a[...,adjacent+1],axis=-1)
    observed = score(z)
    if observed<=0 or not result["detrended"]["passed"]:
        return result
    perm = np.random.default_rng(seed).permuted(np.tile(z,(16384,1)),axis=1)
    p = (1+int((score(perm)>=observed-1e-12).sum()))/16385
    result.update(p=p,passed=p<.01)
    return result


def long_series(log):
    from roman_lmc_sprint4 import FIELD, MICRO, dataset, micro_curves
    from roman_lmc_sprint5 import prior
    uid = "wfi09-fresh-2986"
    star, = [x for x in micro_curves() if x["uid"]==uid]
    old = prior()
    controls = [x for x in dataset(FIELD) if x["uid"] in old and old[x["uid"]]["summary"]["group"]=="quiet"]
    check(len(controls)==300,"quiet roster")
    info = read(checked(S6,"variability.json"))["2986"]
    data = sorted([r for r in rows(MICRO/"microstamp_lightcurves.csv") if r["patch"]=="wfi09-fresh" and r["source"]=="2986"],key=lambda r:r["utc"])
    t,y,v,arm = (star[k] for k in ("t","y","v","arm"))
    check(set(v[arm==0]).isdisjoint(v[arm==1]) and min(t[arm==1])-max(t[arm==0])>=.5,"split")
    series = []
    for a in (0,1):
        mask = arm==a
        check((v[mask]==old[uid][("discovery_visits","confirm_visits")[a]]).all(),"visit changed")
        diag = irregular(t[mask],y[mask],SEED+a)
        check(diag["n"]==info["raw"][a]["n"],"Sprint 6")
        series.append(diag)
    table("M_series.csv",[dict(visit=data[i]["visit"],utc=data[i]["utc"],arm=int(a),flux=f,error=float(data[i]["fractional_error"])) for i,a,f in zip(v,arm,y)])
    quiet = []
    for x in controls:
        tests = [irregular(x["t"][k],x["y"][k],SEED+i) for i,k in enumerate(
            ((x["arm"]==0)&(x["t"]>=x["t"][0]+1.75),x["arm"]==1))]
        quiet.append(dict(uid=x["uid"],detector=x["field"],tests=tests,
            powered=all(r["links"]>=10 for r in tests),passed=all(r["passed"] for r in tests)))
    save("controls.json",quiet)
    result = dict(arms=series,alerts=sum(r["passed"] for r in quiet),powered=sum(r["powered"] for r in quiet),
                  controls=len(quiet),wfi09=sum(r["detector"]=="WFI09" for r in quiet),
                  wfi09_alerts=sum(r["passed"] and r["detector"]=="WFI09" for r in quiet))
    save("irregular.json",result)
    print("M",result,flush=True)
    log("irregular","succeeded",batch=BATCH,alerts=result["alerts"],powered=result["powered"],sha256=sha(OUT/"irregular.json"))

def q_order(t,y,det):
    # Conditional on the detector sequence. Adjacent pairs must be <=5 minutes apart.
    n = len(t)
    i = np.flatnonzero(np.diff(t)<=300)
    result = dict(n=n,p=None,links=len(i),passed=False)
    if n:
        result.update(span_min=np.ptp(t)/60,median=np.median(y),p90_p10=np.ptp(np.percentile(y,[10,90])))
    if n<12 or len(i)<8:
        return result
    z = y-np.median(y)
    scale = np.median(np.abs(z))*1.4826
    if scale<=0:
        return result
    z = np.clip(z/scale,-4,4)
    def stat(w):
        return np.sum(w[...,i]*w[...,i+1],axis=-1)
    value = stat(z)
    rng = np.random.default_rng(SEED)
    null = np.tile(z,(16384,1))
    for label in np.unique(det):
        ix = det==label
        null[:,ix] = rng.permuted(null[:,ix],axis=1)
    p = (1+int((stat(null)>=value-1e-12).sum()))/16385
    result.update(p=p,passed=bool(value>0 and 2*p<.01))
    return result


def earlier(log):
    from scipy.spatial import cKDTree
    from roman_lmc_sprint4 import DISC
    from roman_lmc_microstamps import header_tree
    from roman_lmc_sprint5_pixels import reference_shift
    from roman_visit_precision import aperture_weights
    path = Path("tmp/roman-lmc-discovery/wfi09-fresh_pixels.npz")
    check(sha(path)==read(checked(DISC,"wfi09-fresh_extraction.json"))["checkpoint_sha256"],"scene hash")
    with np.load(path) as z:
        sky = z["sky"].T
        s = target()
        np.testing.assert_allclose(sky[2986],[s["ra_deg"],s["dec_deg"]],rtol=0,atol=1e-8)
        offset = (sky-sky[2986])*[np.cos(np.deg2rad(s["dec_deg"]))*3600/.11,3600/.11]
        separation = np.linalg.norm(offset,axis=1)
        nearest = cKDTree(offset).query(offset,k=2)[0][:,1]
        refs = np.flatnonzero((separation>10)&(separation<29)&(nearest>=4)&~z["saturated"].astype(bool))
    print("reference pool",len(refs))
    check(len(refs)>=4,"Insufficient Q reference pool")
    ids = np.r_[2986,refs]
    plan = {r["visit"]:r for r in read(checked(OUT,"headers.json"))}
    receipts = read(checked(OUT,"stamps.json"))
    obs = sorted([a["visit"] for a in receipts if a["status"]=="ok"],key=lambda v:plan[v]["utc"])
    check(len(obs)==len(set(obs))==49 and set(obs).isdisjoint(r["visit"] for r in rows(OUT/"M_series.csv")),"Q visit split")
    hashes = {a["visit"]:a["sha256"] for a in receipts if a["status"]=="ok"}
    t = np.array([datetime.fromisoformat(plan[v]["utc"]).timestamp() for v in obs])
    det = np.array([plan[v]["nearest"] for v in obs])
    day = np.array([plan[v]["utc"][:10] for v in obs])
    radii = (3.,2.5)
    flux = np.full((len(radii),len(obs),len(ids)),np.nan)
    sigma = np.full_like(flux,np.nan)
    shifts = []
    for i,v in enumerate(obs):
        path = OUT/"stamps"/(v+".npz")
        header = OUT/"headers"/(v+".asdf")
        check(sha(path)==hashes[v] and sha(header)==plan[v]["header_sha256"],v)
        _,w,identity = header_tree(header.read_bytes())
        check(identity==(v,det[i],"F146"),v)
        with np.load(path) as pack:
            im,err,dq,origin = [pack[k] for k in ("data","err","dq","origin")]
        xy = np.array(w.invert(*sky[ids].T,with_bounding_box=False)).T-origin
        mask = (dq!=0)|~np.isfinite(im)|~np.isfinite(err)|(err<=0)
        offsets = [p for c in xy[1:] if (p:=reference_shift(im,mask,c)) is not None]
        shift = np.median(offsets,axis=0) if len(offsets)>=3 else None
        shifts.append(dict(visit=v,stars=len(offsets),shift=shift))
        if shift is None:
            continue
        for j,c in enumerate(xy+shift):
            for k,r in enumerate(radii):
                op = aperture_weights((im,err,dq,mask,None),c,r,allow_masked_wings=True)
                if op is None:
                    continue
                box,_,_,_,weights,_ = op
                good = weights!=0
                flux[k,i,j] = weights[good]@im[box][good]
                sigma[k,i,j] = np.linalg.norm(weights[good]*err[box][good])
    save("registration.json",shifts)
    np.savez_compressed(OUT/"Q_flux.npz",source=ids,visit=obs,flux=flux,formal_sigma=sigma,radii=radii)
    summary = []
    output = []
    for k,radius in enumerate(radii):
        x,e = flux[k],sigma[k]
        with np.errstate(invalid="ignore",divide="ignore"):
            ref = np.ma.median(np.ma.masked_invalid(x),axis=0).filled(np.nan)
            noise = np.ma.median(np.ma.masked_invalid(e),axis=0).filled(np.nan)
            keep = np.flatnonzero((ids!=2986)&(ref>10*noise)&(np.isfinite(x).sum(axis=0)>=len(obs)/2))
            print("radius",radius,"refs",len(keep),"valid target",np.isfinite(x[:,0]).sum(),flush=True)
            check(len(keep)>=4,"Q reference support")
            norm = x/ref
        for j in np.r_[0,keep]:
            others = keep[keep!=j]
            gain = np.ma.median(np.ma.masked_invalid(norm[:,others]),axis=1).filled(np.nan)
            valid = (np.isfinite(norm[:,others]).sum(axis=1)>=3)&np.isfinite(norm[:,j])&(gain>0)
            lc = norm[:,j]/gain
            for date in np.unique(day):
                use = valid&(day==date)
                a = q_order(t[use],lc[use],det[use])
                summary.append(dict(source=int(ids[j]),date=date,radius=radius,**a))
                if j==0:
                    print(summary[-1],flush=True)
            if j==0:
                for i,v in enumerate(obs):
                    output.append(dict(visit=v,utc=plan[v]["utc"],detector=det[i],radius=radius,
                        valid=bool(valid[i]),relative_flux=lc[i] if valid[i] else None,
                        formal_error=e[i,0]/abs(ref[0]*gain[i]) if valid[i] else None))
    table("Q_series.csv",output)
    save("Q_order.json",summary)
    log("independent_Q","succeeded",batch=BATCH,stamps=len(obs),sha256=sha(OUT/"Q_order.json"))

def sensitivity(log):
    from scipy.ndimage import map_coordinates
    from roman_lmc_microstamps import header_tree
    with np.load(OUT/"Q_flux.npz") as z:
        f,e,ids,visits = [z[k] for k in ("flux","formal_sigma","source","visit")]
    headers = {r["visit"]:r for r in read(OUT/"headers.json")}
    offsets = {r["visit"]:r["shift"] for r in read(OUT/"registration.json")}
    det = np.array([headers[v]["nearest"] for v in visits])
    t = np.array([datetime.fromisoformat(headers[v]["utc"]).timestamp() for v in visits])
    window = t-t[0]<3*3600
    trials = read(OUT/"Q_order.json")
    refs = [a for a in trials if a["radius"]==3 and a["date"]=="2026-11-09" and a["source"]!=2986]
    labels = {r["source"] for r in refs}
    keep = np.flatnonzero(np.isin(ids,list(labels)))
    check(len(keep)==len(refs),"reference ids")
    raw = f[0]/np.ma.median(np.ma.masked_invalid(f[0]),axis=0).filled(np.nan)
    def calibrate(index):
        r = raw[:,index]
        gain = np.ma.median(np.ma.masked_invalid(r),axis=1).filled(np.nan)
        gain[np.isfinite(r).sum(1)<3] = np.nan
        return raw[:,0]/gain,gain
    failures = [a["source"] for a in refs if a["passed"]]
    report = dict(n_refs=len(refs),ref_alerts=failures,comparison=[])
    for name,index in (("all",keep),("even",keep[::2]),("odd",keep[1::2]),
                       ("remove_ordered",keep[~np.isin(ids[keep],failures)])):
        flux,gain = calibrate(index)
        for sensor in ("all","WFI08"):
            valid = window & np.isfinite(flux)
            if sensor!="all":
                valid &= det==sensor
            y = flux[valid]
            ts = t[valid]-t[valid].min()
            slope = np.polyfit(ts,y,1)
            residual = y-np.polyval(slope,ts)+np.median(y)
            report["comparison"].append(dict(name=name,detector=sensor,ref_count=len(index),
                first_last_ratio=np.median(y[-5:])/np.median(y[:5]),slope_hr=slope[0]*3600,
                order=q_order(ts,y,det[valid]),linear_residual=q_order(ts,residual,det[valid])))
    flux,gain = calibrate(keep)
    # Reproject WFI08 stamps on the same tangent grid, with the reference-star
    # registration and visit gain. Contrast the first/last chronological thirds.
    target_pos = target()
    ra,dec = target_pos["ra_deg"],target_pos["dec_deg"]
    dy,dx = np.mgrid[-9:10,-9:10]
    radius = np.hypot(dx,dy)
    sky = (ra-dx*.11/(3600*np.cos(np.deg2rad(dec))),dec+dy*.11/3600)
    ix = np.flatnonzero(window & (det=="WFI08") & np.isfinite(flux))
    frames = []
    for i in ix:
        v = visits[i]
        with np.load(OUT/"stamps"/(v+".npz")) as z:
            im = np.where(z["dq"]==0,z["data"],np.nan)
            x,y = np.array(offsets[v])-z["origin"]
        w = header_tree((OUT/"headers"/(v+".asdf")).read_bytes())[1]
        u,b = w.invert(*sky,with_bounding_box=False)
        img = map_coordinates(im,[b+y,u+x],order=1,cval=np.nan)
        frames.append((img-np.nanmedian(img[radius>=7]))/gain[i])
    n = len(ix)//3
    check(n>=4,"insufficient stack")
    def combine(block):
        return np.ma.median(np.ma.masked_invalid(block),axis=0).filled(np.nan)
    delta = combine(frames[-n:])-combine(frames[:n])
    peak = np.unravel_index(np.nanargmax(np.where(radius<=6,delta,np.nan)),delta.shape)
    report["difference"] = dict(frames=n,early=visits[ix[:n]],late=visits[ix[-n:]],
        west_px=dx[peak],north_px=dy[peak],peak=delta[peak],
        center=delta[9,9],valid_center=[int(np.isfinite(np.array(b)[:,9,9]).sum()) for b in (frames[:n],frames[-n:])])
    np.save(OUT/"Q_difference.npy",delta)
    save("sensitivity.json",report)
    print("Nov 9",len(refs),failures,[(r["name"],r["detector"],r["first_last_ratio"],r["order"]["p"],r["linear_residual"]["p"]) for r in report["comparison"]],report["difference"],flush=True)
    svg = ['<svg xmlns="http://www.w3.org/2000/svg" width="1100" height="410" viewBox="0 0 1100 410">',
        '<rect width="1100" height="410" fill="#fff"/><g font-family="sans-serif" fill="#172c49">',
        '<text x="36" y="36" font-size="22" font-weight="bold">WFI09-2986 · Roman F146 · November 2026</text>',
        '<text x="36" y="63" font-size="15">Relative flux vs minutes since first visit</text>',
        '<text x="493" y="63" font-size="15" fill="#065e9e">● WFI08</text>',
        '<text x="607" y="63" font-size="15" fill="#bc5321">● Other detectors</text>']
    for start,which,title,limit in [(66,window,"9 November",80),(450,~window,"10 November",40)]:
        svg.append(f'<text x="{start}" y="103" font-weight="bold">{title}</text>')
        for level in (.8,1.,1.2,1.4):
            y = 344-(level-.7)*300
            svg.append(f'<path d="M{start},{y}h310" stroke="#ccd4df"/><text x="{start-8}" y="{y+5}" text-anchor="end">{level:.1f}</text>')
        for m in range(0,limit+1,limit//4):
            svg.append(f'<text x="{start+310*m/limit}" y="362" text-anchor="middle">{m}</text>')
        for i in np.flatnonzero(which&np.isfinite(flux)):
            color = "#065e9e" if det[i]=="WFI08" else "#bc5321"
            x = start+310*(t[i]-t[which].min())/(60*limit)
            svg.append(f'<circle cx="{x:.1f}" cy="{344-(flux[i]-.7)*300:.1f}" r="4" fill="{color}"/>')
    svg.append('<text x="835" y="103" font-weight="bold">9 Nov · WFI08 late − early</text>')
    scale = np.nanmax(np.abs(delta))
    for (a,b),val in np.ndenumerate(delta):
        col = "#b4b4b4" if not np.isfinite(val) else ("#b73226" if val>0 else "#204e88")
        opacity = abs(val)/scale if np.isfinite(val) else 1
        svg.append(f'<rect x="{835+b*12}" y="{114+(18-a)*12}" width="12" height="12" fill="{col}" opacity="{opacity:.3f}"/>')
    svg.extend(['<circle cx="949" cy="228" r="30" fill="none" stroke="#172c49"/>',
        '<text x="835" y="362" font-size="14">Red = brighter · North up</text>',
        '<text x="36" y="396" font-size="14">Each point is a usable 3-pixel aperture measurement. The circle marks 2.5 pixels around the catalog position.</text></g></svg>'])
    (OUT/"Q_check.svg").write_text("\n".join(svg))
    log("Q_sensitivity","succeeded",batch=BATCH,sha256=sha(OUT/"sensitivity.json"))

def analysis(log):
    from roman_lmc_sprint4 import verify
    verify()
    check(read(OUT/"coverage_inputs.json")["batch"]==BATCH,"batch mismatch")
    catalogs(log)
    long_series(log)
    earlier(log)
    sensitivity(log)

def run(job, func):
    check(network_disabled()==(job not in ("fetch","headers","pixels")),"network mode")
    OUT.mkdir(exist_ok=True)
    with progress_run(DB,"sprint7-"+job) as log:
        log("begin","succeeded",batch=BATCH,code_sha256=sha(Path(__file__)),seed=SEED)
        func(log)
    with closing(sqlite3.connect(DB)) as db:
        check(db.execute("pragma integrity_check").fetchall()==[("ok",)] and
              not db.execute("pragma foreign_key_check").fetchall(),"SQLite")
        check(db.execute("select distinct status from runs").fetchall()==[("succeeded",)],"ledger")
    sums=OUT/"SHA256SUMS"
    sums.write_text("".join(f"{sha(p)}  {p.relative_to(OUT)}\n" for p in sorted(OUT.rglob("*")) if p.is_file() and p!=sums))


if __name__=="__main__":
    run(sys.argv[1],dict(coverage=coverage,fetch=fetch,headers=headers,pixels=pixels,analysis=analysis)[sys.argv[1]])

