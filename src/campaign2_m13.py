"""Dataset L, campaign 2. Metadata only."""
import csv,os,sys,re,json,shutil,sqlite3,time,resource
from pathlib import Path
from collections import Counter
from datetime import datetime
from contextlib import closing
import numpy as np
from progress import file_sha256 as sha,progress_run,network_disabled,require_checkpointed_sqlite,write_sha256sums
O=Path("recon")
B=os.environ["BATCH"]
V=O/"visits_L.csv"
URL="https://roman-docs.stsci.edu/files/278176941/278176951/1/1796739031734/visits_L.csv"
def check(flag,msg):
    if not flag: raise ValueError(msg)
def rows(p):
    with p.open() as f: return list(csv.DictReader(f))
def save(name,obj):
    (O/name).write_text(json.dumps(obj,allow_nan=False,indent=2,default=lambda x:x.tolist())+"\n")
def table(path,items):
    with path.open("w") as f:
        w=csv.DictWriter(f,fieldnames=list(items[0]));w.writeheader();w.writerows(items)

def visitlist(log):
    import requests
    cached=Path("tmp/roman-independent-transits/metadata/visits_L.csv")
    try:
        r=requests.get(URL,timeout=25)
        r.raise_for_status()
        check(r.content.startswith(b"visit_id,"),"invalid CSV")
        V.write_bytes(r.content)
        source=URL
    except Exception as exc:
        check(sha(cached)=="62c423cb431799570d81c8390686e92b4ba21f52d4deae36345de5a1924adacc","cache")
        shutil.copy(cached,V)
        source="archived "+URL
        log("online_csv_fallback","succeeded",error=str(exc))
    a=rows(V)
    check(len(a)==len(set(t["visit_id"] for t in a)) and len(a)>0,"visits")
    for t in a:
        check(t["car_execution"] in ("CAR-912","CAR-912.2") and t["visit_id"].startswith("01055") and t["exposure_type"]=="WFI_IMAGE","contract")
    print(source,len(a))
    log("official","succeeded",source=source,n=len(a),sha256=sha(V))

def sample(log):
    visitlist(log)
    from astroquery.mast import MastMissions
    m=MastMissions(mission="roman_wfi")
    cols=m.get_column_list()
    print(cols.colnames)

    cols.write(O/"columns.ecsv",format="ascii.ecsv")

FIELDS="fileSetName visit_id dataset_category productLevel optical_element exposure_time effective_exposure_time program detector exposure_type ra dec orientation wcs_field_center_ra wcs_field_center_dec ra_reference dec_reference pa_v3 exposure_start_time exposure_end_time engineering_quality exposure_data_problem exposure_truncated guide_mode guide_star_id guide_window_id ephemeris_reference_frame ephemeris_time ephemeris_type spatial_x spatial_y spatial_z velocity_x velocity_y velocity_z pixel_scale calibration_software_version s_region ArchiveFileID".split()
def accept_mast_batch(path,ids):
    raw=path.read_bytes()
    check(len(raw)>300,"missing results")
    data=json.loads(raw)
    check("error" not in data and "results" in data,"missing results")
    for row in data["results"]:
        check(row["visit_id"] in ids,"outside whitelist")
    return data
def mast(log):
    from astroquery.mast import MastMissions,conf
    conf.timeout=100
    m=MastMissions(mission="roman_wfi")
    m.get_column_list()
    groups=[]
    for r in rows(V):
        n=int(r["filters"].split("×")[1])
        if not groups or groups[-1][0]+n>180 or len(groups[-1][1])>=24:
            groups.append([0,[]])
        groups[-1][0]+=n
        groups[-1][1].append(r["visit_id"])
    (O/"mast").mkdir(exist_ok=True)
    for i,(count,ids) in enumerate(groups):
        path=O/"mast"/f"{i:02d}.json"
        allowed=set(ids)
        if path.exists():
            accept_mast_batch(path,allowed)
            continue
        for retry in range(3):
            try:
                result=m.query_criteria_async(visit_id=ids,dataset_category="detector",limit=5000,select_cols=FIELDS)
                data=result.json()
                check("error" not in data and len(result.content)>300,"missing results")
                path.write_bytes(result.content)
                accept_mast_batch(path,allowed)
                print(i,len(ids),count,len(result.content))
                log("batch","succeeded",visits=ids,expected=count*18,sha256=sha(path))
                break
            except Exception as exc:
                print(type(exc),str(exc)[:120])
                log("retry","started",error=str(exc)[:150],index=i)
                time.sleep(2+retry)
        check(path.exists(),"MAST batch incomplete")
    save("batches.json",groups)

CENTER=(250.423475,36.461319)
BANDS="F062 F087 F106 F129 F146 F158 F184 F213".split()
CHIPS=[f"WFI{i:02d}" for i in range(1,19)]
def entries():
    for i,(n,ids) in enumerate(json.loads((O/"batches.json").read_text())):
        data=json.loads((O/"mast"/f"{i:02d}.json").read_bytes())
        for r in data["results"]:
            check(r["visit_id"] in ids,"outside whitelist")
            yield r

def midpoint(r):
    a,b=[datetime.fromisoformat(r["exposure_"+k+"_time"]) for k in ("start","end")]
    check(a<b,"time order")
    return a+(b-a)/2

def clock(log):
    from roman_bjd_tdb import midpoint_bjd_tdb
    from functools import lru_cache
    convert=lru_cache(None)(midpoint_bjd_tdb)
    official={r["visit_id"]:r for r in rows(V)}
    seen=set()
    for epoch,car in enumerate(["CAR-912","CAR-912.2"],1):
        records=[]
        for r in entries():
            visit=r["visit_id"]
            if official[visit]["car_execution"]!=car:continue
            check(str(r["program"])=="1055" and r["dataset_category"]=="detector" and r["exposure_type"]=="WFI_IMAGE","scope")
            check("2" in re.split(r"[, ]+",r["productLevel"]),"missing L2")
            name=r["fileSetName"]
            exp,chip,band=name[21:].upper().split("_")
            check(name.startswith("r"+visit+"_") and chip==r["detector"] and band==r["optical_element"]==official[visit]["filters"].split("×")[0],"identity")
            key=visit,int(exp),chip
            check(key not in seen,"duplicate detector")
            seen.add(key)
            mid=midpoint(r)
            check(mid.year==2026 and mid.month==9+epoch,"split")
            pos,vel=(tuple(float(r[k+"_"+a]) for a in "xyz") for k in ("spatial","velocity"))
            jd=convert(r["exposure_start_time"],r["exposure_end_time"],pos,vel,r["ephemeris_reference_frame"],*CENTER,float(r["ephemeris_time"]))
            check(np.isfinite(jd),"conversion")
            records.append(dict(epoch=epoch,car_execution=car,exposure_id=visit+"_"+exp,mid_utc=mid.isoformat(),bjd_tdb_m13=jd,**r))
        records.sort(key=lambda r:(r["mid_utc"],r["fileSetName"]))
        table(O/f"epoch_{epoch}.csv",records)
        stats={k:dict(Counter(str(r[k]) for r in records)) for k in "ephemeris_reference_frame ephemeris_type engineering_quality exposure_truncated guide_mode exposure_time exposure_data_problem calibration_software_version".split()}
        stats["guidestars"]=len(set(r["guide_star_id"] for r in records))
        print(epoch,len(records),str(stats)[:610])
        log("clock","succeeded",epoch=epoch,records=len(records),summary=stats,ref_icrs_deg=CENTER)
        save(f"quality_{epoch}.json",stats)
    expected={(v,i,c) for v,r in official.items() for i in range(1,1+int(r["filters"].split("×")[1])) for c in CHIPS}
    print("Missing",len(expected-seen),"extra",len(seen-expected))
    check(expected==seen,"detector coverage")
    shutil.copy("src/roman_bjd_tdb.py",O)
    log("inventory","succeeded",expected=len(expected),timing_inputs=convert.cache_info().misses,converter=sha(O/"roman_bjd_tdb.py"))

# Gnomonic projection, east/north tangent plane in arcsec. ICRS polygon arcs map to lines.
S=180*3600/np.pi
a0,d0=np.radians(CENTER)
def project(coords):
    a,d=np.moveaxis(np.radians(coords),-1,0)
    z=np.sin(d0)*np.sin(d)+np.cos(d0)*np.cos(d)*np.cos(a-a0)
    check(np.all(z>0.99),"WCS")
    return np.stack([np.cos(d)*np.sin(a-a0)/z,
        (np.cos(d0)*np.sin(d)-np.sin(d0)*np.cos(d)*np.cos(a-a0))/z],axis=-1)*S
def sky(xy):
    x,y=np.moveaxis(xy/S,-1,0)
    t=np.cos(d0)-y*np.sin(d0)
    return np.degrees(np.stack([a0+np.arctan2(x,t),np.arctan2(np.sin(d0)+y*np.cos(d0),np.hypot(t,x))],axis=-1))
def planes(p):
    edges=np.roll(p,-1,axis=-2)-p
    n=edges[...,::-1]*[1,-1]
    n/=np.linalg.norm(n,axis=-1,keepdims=True)
    b=-np.sum(n*p,axis=-1,keepdims=True)
    return np.concatenate([n,b],axis=-1).reshape(-1,3)*np.where((n*(p-p.mean(axis=-2,keepdims=True))).sum(axis=-1)>0,1,-1).reshape(-1,1)
def intersect(h,center=None):
    from scipy.spatial import HalfspaceIntersection,ConvexHull
    from scipy.optimize import linprog
    if center is None or max(h[:,:2]@center+h[:,2])>=0:
        fit=linprog([0,0,-1],np.column_stack([h[:,:2],np.ones(len(h))]),-h[:,2],bounds=(None,None),method="highs")
        if fit.status==2:return None
        check(fit.success,"geometry")
        if fit.x[2]<=1e-6:return None
        center=fit.x[:2]
    pts=HalfspaceIntersection(h,center).intersections
    return pts[ConvexHull(pts).vertices]
def footprint(rr):
    p=[]
    for r in rr:
        s=r["s_region"].split()
        check(s[:2]==["POLYGON","ICRS"],"polygon")
        p.append([float(v) for v in s[2:]])
    xy=project(np.array(p).reshape(len(p),-1,2))
    if np.allclose(xy[:,0],xy[:,-1]):xy=xy[:,:-1]
    check(xy.shape[1]==4,"corners")
    return intersect(planes(xy),xy.mean(axis=(0,1)))

def coverage(epoch,band,rr):
    exp={r["exposure_id"]:midpoint(r) for r in rr}
    times=sorted(exp.values())
    dt=np.array([(x-times[0]).total_seconds() for x in times])
    return dict(epoch=epoch,band=band,visits=len(set(r["visit_id"] for r in rr)),exposures=len(times),
        start_mid_utc=times[0].isoformat(),end_mid_utc=times[-1].isoformat(),span_hr=dt[-1]/3600,
        blocks=len(set(dt//1800)),median_spacing_s=np.median(np.diff(dt)),max_spacing_s=np.max(np.diff(dt)))
def map_chips(log):
    footprint_map={}
    counts=[]
    for epoch in (1,2):
        records=rows(O/f"epoch_{epoch}.csv")
        for band in BANDS:
            rr=[r for r in records if r["optical_element"]==band]
            if not rr:continue
            counts.append(coverage(epoch,band,rr))
            fp=footprint_map[epoch,band]={}
            for chip in CHIPS:
                subset=[r for r in rr if r["detector"]==chip]
                poly=footprint(subset)
                if poly is not None:fp[chip]=poly
    table(O/"coverage.csv",counts)
    save("common_footprints.json",{f"{e}_{b}":{c:sky(p) for c,p in fp.items()} for (e,b),fp in footprint_map.items()})
    pairs=[]
    shared={}
    for band in BANDS:
        for chip,p in footprint_map.get((1,band),{}).items():
            for other,q in footprint_map.get((2,band),{}).items():
                if (p.max(0)<=q.min(0)).any() or (q.max(0)<=p.min(0)).any():continue
                pq=intersect(np.vstack([planes(p),planes(q)]))
                if pq is None:continue
                area=abs(np.sum(pq[:,0]*(np.roll(pq[:,1],-1)-np.roll(pq[:,1],1))))/7200
                pairs.append(dict(band=band,october=chip,november=other,tangent_area_arcmin2=area,
                    polygon_icrs_deg=json.dumps(sky(pq).tolist())))
                if band=="F146":
                    shared[chip,other]=pq
                    if np.linalg.norm(pq,axis=1).min()<450:print(chip,other,pq.min(0).round(),pq.max(0).round(),round(area,1))
        links=[r for r in pairs if r["band"]==band]
        print(band,[(r["visits"],r["exposures"],round(r["span_hr"],3),r["blocks"],round(r["median_spacing_s"],1),round(r["max_spacing_s"],1)) for r in counts if r["band"]==band],
            len(links),sum(x["october"]==x["november"] for x in links))
    table(O/"overlaps.csv",pairs)
    log("geometry","succeeded",pairs=len(pairs),coverage=sha(O/"coverage.csv"),overlap=sha(O/"overlaps.csv"))
    return shared

def finish(log):
    shared=map_chips(log)
    x,y=328.,236.
    p=shared["WFI06","WFI11"]
    center=np.array([x,y])
    h=planes(p)
    margin=float(min(-h[:,:2]@center-h[:,2]))
    coord=sky(center)
    width,height=768,144
    check(margin>0.5*np.hypot(width,height)*0.12+5,"patch outside stable region")
    # Compare the relative density of the same Gaia subset in two patches.
    # The existing local cone only includes POSSIBLE and VARIABLE sources.
    path=Path("outputs/m13-known-variables/catalog_footprints.csv")
    ref=[r for r in rows(path) if r["catalog"]=="gaia-dr4"]
    old=sum(r["in_patch"]=="True" for r in ref)
    coords=project([[float(r["ra_deg"]),float(r["dec_deg"])] for r in ref])
    mask=np.all(abs(coords-center)<np.array([width,height])*0.11/2,axis=1)
    inside=int(mask.sum())
    check(old>0,"comparison footprint")
    # Normalize to locally smoothed density at each center to limit small-number noise.
    ref_center=project(np.array([250.43257366853,36.52251561082]))
    n_old=int((np.linalg.norm(coords-ref_center,axis=1)<90).sum())
    n_new=int((np.linalg.norm(coords-center,axis=1)<90).sum())
    factor=n_new/n_old
    print("Density proxy",n_old,n_new,factor,945*width*height/512**2*factor,465*(width-44)*(height-44)/468**2*factor)
    # Keep all normal F146 visits in the manifest. Plan a smaller, timed Phase 1 only.
    plan=[]
    for epoch,chip in [(1,"WFI06"),(2,"WFI11")]:
        rr=[r for r in rows(O/f"epoch_{epoch}.csv") if r["detector"]==chip and r["optical_element"]=="F146"]
        check(len(rr)==[728,740][epoch-1],"counts")
        if epoch==2:continue
        for i,r in enumerate(rr):
            # Dense first 236 exposures, then one in three to retain the time baseline.
            if i<236 or (i-236)%3==2:
                plan.append({k:r[k] for k in ("visit_id","exposure_id","fileSetName","mid_utc","s_region","exposure_start_time","exposure_end_time")})
    table(O/"proposed_october.csv",plan)
    timing=coverage(1,"F146",plan)
    check(timing["blocks"]==36 and len(plan)==400,"sampling")
    # LZ4 4 MiB blocks. Recenter to stay inside a common block per layer where possible.
    # One extra SCI + DQ chunk in 10% of frames and extra ERR in 5%.
    per_frame=(4*2**20*1.005)*(1.10+1.05)+140000*1.10+150000
    patch=dict(discovery="WFI06",holdout="WFI11",band="F146",icrs_deg=coord,
        center_radius_arcmin=float(np.linalg.norm(center)/60),boundary_clearance_arcsec=margin,
        detector_rectangle_px=[width,height],nominal_plate_scale_arcsec=0.11,phase1=timing,
        estimated_sources=945*width*height/512**2*factor,estimated_ranked=465*(width-44)*(height-44)/468**2*factor,
        density_basis="Area scaling from docs/M13_KNOWN_VARIABLES.md, 945 detections and 465 ranked in a 512 square with 22 px inset. Multiply by ratio of POSSIBLE + VARIABLE Gaia DR4 counts within 90 arcsec of each center. The ratio is a density proxy only. Crowding, radius and focus differ. No completeness assumption verified.",
        gaia_proxy=dict(archive_sha256=sha(path),catalog="DR4 POSSIBLE + VARIABLE only, not a complete star count",old_90as=n_old,new_90as=n_new,reference=old,rough_east_west_rectangle=inside),
        forecast_transfer_bytes=round(len(plan)*per_frame),native_retained_bytes=len(plan)*width*height*10,
        budget="October only. Local November LZ4 proxy, SCI float32 + DQ uint32 + ERR float16. Model 1.1 SCI/DQ and 1.05 ERR chunks per exposure at 4 MiB raw each, 140 kB compressed DQ per chunk, 150 kB metadata per exposure. Check chunk boundaries first and stop before 4.5 GB received or 0.85 GB retained. No full files. Recalculate after GWCS and block layout checks.",
        caveat="This is a planning estimate, not a detection or a frozen classification. Check pixel DQ, usable blocks, drift, saturation and registration before proceeding.")
    print("Plan",coord,margin,inside,old,patch["forecast_transfer_bytes"],patch["estimated_ranked"])
    save("patch.json",patch)
    shutil.copy("scripts/run_campaign2_m13.sh",O)
    save("split.json",dict(batch=B,source=URL,query="MAST roman_wfi, detector file sets with productLevel containing 2, strictly by STScI visit_id",
        epochs={"epoch_1.csv":"CAR-912 October discovery","epoch_2.csv":"CAR-912.2 November blind confirmation"},
        timing="UTC midpoints, span last minus first, half-hour bins anchored at first midpoint per filter and epoch. BJD_TDB is for the M13 center only, recompute at each star.",
        center_icrs_deg=CENTER,geometry="Positive area of intersection of all s_region quadrilaterals on each chip in each epoch, then between epochs. Coordinates ICRS degrees, straight edges in gnomonic projection. No guarantee of usable pixels.",
        caveats="https://roman-docs.stsci.edu/roman-news-hub/roman-commissioning-datasets/high-cadence-time-series-datasets#dataset-l--m13-time-series",
        checked=28800,unique_exposures=1600,image_bytes_downloaded=0,
        files={p.name:sha(p) for p in sorted(O.iterdir()) if p.suffix in (".csv",".json") and p.name!="split.json"}))
    log("seal","succeeded",manifest=sha(O/"split.json"),epoch1=sha(O/"epoch_1.csv"),epoch2=sha(O/"epoch_2.csv"),image_bytes=0)

if __name__=="__main__":
    job=sys.argv[1]
    check(job in ("sample","mast","clock","finish"),"stage")
    check(network_disabled()==(job in ("clock","finish")),"network")
    O.mkdir(exist_ok=True)
    db=O/"progress.sqlite3"
    snap=O/(job+".py")
    shutil.copy(__file__,snap)
    with progress_run(db,"campaign2-"+job) as log:
        log("runtime","succeeded",batch=B,image=os.environ["IMAGE"],cpu=1.5,memory_gib=2,offline=network_disabled(),code=sha(snap))
        globals()[job](log)
        log("end","succeeded",batch=B,peak_mib=resource.getrusage(resource.RUSAGE_SELF).ru_maxrss/1024)
    require_checkpointed_sqlite(db)
    with closing(sqlite3.connect(db.resolve().as_uri()+"?immutable=1",uri=True)) as c:
        check(c.execute("pragma integrity_check").fetchall()==[("ok",)] and not c.execute("pragma foreign_key_check").fetchall(),"ledger")
    write_sha256sums(O)

