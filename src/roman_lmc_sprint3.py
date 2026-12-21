"""Replay the archived short-window scanner, separately from the long-series finder."""
import csv
import json
import os
from pathlib import Path
import resource
import sqlite3
from collections import Counter
from contextlib import closing
import numpy as np
from astropy.coordinates import SkyCoord
from astropy.table import Table
from scipy.stats import beta
from scipy.optimize import linear_sum_assignment
from catalog_match import parse_catalog
import roman_lmc_discovery_search as scan
from progress import file_sha256, network_disabled, parse_sha256sums, progress_run

D = Path("outputs/roman-lmc-discovery")
V = Path("outputs/roman-verification")
S1 = V/"20261218T092605Z-sprint1"
S2 = V/"20261218T095308Z-sprint2"
K = Path("outputs/roman-known-objects-validation/20261213T205947Z/phase_a")
patches = ["wfi09-development","wfi09-holdout","wfi09-fresh"]
O = Path("result")
DB = O/"progress.sqlite3"
SEED = 20261213
batch = os.environ["BATCH"]
verified = {}


def require(ok, message):
    if not ok:
        raise ValueError(message)


def load(f):
    return json.loads(f.read_text())


def save(f, obj):
    f.write_text(json.dumps(obj, indent=2, sort_keys=True, allow_nan=False,
                            default=lambda x: x.tolist())+"\n")


def write_csv(f, rows):
    with f.open("w", newline="") as out:
        w = csv.DictWriter(out, fieldnames=list(rows[0]))
        w.writeheader()
        w.writerows(rows)


def verify(f, expected):
    require(file_sha256(f)==expected, f"Hash mismatch: {f}")
    verified[str(f)] = expected


def preflight():
    require(network_disabled(),"Offline only")
    for root in [D,S1,S2,K]:
        manifest = parse_sha256sums((root/"SHA256SUMS").read_text())
        for path in root.rglob("*"):
            if path.is_file() and path.name!="SHA256SUMS":
                verify(path,manifest[str(path.relative_to(root))])
    verify(Path(scan.__file__),load(D/"m_discovery_search.json")["analysis_source_sha256"])
    for p in patches:
        verify(Path("tmp/roman-lmc-discovery")/(p+"_pixels.npz"),load(D/(p+"_extraction.json"))["checkpoint_sha256"])
    for s in [S1,S2]:
        for row in load(s/"producer_summary.json"):
            k=row["candidate_id"]
            f=s/k/"verification/gate_receipt.json"
            verify(f,row["receipt_sha256"])
            receipt=load(f)
            require(receipt["candidate_id"]==k and receipt["run_id"]==row["run_id"]==s.name+"-"+k,k)
            require(receipt["stage_7_decision"]["tier"]==row["tier"],k)
    save(O/"inputs.json", dict(verified=verified, local_ogle_ident_sha256={str(f):file_sha256(f) for f in Path("data/ogle-lmc").glob("*-ident.dat")},code_sha256=file_sha256(Path(__file__)),batch=batch,seed=SEED,image=os.environ["IMAGE"]))


def archive(p):
    with np.load(Path("tmp/roman-lmc-discovery")/(p+"_pixels.npz")) as a:
        return {k:a[k] for k in ("time","flux","error","eligible","role","reserved","trials","sky","bins","brightness","snr","ratio","saturated","centers","flags","factor","visit")}


def replay(record):
    with (D/"all_source_scores.csv").open() as f:
        originals={(row["patch"],int(row["source"])):row for row in csv.DictReader(f)}
    for p in patches:
        a=archive(p)
        ids=np.flatnonzero(a["eligible"]).tolist()
        require(set(ids)=={k for field,k in originals if field==p},p)
        raw={}
        for i in ids:
            m=scan.measures(a["time"],a["flux"][:,i],a["error"][:,i])
            if m is not None:
                raw[i]=m
        groups=scan.calibrate(raw,a)
        scored=[]
        for i in ids:
            row=originals[p,i]
            if i not in raw:
                require(row["status"]=="insufficient_searchable_visits",row)
                continue
            m=raw[i]
            group=groups[int(a["ratio"][i]>.25),a["bins"][i]]
            z=scan.standardized(m,group)
            if m["event"]["statistic"]<5:
                z[2]=min(0.,z[2])
            winner=scan.SCORES[int(np.argmax(z))]
            alert=bool(z.max()>=group[2])
            require(winner==row["detector"] and alert==(row["alert"]=="True") and
                    np.isclose(float(row["score"]),z.max(),rtol=0,atol=1e-6) and
                    np.isclose(float(row["threshold"]),group[2],rtol=0,atol=1e-6), (row,z))
            require((not row["period_hours"] and m["period_hours"] is None) or
                    np.isclose(float(row["period_hours"]),m["period_hours"],atol=1e-8,rtol=0),row)
            repeat=scan.periodic_repeat(a["time"],a["flux"][:,i],a["error"][:,i],m)
            scored.append(dict(source=i,winner=winner,alert=alert,score=float(z.max()),threshold=group[2],
                               z=z,period=m["period_hours"],power=m["ls_power"],baseline=m["phased_baseline_hours"],
                               n=m["measurements"],repeat=repeat,white=m["white_scatter"],noise=m["median_fractional_formal_noise"]))
        alerts=sorted([x for x in scored if x["alert"]],key=lambda x:-x["score"])
        queue=[r["source"] for r in load(D/"candidate_queue.json") if r["patch"]==p]
        require(queue==[r["source"] for r in alerts[:scan.CANDIDATES_PER_PATCH]],"Queue drift "+p)
        for rank,x in enumerate(alerts,1):
            x["rank"]=rank
        f=O/(p+".json")
        save(f,scored)
        print(p,len(ids),len(scored),len(alerts),len(queue),flush=True)
        record("replay","succeeded",patch=p,eligible=len(ids),scored=len(scored),alerts=len(alerts),
               queued=len(queue),sha256=file_sha256(f),batch=batch)


def main():
    require(os.environ.get("STEP")=="scan","STEP=scan required")
    O.mkdir()
    with progress_run(DB,"sprint3-scan") as log:
        preflight()
        log("preflight","succeeded",batch=batch,sha256=file_sha256(O/"inputs.json"),cpu=1.5,ram_gib=2,threads=1,network="none")
        replay(log)
        log("memory","succeeded",peak_mib=resource.getrusage(resource.RUSAGE_SELF).ru_maxrss/1024)


if __name__=="__main__":
    main()

