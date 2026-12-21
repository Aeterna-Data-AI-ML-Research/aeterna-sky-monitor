"""Sensitivity analyses for the sealed Sprint 4 control benchmark."""
import csv
import sqlite3
from contextlib import closing
import resource

from scipy.stats import beta
import numpy as np

from roman_lmc_sprint4 import (OUT, DB, BATCH, MICRO, KNOWN, verify, check, save, table, dataset,
                               long_field, screening, evaluate, progress_run, file_sha256,
                               require_checkpointed_sqlite, write_sha256sums)


def pairs():
    curves = {}
    with (MICRO/"microstamp_lightcurves.csv").open() as f:
        for r in csv.DictReader(f):
            if r["usable"]=="True":
                curves.setdefault(r["patch"]+"-"+r["source"],{})[r["visit"]]=float(r["fractional_flux"])
    items = []
    for i,a in enumerate(sorted(curves)):
        for b in sorted(curves)[:i]:
            common = sorted(curves[a].keys() & curves[b].keys())
            u,v = [np.array([curves[s][k] for k in common]) for s in (a,b)]
            items.append(dict(first=a,second=b,n=len(common),correlation=np.corrcoef(u,v)[0,1]))
    table("micro_pairs.csv",items)


def main():
    OUT.mkdir()
    with progress_run(DB,"sprint4-sensitivity") as log:
        verify()
        log("inputs","succeeded",batch=BATCH,sha256=file_sha256(OUT/"inputs.json"))
        stars,_ = long_field()
        controls = []
        for x in stars:
            flags = screening(x)
            if flags and flags["quiet"] and x["sep"]>5 and x["near"]>1 and x["external"]>5:
                controls.append(x)
        targets = [x for x in dataset(KNOWN/"blind_stage_b") if int(x["uid"][-2:])<=12]
        results = []
        for name,group in (("all_quiet",controls),("trimmed_known",targets)):
            rows = [evaluate(x,name,True)[0] for x in group]
            results.extend(rows)
            totals = {k:sum(r[k] for r in rows) for k in ("period_pass","dip_pass","variability_only","any_proposed","any_pass")}
            totals["upper95"] = beta.ppf(.95,totals["any_pass"]+1,len(rows)-totals["any_pass"])
            log(name,"succeeded",batch=BATCH,n=len(rows),**totals)
            print(name,len(rows),totals,flush=True)
        pairs()
        table("sensitivity.csv",results)
        log("results","succeeded",batch=BATCH,peak_mib=resource.getrusage(resource.RUSAGE_SELF).ru_maxrss/1024,
            pairs=file_sha256(OUT/"micro_pairs.csv"),scores=file_sha256(OUT/"sensitivity.csv"))
    with closing(sqlite3.connect(DB)) as db:
        check(db.execute("pragma integrity_check").fetchall()==[("ok",)] and
              not db.execute("pragma foreign_key_check").fetchall(),"SQLite integrity")
    require_checkpointed_sqlite(DB)
    write_sha256sums(OUT)


if __name__=="__main__":
    main()

