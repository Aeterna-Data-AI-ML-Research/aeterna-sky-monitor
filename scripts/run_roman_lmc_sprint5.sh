#!/usr/bin/env bash
# Recreate the benchmark from local Sprint 3/4 inputs and verified native frames.
set -euo pipefail
cd "$(dirname "$0")/.."
export COPYFILE_DISABLE=1
batch=$(date -u +%Y%m%dT%H%M%SZ-sprint5)
s="tmp/roman-verification/$batch-inputs"
mkdir -p tmp/roman-verification
mkdir "$s"
image=sha256:9665fba5e966ddf97c20b23ab5e60f09f3c680f648aabf1b05d49bc8ec462d0c
echo "$batch"
case ${1:-} in
--reuse)
    # Use only staging archives from the original offline run. The Python stages
    # still verify every science input and compare the entire contrast selection.
    ln -s ../sprint4/data.tar "$s/data.tar"
    ln -s ../sprint3-inputs/modules.tar "$s/modules.tar"
    ;;
"")
python3 -B - "$s" <<'PY'
from pathlib import Path
import sys,tarfile
s=Path(sys.argv[1])
o=Path('outputs')
archives={'roman-lmc-class-search/20261213T174013Z':['canonical.npz','ingest.json','star_provenance.csv'],
'roman-known-objects-validation/20261213T205947Z/phase_a':['blind_stage_b/canonical.npz','blind_stage_b/ingest.json','ground_truth_sealed.json'],
'roman-lmc-discovery/repeat-audit':['microstamp_lightcurves.csv'],
'roman-verification/20261218T100145Z-sprint3':['cases.csv','inputs.json','window_test.csv'],
'roman-lmc-discovery':['catalogs/ogle_iii_lpv_ident.dat']}
with tarfile.open(s/'data.tar','w') as t:
    for root,files in archives.items():
        for name in files+['SHA256SUMS']:
            t.add(o/root/name)
    for f in sorted(Path('data/ogle-lmc').glob('*-ident.dat')):
        t.add(f)
PY
python3 -B - <<'PY' > "$s/modules"
from pathlib import Path
import ast
files=set()
def walk(n):
 p=Path("src/"+n+".py")
 if not p.exists() or n in files:return
 files.add(n)
 for a in ast.parse(p.read_text()).body:
  if isinstance(a,ast.ImportFrom):walk(a.module)
  if isinstance(a,ast.Import):
   for v in a.names:walk(v.name)
walk("roman_lmc_discovery_search")
for f in sorted(files):print("src/"+f+".py")
PY
tar --format=ustar -cf "$s/modules.tar" -T "$s/modules"
    ;;
*) echo "Usage: $0 [--reuse]" >&2; exit 2 ;;
esac
offline() {
    docker run --rm --pull=never -i --init --read-only --network none --cpus 1.5 --memory 2g --memory-swap 2g \
        --tmpfs /work:rw,size=900m -w /work -e TMPDIR=/work -e HOME=/work -e ROMAN_NETWORK_DISABLED=1 \
        -e OMP_NUM_THREADS=1 -e MKL_NUM_THREADS=1 -e NUMEXPR_NUM_THREADS=1 -e OPENBLAS_NUM_THREADS=1 \
        -e PYTHONHASHSEED=20261213 -e PYTHONDONTWRITEBYTECODE=1 -e PYTHONPATH=/work/src -e ROMAN_CLASS_VOLUME=1 \
        --entrypoint sh -e BATCH="$batch" -e IMAGE="$image" "$image" -ec "$1"
}

base_inputs() {
    cat "$s/data.tar" "$s/modules.tar" &&
        tar --format=ustar -cf - src/{roman_lmc_class_scoring,roman_lmc_class_a2,roman_lmc_sprint4,roman_lmc_sprint5,roman_lmc_offline_differences}.py \
            outputs/roman-verification/20261218T102319Z-sprint4/{scores.csv,controls.csv,diagnostics.json,SHA256SUMS} \
            outputs/roman-lmc-discovery/catalogs/rrlyr_RRab.dat \
            outputs/roman-lmc-followup/20261211T052729Z/{targeted_catalogs/ogle_rrd_rows.json,SHA256SUMS}
}

base_inputs | offline 'tar --ignore-zeros -xf -
python -u - <<"PY" >&2
from roman_lmc_sprint5 import *
OUT.mkdir()
with progress_run(DB,"sprint5-periods") as log:
    verify()
    plan()
    log("preflight","succeeded",batch=BATCH,inputs=file_sha256(OUT/"inputs.json"),groups=file_sha256(OUT/"groups.json"),network="none",threads=1,cpus=1.5,memory_gib=2)
    save("period_summary.json",periods(log))
    log("resources","succeeded",batch=BATCH,peak_mib=resource.getrusage(resource.RUSAGE_SELF).ru_maxrss/1024)
PY
tar -cf - result' > "$s/periods.tar"
tar -xOf "$s/periods.tar" result/groups.json > "$s/groups.json"
if [[ ${1:-} == --reuse ]]; then
    ln -s ../sprint5/pixels.tar "$s/pixels.tar"
else
python3 -B - "$s" <<'PY'
from pathlib import Path
import json,tarfile,sys
s=Path(sys.argv[1])
groups=json.loads((s/"groups.json").read_text())
def visits(names):
    return sorted({v for g in groups.values() if g["source"] in names for v in g["high"]+g["low"]})
work=Path("tmp/roman-lmc-discovery")
cad=Path("data/roman-lmc-cadence")
files=[s/"groups.json",cad/"manifest.json"]
manifest=json.loads((cad/"manifest.json").read_text())
mapping={r["visit"]:r["product"] for r in manifest["verified"] if r["detector"]=="WFI01"}
files.extend(cad/mapping[v] for v in visits(["264"]))
for v in visits(["4732","2986"]):
    files.append(work/"repeat-audit/micro-stamps"/(v+".npz"))
for v in visits(["4732","2986","171961"]):
    files.append(work/"repeat-audit/micro-headers"/(v+".asdf"))
for v in visits(["171961"]):
    files.append(Path("tmp/roman-lmc-holdout/20261211T044638Z/micro-stamps")/(v+".npz"))
for patch in ["wfi09-development","wfi09-fresh","wfi01-cadence"]:
    files.extend([work/(patch+"_pixels.npz"),Path("outputs/roman-lmc-discovery")/(patch+"_extraction.json")])
for p,names in [("roman-lmc-holdout/20261211T044638Z",["SHA256SUMS","holdout_acquisition.json","holdout_freeze.json"]),
                ("roman-lmc-class-search/20261213T184714Z",["SHA256SUMS","wfi01-cadence_psf_support.npz"]),
                ("roman-lmc-discovery/repeat-audit",["repeat-micro-acquire_report.json"])]:
    files.extend(Path("outputs")/p/n for n in names)
print(len(files),"files",flush=True)
with tarfile.open(s/"pixels.tar","w") as t:
    for i,path in enumerate(files):
        t.add(path,arcname='tmp/roman-verification/sprint5/groups.json' if i==0 else str(path))
        if i%60==0:print(i,path,flush=True)
print((s/"pixels.tar").stat().st_size)
PY

fi
{ cat "$s/periods.tar" "$s/pixels.tar" && base_inputs &&
    tar --format=ustar -cf - src/roman_lmc_sprint5_pixels.py; } | offline 'tar --ignore-zeros -xf -
python -u src/roman_lmc_sprint5_pixels.py >&2
cd result; sha256sum -c --quiet SHA256SUMS; tar -cf - .' > "$s/$batch.tar"
stage="tmp/roman-verification/.$batch.incoming"
mkdir "$stage"
tar -xf "$s/$batch.tar" -C "$stage"
(cd "$stage" && shasum -a 256 --check --quiet SHA256SUMS && [[ $(sqlite3 -readonly progress.sqlite3 'pragma integrity_check; pragma foreign_key_check;') == ok ]] && sqlite3 -readonly progress.sqlite3 'select job,status from runs;')
test ! -e outputs/roman-verification/"$batch"
mv "$stage" outputs/roman-verification/"$batch"
echo "Verified $batch"
