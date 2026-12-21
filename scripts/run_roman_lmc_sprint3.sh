#!/usr/bin/env bash
# Replay exactly the three WFI09 search checkpoints, then measure controls and audit.
set -euo pipefail
cd "$(dirname "$0")/.."
export COPYFILE_DISABLE=1
batch=$(date -u +%Y%m%dT%H%M%SZ-sprint3)
s="tmp/roman-verification/$batch-inputs"
mkdir -p tmp/roman-verification
mkdir "$s"
echo "$batch"
image=sha256:9665fba5e966ddf97c20b23ab5e60f09f3c680f648aabf1b05d49bc8ec462d0c
offline_science() {
    local step=$1 scratch=$2
    shift 2
    docker run --rm -i --pull=never --init --read-only --network none --cpus 1.5 --memory 2g --memory-swap 2g \
        --tmpfs /work:rw,size=$scratch -e TMPDIR=/work -e HOME=/work -e ROMAN_NETWORK_DISABLED=1 -e OMP_NUM_THREADS=1 -e OPENBLAS_NUM_THREADS=1 -e MKL_NUM_THREADS=1 \
        -e PYTHONPATH=/work/src:/work/web/discovery-browser:/work -e PYTHONDONTWRITEBYTECODE=1 -w /work -e NUMEXPR_NUM_THREADS=1 -e PYTHONHASHSEED=20261213 --entrypoint sh \
        -e STEP="$step" -e BATCH="$batch" -e IMAGE="$image" "$@" "$image" -ec 'tar --ignore-zeros -xf -
        case "$STEP" in
            scan) python -u src/roman_lmc_sprint3.py >&2 ;;
            quiet) python -u src/roman_lmc_sprint3_quiet.py >&2 ;;
            audit)
                python -u src/roman_lmc_sprint3_audit.py >&2
                cd result
                sha256sum -c --quiet SHA256SUMS
                tar -cf - .
                exit ;;
            *) exit 2 ;;
        esac
        tar -cf - result'
}

d=outputs/roman-lmc-discovery
b=outputs/roman-known-objects-validation/20261213T205947Z/phase_a
v=outputs/roman-verification
printf '%s\n' "$d"/{SHA256SUMS,all_source_scores.csv,candidate_vetting.json,candidate_queue.json,m_discovery_search.json,discovery_period_systematics.json,wfi09-*_extraction.json,catalogs/*dat,catalogs/wfi09-*} data/ogle-lmc/*-ident.dat tmp/roman-lmc-discovery/wfi09-*_pixels.npz "$v"/20261218T{092605Z-sprint1,095308Z-sprint2}/{SHA256SUMS,leads.json,producer_summary.json,wfi*/verification/gate_receipt.json} "$v"/20261218T095308Z-sprint2/wfi*/measurements.json "$b"/{SHA256SUMS,ground_truth_sealed.json,blind_stage_b/{ingest.json,canonical.npz}} > "$s/inputs"
python3 -B - "$s" <<'PY'
from pathlib import Path
import sys,tarfile
s=Path(sys.argv[1])
with tarfile.open(s/"clean.tar","w") as t:
    for name in (s/"inputs").read_text().splitlines():
        t.add(name)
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
{ cat "$s/modules.tar" "$s/clean.tar" && tar --format=ustar -cf - src/roman_lmc_sprint3.py; } |
    offline_science scan 660m > "$s/$batch.scan.tar"
{ cat "$s/modules.tar" "$s/clean.tar" "$s/$batch.scan.tar" &&
    tar --format=ustar -cf - src/roman_lmc_sprint3{,_quiet}.py outputs/roman-wfi09-blind45/20261214T110711Z/{manifest.json,SHA256SUMS}; } |
    offline_science quiet 740m -v "$PWD/data:/data:ro" > "$s/$batch.quiet.tar"
{ cat "$s/modules.tar" "$s/clean.tar" "$s/$batch.quiet.tar" &&
    tar --format=ustar -cf - src/roman_lmc_sprint3{,_audit}.py; } |
    offline_science audit 740m > "$s/$batch.audit.tar"
stage="tmp/roman-verification/.$batch.incoming"
mkdir "$stage"
COPYFILE_DISABLE=1 tar -xf "$s/$batch.audit.tar" -C "$stage"
(cd "$stage" && shasum -a 256 --check --quiet SHA256SUMS && [[ $(sqlite3 -readonly progress.sqlite3 'pragma integrity_check; pragma foreign_key_check;') == ok ]] && sqlite3 -readonly progress.sqlite3 'select job,status from runs;')
test ! -e outputs/roman-verification/"$batch"
mv "$stage" outputs/roman-verification/"$batch"
echo "Verified outputs/roman-verification/$batch"
