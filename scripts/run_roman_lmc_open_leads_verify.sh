#!/usr/bin/env bash
# Offline local screening of open LMC discovery leads. No science downloads.
set -euo pipefail
cd "$(dirname "$0")/.."
run=${1:?Supply a fresh run ID}
leads=${2:?Path to leads.json}
[[ "$run" =~ ^[a-zA-Z0-9][a-zA-Z0-9_-]*$ ]]
leads=$(cd "$(dirname "$leads")" && pwd -P)/$(basename "$leads")
[[ -f "$leads" ]]
export COPYFILE_DISABLE=1
science=sha256:9665fba5e966ddf97c20b23ab5e60f09f3c680f648aabf1b05d49bc8ec462d0c
producer="$PWD/tmp/roman-verification/${run}-producer"
batch="$PWD/tmp/roman-verification/$run"
mkdir "$producer"
mkdir "$batch"
docker run --rm --init --read-only --network none --cpus 1.5 --memory 2g --memory-swap 2g \
  --tmpfs /work:size=160m -e TMPDIR=/work -e PYTHONDONTWRITEBYTECODE=1 -e PYTHONUNBUFFERED=1 \
  -e OMP_NUM_THREADS=1 -e OPENBLAS_NUM_THREADS=1 -e MKL_NUM_THREADS=1 \
  -e PYTHONPATH=/repo/src -e ROMAN_NETWORK_DISABLED=1 \
  -e LEADS_JSON=/leads/leads.json -e ROMAN_DISCOVERY_ROOT=/discovery \
  -e ROMAN_OPEN_LEADS_OUT=/work/results -e ROMAN_SCIENCE_IMAGE="$science" \
  --mount "type=bind,src=$PWD,dst=/repo,readonly" \
  --mount "type=bind,src=$PWD/tmp/roman-lmc-discovery,dst=/discovery,readonly" \
  --mount "type=bind,src=$(dirname "$leads"),dst=/leads,readonly" \
  --entrypoint sh "$science" -c '
    python /repo/src/roman_lmc_open_leads_verify.py >&2
    tar -C /work/results -cf - .
  ' | COPYFILE_DISABLE=1 tar -xf - -C "$producer"

python3 - <<PY
import json, shutil, sys
from pathlib import Path
sys.path.insert(0, "src")
from roman_lmc_open_leads_verify import merge_ledger
src = Path("$leads")
catalog = json.loads(src.read_text())
batch = Path("$batch")
producer = Path("$producer")
ids = [lead["candidate_id"] for lead in catalog["leads"]]
out = []
for lead in catalog["leads"]:
    row = dict(lead)
    row["run_id"] = f"$run-{lead['candidate_id']}"
    out.append(row)
(batch / "leads.json").write_text(json.dumps(dict(catalog, leads=out), indent=2) + "\n")
shutil.copy(producer / "screening.json", batch / "screening.json")
merge_ledger(producer / "progress.sqlite3", Path("tmp/roman-lmc-discovery/progress.sqlite3"), ids)
print(batch / "screening.json")
PY

python3 scripts/generate_protocol_batch_report.py "tmp/roman-verification/$run"
printf 'Producer %s\n' "$producer"
