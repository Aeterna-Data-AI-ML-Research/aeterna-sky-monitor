#!/usr/bin/env bash
# Offline Stages 0–6 for open LMC discovery leads. No science downloads.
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
mkdir "$producer"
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
import json
from pathlib import Path
src = Path("$leads")
catalog = json.loads(src.read_text())
batch = Path("$PWD/tmp/roman-verification/$run")
batch.mkdir()
out_leads = []
for lead in catalog["leads"]:
    name = lead["candidate_id"]
    run_id = f"$run-{name}"
    row = dict(lead)
    row["run_id"] = run_id
    out_leads.append(row)
json.dump(dict(catalog, leads=out_leads), (batch / "leads.json").open("w"), indent=2)
(batch / "leads.json").write_text(json.dumps(dict(catalog, leads=out_leads), indent=2) + "\n")
print(batch / "leads.json")
PY

while IFS= read -r name; do
  bash scripts/run_roman_verification.sh "$producer/$name/input" "$run-$name"
done < <(python3 -c 'import json,sys; print("\n".join(r["candidate_id"] for r in json.load(open(sys.argv[1]))["leads"]))' "$leads")

python3 scripts/generate_protocol_batch_report.py "tmp/roman-verification/$run"
printf 'Producer %s\n' "$producer"
