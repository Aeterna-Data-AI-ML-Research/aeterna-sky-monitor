#!/usr/bin/env bash
# Replay a frozen discovery roster. Export a new archive, then index its final receipts.
set -euo pipefail
cd "$(dirname "$0")/.."
run=$1
export COPYFILE_DISABLE=1 PYTHONDONTWRITEBYTECODE=1
science=sha256:9665fba5e966ddf97c20b23ab5e60f09f3c680f648aabf1b05d49bc8ec462d0c
validator=sha256:d327e7b62587288070c83efebf73cd8ef13f8d278062942255c8d67d0914ce2c
limits=(--rm --pull=never --init --read-only --network none --cpus 1.5 --memory 2g --memory-swap 2g
        --tmpfs /work:rw,exec,size=256m -w /work -e TMPDIR=/work -e HOME=/work -e PYTHONDONTWRITEBYTECODE=1
        -e ROMAN_NETWORK_DISABLED=1 -e OMP_NUM_THREADS=1 -e OPENBLAS_NUM_THREADS=1 -e MKL_NUM_THREADS=1
        -e NUMEXPR_NUM_THREADS=1 -e PYTHONHASHSEED=20261213 -e PYTHONPATH=/work/src:/work --entrypoint sh)
sources=(src/{progress,roman_lmc_receipts,roman_lmc_open_leads_verify,roman_verification,roman_verification_timing,roman_block_null}.py
         docs/protocols/gate_schema.json)
# Both pinned images use CPython 3.12. Stream the pinned schema dependencies into
# the science container without installing packages or mounting a writable host tree.
dependencies() {
    docker run "${limits[@]}" "$validator" -ec '
        cd /usr/local/lib/python3.12/site-packages
        tar -cf - attr attrs* jsonschema* referencing* rpds* typing_extensions*'
}
if [[ $run == test ]]; then
    { dependencies && tar --format=ustar -cf - "${sources[@]}" tests/{test_open_leads_screen,test_roman_verification}.py; } |
        docker run -i "${limits[@]}" "$science" -ec '
            tar --ignore-zeros -xf -
            cd tests
            python -m unittest test_open_leads_screen test_roman_verification'
    exit
fi
[[ "$run" =~ ^[a-zA-Z0-9][a-zA-Z0-9_-]*$ && -f "$2" ]] || { echo "Expected NEW_BATCH_ID leads.json" >&2; exit 1; }
base="$PWD/tmp/roman-verification"
archive="$PWD/outputs/roman-verification/$run"
ledger="$PWD/tmp/roman-lmc-discovery/progress.sqlite3"
[[ -f "$ledger" && ! -e "$archive" && ! -e "$base/$run" ]] || { echo "Check ledger or choose a fresh ID" >&2; exit 1; }
mkdir -p "$base" outputs/roman-verification
stage="$base/.incoming-$run"
mkdir "$stage" "$stage/result"
cp "$2" "$stage/roster.json"
PYTHONPATH=src python3 - "$stage/roster.json" "$run" > "$stage/files" <<'PY'
import sys
from pathlib import Path
from roman_lmc_receipts import identify, load_json
catalog = identify(load_json(Path(sys.argv[1])), sys.argv[2])
root = Path("outputs/roman-lmc-discovery")
print(root / "SHA256SUMS")
print(root / "candidate_vetting.json")
for lead in catalog["leads"]:
    name = f"{lead['patch']}_{lead['source']}"
    print(root / f"candidate_light_curves/{name}.csv")
    print(root / f"candidate_native_stamps/{name}.npz")
PY
{ dependencies && tar --format=ustar -cf - -T "$stage/files" "${sources[@]}" && tar --format=ustar -cf - -C "$stage" roster.json; } |
    docker run -i "${limits[@]}" -e ROMAN_VALIDATOR_DIGEST="$science" -e ROMAN_SCIENCE_IMAGE="$science" \
      -e ROMAN_SCHEMA_DEPENDENCY_IMAGE="$validator" -e LEADS_JSON=/work/roster.json \
      -e ROMAN_DISCOVERY_ROOT=/work/outputs/roman-lmc-discovery -e ROMAN_OPEN_LEADS_OUT=/work/result \
      -e ROMAN_ARCHIVE="$archive" -e ROMAN_LEDGER="$ledger" "$science" -ec '
        tar --ignore-zeros -xf -
        python src/roman_lmc_open_leads_verify.py >&2
        cd result
        sha256sum --check --quiet SHA256SUMS
        tar -cf - .' | tar -xf - -C "$stage/result"
(cd "$stage/result" && shasum -a 256 --check --quiet SHA256SUMS)
mv "$stage/result" "$archive"
python3 src/roman_lmc_receipts.py "$archive" "$ledger" docs/protocols/gate_schema.json
cp "$archive"/{leads.json,screening.json,producer_summary.json} "$stage/"
# The dashboard mirror sits outside the sealed per-candidate tree.
sed "s|](|](../../../outputs/roman-verification/$run/|g" "$archive/report.md" > "$stage/report.md"
mv "$stage" "$base/$run"
printf 'Verified %s\n' "$archive"
