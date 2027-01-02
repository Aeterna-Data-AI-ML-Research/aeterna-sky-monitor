#!/usr/bin/env bash
# Dashboard launcher for the documented stellar-search stages.
set -euo pipefail
cd "$(dirname "$0")/.."
storage="${ROMAN_17DET_STORAGE_ROOT:-/Volumes/RomanSweep}"
[[ -f "$storage/.roman-17det-storage" && -f "$storage/work/20261211T134603Z/progress.sqlite3" ]] \
  || { echo "Stellar search needs the RomanSweep archive" >&2; exit 1; }
run=$(date -u +%Y%m%dT%H%M%SZ)
for stage in catalog search followup-catalog followup archived-events; do
  echo "stage $stage"
  bash scripts/run_roman_lmc_stellar_search.sh "$stage" "$run"
done
echo "$storage/archives/stellar-search/$run"
