#!/usr/bin/env bash
set -euo pipefail
cd "$(dirname "$0")/.."

run="${1:?Supply a UTC run ID}"
stage="${2:-search}"
[[ "$stage" == search || "$stage" == diagnose ]]
[[ "$run" =~ ^[0-9]{8}T[0-9]{6}Z$ ]]
storage="${ROMAN_17DET_STORAGE_ROOT:-/Volumes/RomanSweep}"
shared="$storage/work/20261211T134603Z"
timing="$storage/archives/source-820-independent/20261212T030500Z"
stellar="$storage/archives/stellar-search/20261212T020952Z"
output="$storage/archives/source-820-modes/$run"
[[ -f "$storage/.roman-17det-storage" && -f "$shared/progress.sqlite3" && -f "$timing/SHA256SUMS" && -f "$stellar/SHA256SUMS" ]]
mkdir "$shared/.stage-lock"
trap 'rmdir "$shared/.stage-lock"' EXIT
mkdir -p "$output"

docker run --rm --init --read-only --network none --cpus 1.5 --memory 2g --memory-swap 2g \
  --name "roman-source-820-modes-$run-$stage" \
  -e OMP_NUM_THREADS=1 -e MKL_NUM_THREADS=1 -e OPENBLAS_NUM_THREADS=1 \
  -e TMPDIR=/output -e XDG_CACHE_HOME=/output/.cache -e PYTHONDONTWRITEBYTECODE=1 -e PYTHONUNBUFFERED=1 \
  --mount "type=bind,src=$PWD/src,dst=/app/src,readonly" \
  --mount "type=bind,src=$timing,dst=/timing,readonly" \
  --mount "type=bind,src=$stellar,dst=/stellar,readonly" \
  --mount "type=bind,src=$shared,dst=/shared" \
  --mount "type=bind,src=$output,dst=/output" \
  --entrypoint python sha256:9665fba5e966ddf97c20b23ab5e60f09f3c680f648aabf1b05d49bc8ec462d0c \
  /app/src/roman_lmc_source_820_modes.py "$stage"
