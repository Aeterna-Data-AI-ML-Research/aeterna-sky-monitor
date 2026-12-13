#!/usr/bin/env bash
set -euo pipefail
cd "$(dirname "$0")/.."

run="${1:?Supply a UTC run ID}"
[[ "$run" =~ ^[0-9]{8}T[0-9]{6}Z$ ]]
storage="${ROMAN_17DET_STORAGE_ROOT:-/Volumes/RomanSweep}"
work="$storage/work/20261211T134603Z"
sweep="$storage/archives/20261211T134603Z"
vetting="$storage/archives/detector-vetting/20261211T231125Z"
replay="$storage/archives/photometry-replay/20261211T230106Z"
output="$storage/archives/research-readiness/$run"
[[ -f "$storage/.roman-17det-storage" && -f "$work/progress.sqlite3" && -f "$sweep/RUN_SHA256SUMS" ]]
mkdir "$work/.stage-lock"
trap 'rmdir "$work/.stage-lock"' EXIT
mkdir -p "$(dirname "$output")"
mkdir "$output"

docker run --rm --init --read-only --network none --cpus 1.5 --memory 2g --memory-swap 2g \
  --name "roman-research-readiness-$run" \
  -e OMP_NUM_THREADS=1 -e MKL_NUM_THREADS=1 -e OPENBLAS_NUM_THREADS=1 \
  -e PYTHONDONTWRITEBYTECODE=1 -e PYTHONUNBUFFERED=1 -e TMPDIR=/output \
  --mount "type=bind,src=$PWD/src,dst=/app/src,readonly" \
  --mount "type=bind,src=$sweep,dst=/sweep,readonly" \
  --mount "type=bind,src=$vetting,dst=/vetting,readonly" \
  --mount "type=bind,src=$replay,dst=/replay,readonly" \
  --mount "type=bind,src=$work,dst=/night" \
  --mount "type=bind,src=$output,dst=/output" \
  --mount "type=bind,src=$PWD/outputs/roman-lmc-holdout/20261211T044638Z,dst=/original,readonly" \
  --mount "type=bind,src=$PWD/outputs/roman-independent-transits/metadata,dst=/metadata,readonly" \
  --mount "type=bind,src=$PWD/data/kepler-ngc6811/roman_siaf.xml,dst=/siaf.xml,readonly" \
  --entrypoint python sha256:9665fba5e966ddf97c20b23ab5e60f09f3c680f648aabf1b05d49bc8ec462d0c \
  /app/src/roman_lmc_research_readiness.py
