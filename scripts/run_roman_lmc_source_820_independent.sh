#!/usr/bin/env bash
set -euo pipefail
cd "$(dirname "$0")/.."

stage="${1:?Supply coverage, acquire, or measure}"
run="${2:?Supply a UTC run ID}"
[[ "$run" =~ ^[0-9]{8}T[0-9]{6}Z$ ]]
case "$stage" in
  coverage|acquire) network=bridge; scratch=/night; work_mode='' ;;
  measure) network=none; scratch=/output; work_mode=',readonly' ;;
  *) exit 2 ;;
esac
storage="${ROMAN_17DET_STORAGE_ROOT:-/Volumes/RomanSweep}"
shared="$storage/work/20261211T134603Z"
baseline="$storage/archives/20261211T134603Z"
source820="$storage/archives/source-820/20261212T023721Z"
work="$storage/work/source-820-independent/$run"
output="$storage/archives/source-820-independent/$run"
[[ -f "$storage/.roman-17det-storage" && -f "$shared/progress.sqlite3" && -f "$source820/SHA256SUMS" ]]
mkdir "$shared/.stage-lock"
trap 'rmdir "$shared/.stage-lock"' EXIT
mkdir -p "$work" "$output"

docker run --rm --init --read-only --network "$network" --cpus 1.5 --memory 2g --memory-swap 2g \
  --name "roman-source-820-independent-$run-$stage" \
  -e OMP_NUM_THREADS=1 -e MKL_NUM_THREADS=1 -e OPENBLAS_NUM_THREADS=1 \
  -e "TMPDIR=$scratch" -e "XDG_CACHE_HOME=$scratch/.cache" -e PYTHONDONTWRITEBYTECODE=1 -e PYTHONUNBUFFERED=1 \
  --mount "type=bind,src=$PWD/src,dst=/app/src,readonly" \
  --mount "type=bind,src=$PWD/tmp/roman-lmc-discovery,dst=/previous,readonly" \
  --mount "type=bind,src=$PWD/outputs/roman-lmc-discovery,dst=/evidence,readonly" \
  --mount "type=bind,src=$PWD/outputs/roman-independent-transits/metadata,dst=/metadata,readonly" \
  --mount "type=bind,src=$PWD/data/roman-lmc-cadence/manifest.json,dst=/used.json,readonly" \
  --mount "type=bind,src=$PWD/data/kepler-ngc6811/roman_siaf.xml,dst=/siaf.xml,readonly" \
  --mount "type=bind,src=$baseline,dst=/baseline,readonly" \
  --mount "type=bind,src=$source820,dst=/source-820,readonly" \
  --mount "type=bind,src=$shared,dst=/shared" \
  --mount "type=bind,src=$work,dst=/night$work_mode" \
  --mount "type=bind,src=$output,dst=/output" \
  --entrypoint python sha256:9665fba5e966ddf97c20b23ab5e60f09f3c680f648aabf1b05d49bc8ec462d0c \
  /app/src/roman_lmc_source_820_independent.py "$stage"
