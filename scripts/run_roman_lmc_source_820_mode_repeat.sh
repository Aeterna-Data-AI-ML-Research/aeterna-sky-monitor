#!/usr/bin/env bash
set -euo pipefail
cd "$(dirname "$0")/.."

stage="${1:?Supply coverage, acquire, or measure}"
run="${2:?Supply a UTC run ID}"
[[ "$run" =~ ^[0-9]{8}T[0-9]{6}Z$ ]]
case "$stage" in
  coverage) network=none; scratch=/night; work_mode='' ;;
  acquire) network=bridge; scratch=/night; work_mode='' ;;
  measure) network=none; scratch=/output; work_mode=',readonly' ;;
  *) exit 2 ;;
esac
storage="${ROMAN_17DET_STORAGE_ROOT:-/Volumes/RomanSweep}"
shared="$storage/work/20261211T134603Z"
prior="$storage/archives/source-820-independent/20261212T030500Z"
prior_wcs="$storage/work/source-820-independent/20261212T030500Z/headers"
modes="$storage/archives/source-820-modes/20261212T050000Z"
work="$storage/work/source-820-mode-repeat/$run"
output="$storage/archives/source-820-mode-repeat/$run"
[[ -f "$storage/.roman-17det-storage" && -f "$shared/progress.sqlite3" && -f "$prior/SHA256SUMS" && -f "$modes/SHA256SUMS" && -d "$prior_wcs" ]]
mkdir "$shared/.stage-lock"
trap 'rmdir "$shared/.stage-lock"' EXIT
mkdir -p "$work" "$output"

docker run --rm --init --read-only --network "$network" --cpus 1.5 --memory 2g --memory-swap 2g \
  --name "roman-source-820-mode-repeat-$run-$stage" \
  -e OMP_NUM_THREADS=1 -e MKL_NUM_THREADS=1 -e OPENBLAS_NUM_THREADS=1 \
  -e "TMPDIR=$scratch" -e "XDG_CACHE_HOME=$scratch/.cache" -e PYTHONDONTWRITEBYTECODE=1 -e PYTHONUNBUFFERED=1 \
  --mount "type=bind,src=$PWD/src,dst=/app/src,readonly" \
  --mount "type=bind,src=$PWD/tmp/roman-lmc-discovery,dst=/previous,readonly" \
  --mount "type=bind,src=$PWD/outputs/roman-lmc-discovery,dst=/evidence,readonly" \
  --mount "type=bind,src=$PWD/outputs/roman-independent-transits/metadata,dst=/metadata,readonly" \
  --mount "type=bind,src=$PWD/data/roman-lmc-cadence/manifest.json,dst=/used.json,readonly" \
  --mount "type=bind,src=$prior,dst=/prior,readonly" \
  --mount "type=bind,src=$prior_wcs,dst=/prior-wcs,readonly" \
  --mount "type=bind,src=$modes,dst=/modes,readonly" \
  --mount "type=bind,src=$shared,dst=/shared" \
  --mount "type=bind,src=$work,dst=/night$work_mode" \
  --mount "type=bind,src=$output,dst=/output" \
  --entrypoint python sha256:9665fba5e966ddf97c20b23ab5e60f09f3c680f648aabf1b05d49bc8ec462d0c \
  /app/src/roman_lmc_source_820_mode_repeat.py "$stage"
