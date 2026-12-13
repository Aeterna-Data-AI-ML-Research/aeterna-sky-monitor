#!/usr/bin/env bash
set -euo pipefail
cd "$(dirname "$0")/.."

stage="${1:?Supply headers, catalog-acquire, catalog-plan, qualify-acquire, freeze, search-acquire, or score}"
run="${2:?Supply a UTC run ID}"
[[ "$run" =~ ^[0-9]{8}T[0-9]{6}Z$ ]]
case "$stage" in
  headers|catalog-acquire|qualify-acquire|search-acquire) net=bridge; mode=''; scratch=/night ;;
  catalog-plan|freeze|score) net=none; mode=',readonly'; scratch=/output ;;
  *) exit 2 ;;
esac
storage="${ROMAN_17DET_STORAGE_ROOT:-/Volumes/RomanSweep}"
shared="$storage/work/20261211T134603Z"
sweep="$storage/archives/20261211T134603Z"
vetting="$storage/archives/detector-vetting/20261211T231125Z"
work="$storage/work/precision-holdout/$run"
output="$storage/archives/precision-holdout/$run"
[[ -f "$storage/.roman-17det-storage" && -f "$shared/progress.sqlite3" ]]
mkdir "$shared/.stage-lock"
trap 'rmdir "$shared/.stage-lock"' EXIT
mkdir -p "$work" "$output"
launcher=(docker)
if command -v caffeinate >/dev/null; then
  launcher=(caffeinate -i "$(command -v docker)")
fi
"${launcher[@]}" run --rm --init --read-only --network "$net" --cpus 1.5 --memory 2g --memory-swap 2g \
  --name "roman-precision-holdout-$run-$stage" \
  -e OMP_NUM_THREADS=1 -e MKL_NUM_THREADS=1 -e OPENBLAS_NUM_THREADS=1 \
  -e "TMPDIR=$scratch" -e "XDG_CACHE_HOME=$scratch/.cache" -e PYTHONDONTWRITEBYTECODE=1 -e PYTHONUNBUFFERED=1 \
  --mount "type=bind,src=$PWD/src,dst=/app/src,readonly" \
  --mount "type=bind,src=$sweep,dst=/sweep,readonly" \
  --mount "type=bind,src=$vetting,dst=/vetting,readonly" \
  --mount "type=bind,src=$shared,dst=/shared" \
  --mount "type=bind,src=$work,dst=/night$mode" \
  --mount "type=bind,src=$output,dst=/output" \
  --mount "type=bind,src=$PWD/outputs/roman-independent-transits/metadata,dst=/metadata,readonly" \
  --mount "type=bind,src=$PWD/outputs/roman-lmc-holdout/20261211T044638Z,dst=/original,readonly" \
  --mount "type=bind,src=$PWD/outputs/roman-lmc-night/20261211T043617Z,dst=/calibration,readonly" \
  --mount "type=bind,src=$PWD/outputs/roman-lmc-discovery,dst=/evidence,readonly" \
  --mount "type=bind,src=$PWD/tmp/roman-lmc-discovery,dst=/previous,readonly" \
  --mount "type=bind,src=$PWD/outputs/roman-lmc-two-leads/20261211T130820Z,dst=/wfi08-cal,readonly" \
  --mount "type=bind,src=$PWD/outputs/roman-lmc-two-leads/20261211T065959Z,dst=/two-lead-baseline,readonly" \
  --entrypoint python sha256:9665fba5e966ddf97c20b23ab5e60f09f3c680f648aabf1b05d49bc8ec462d0c \
  /app/src/roman_lmc_precision_holdout.py "$stage"
