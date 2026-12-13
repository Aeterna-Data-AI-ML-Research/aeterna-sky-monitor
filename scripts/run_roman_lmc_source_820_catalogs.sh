#!/usr/bin/env bash
set -euo pipefail
cd "$(dirname "$0")/.."

stage="${1:?Supply query or assess}"
run="${2:?Supply a UTC run ID}"
[[ "$run" =~ ^[0-9]{8}T[0-9]{6}Z$ ]]
case "$stage" in
  query) network=bridge; scratch=/output ;;
  assess) network=none; scratch=/output ;;
  *) exit 2 ;;
esac
storage="${ROMAN_17DET_STORAGE_ROOT:-/Volumes/RomanSweep}"
shared="$storage/work/20261211T134603Z"
timing="$storage/archives/source-820-independent/20261212T030500Z"
colors="$storage/archives/source-820-q/20261212T024718Z"
stellar="$storage/archives/stellar-search/20261212T020952Z"
output="$storage/archives/source-820-catalogs/$run"
[[ -f "$storage/.roman-17det-storage" && -f "$shared/progress.sqlite3" && -f "$timing/SHA256SUMS" && -f "$colors/SHA256SUMS" ]]
mkdir "$shared/.stage-lock"
trap 'rmdir "$shared/.stage-lock"' EXIT
mkdir -p "$output"

docker run --rm --init --read-only --network "$network" --cpus 1.5 --memory 2g --memory-swap 2g \
  --name "roman-source-820-catalogs-$run-$stage" \
  -e OMP_NUM_THREADS=1 -e MKL_NUM_THREADS=1 -e OPENBLAS_NUM_THREADS=1 \
  -e "TMPDIR=$scratch" -e "XDG_CACHE_HOME=$scratch/.cache" -e PYTHONDONTWRITEBYTECODE=1 -e PYTHONUNBUFFERED=1 \
  --mount "type=bind,src=$PWD/src,dst=/app/src,readonly" \
  --mount "type=bind,src=$timing,dst=/timing,readonly" \
  --mount "type=bind,src=$colors,dst=/colors,readonly" \
  --mount "type=bind,src=$stellar,dst=/stellar,readonly" \
  --mount "type=bind,src=$shared,dst=/shared" \
  --mount "type=bind,src=$output,dst=/output" \
  --entrypoint python sha256:9665fba5e966ddf97c20b23ab5e60f09f3c680f648aabf1b05d49bc8ec462d0c \
  /app/src/roman_lmc_source_820_catalogs.py "$stage"
