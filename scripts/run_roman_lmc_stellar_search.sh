#!/usr/bin/env bash
set -euo pipefail
cd "$(dirname "$0")/.."

stage="${1:?Supply catalog, search, followup-catalog, followup, or archived-events}"
run="${2:?Supply a UTC run ID}"
[[ "$run" =~ ^[0-9]{8}T[0-9]{6}Z$ ]]
case "$stage" in
  catalog|followup-catalog) network=bridge ;;
  search|followup|archived-events) network=none ;;
  *) exit 2 ;;
esac
storage="${ROMAN_17DET_STORAGE_ROOT:-/Volumes/RomanSweep}"
shared="$storage/work/20261211T134603Z"
output="$storage/archives/stellar-search/$run"
[[ -f "$storage/.roman-17det-storage" && -f "$shared/progress.sqlite3" ]]
mkdir "$shared/.stage-lock"
trap 'rmdir "$shared/.stage-lock"' EXIT
mkdir -p "$output"

docker run --rm --init --read-only --network "$network" --cpus 1.5 --memory 2g --memory-swap 2g \
  --name "roman-stellar-search-$run-$stage" \
  -e OMP_NUM_THREADS=1 -e MKL_NUM_THREADS=1 -e OPENBLAS_NUM_THREADS=1 \
  -e TMPDIR=/output -e XDG_CACHE_HOME=/output/.cache -e PYTHONDONTWRITEBYTECODE=1 -e PYTHONUNBUFFERED=1 \
  --mount "type=bind,src=$PWD/src,dst=/app/src,readonly" \
  --mount "type=bind,src=$shared,dst=/shared" \
  --mount "type=bind,src=$output,dst=/output" \
  --mount "type=bind,src=$PWD/data,dst=/data,readonly" \
  --mount "type=bind,src=$PWD/outputs/roman-lmc-discovery,dst=/evidence,readonly" \
  --mount "type=bind,src=$PWD/tmp/roman-lmc-discovery,dst=/previous,readonly" \
  --mount "type=bind,src=$PWD/tmp/roman-lmc-discovery/fresh-patch,dst=/fresh,readonly" \
  --mount "type=bind,src=$PWD/outputs/roman-independent-transits/metadata,dst=/metadata,readonly" \
  --mount "type=bind,src=$storage/archives/20261211T134603Z,dst=/sweep,readonly" \
  --mount "type=bind,src=$storage/archives/photometry-replay/20261211T230106Z,dst=/replay,readonly" \
  --entrypoint python sha256:9665fba5e966ddf97c20b23ab5e60f09f3c680f648aabf1b05d49bc8ec462d0c \
  /app/src/roman_lmc_stellar_search.py "$stage"
