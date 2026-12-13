#!/usr/bin/env bash
set -euo pipefail
cd "$(dirname "$0")/.."

run="${1:?Supply a UTC run ID}"
[[ "$run" =~ ^[0-9]{8}T[0-9]{6}Z$ ]]
stage="${2:-followup}"
case "$stage" in followup|aperture-check) ;; *) exit 2 ;; esac
storage="${ROMAN_17DET_STORAGE_ROOT:-/Volumes/RomanSweep}"
shared="$storage/work/20261211T134603Z"
prior="$storage/archives/stellar-search/20261212T020952Z"
output="$storage/archives/source-820/$run"
input_mount=()
if [[ "$stage" == aperture-check ]]; then
  original="${3:?Supply the previous Source 820 UTC run ID}"
  [[ "$original" =~ ^[0-9]{8}T[0-9]{6}Z$ && "$original" != "$run" ]]
  previous="$storage/archives/source-820/$original"
  [[ -f "$previous/SHA256SUMS" ]]
  input_mount=(--mount "type=bind,src=$previous,dst=/source-prior,readonly")
fi
[[ -f "$storage/.roman-17det-storage" && -f "$shared/progress.sqlite3" && -f "$prior/SHA256SUMS" ]]
mkdir "$shared/.stage-lock"
trap 'rmdir "$shared/.stage-lock"' EXIT
mkdir -p "$output"

docker run --rm --init --read-only --network none --cpus 1.5 --memory 2g --memory-swap 2g \
  --name "roman-source-820-$run" \
  -e OMP_NUM_THREADS=1 -e MKL_NUM_THREADS=1 -e OPENBLAS_NUM_THREADS=1 \
  -e TMPDIR=/output -e XDG_CACHE_HOME=/output/.cache -e PYTHONDONTWRITEBYTECODE=1 -e PYTHONUNBUFFERED=1 \
  --mount "type=bind,src=$PWD/src,dst=/app/src,readonly" \
  --mount "type=bind,src=$PWD/data,dst=/data,readonly" \
  --mount "type=bind,src=$PWD/tmp,dst=/cache,readonly" \
  --mount "type=bind,src=$PWD/tmp/roman-lmc-discovery,dst=/previous,readonly" \
  --mount "type=bind,src=$PWD/outputs/roman-lmc-discovery,dst=/evidence,readonly" \
  --mount "type=bind,src=$PWD/outputs/roman-independent-transits/metadata,dst=/metadata,readonly" \
  --mount "type=bind,src=$shared,dst=/shared" \
  --mount "type=bind,src=$prior,dst=/stellar,readonly" \
  ${input_mount[@]+"${input_mount[@]}"} \
  --mount "type=bind,src=$output,dst=/output" \
  --entrypoint python sha256:9665fba5e966ddf97c20b23ab5e60f09f3c680f648aabf1b05d49bc8ec462d0c \
  /app/src/roman_lmc_source_820.py "$stage"
