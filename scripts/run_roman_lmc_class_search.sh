#!/usr/bin/env bash
set -euo pipefail
cd "$(dirname "$0")/.."
stage=${1:?Choose sprint_a, sprint_a2, sprint_a3 or a single stage}
run=${2:?Supply a UTC run ID}
[[ "$run" =~ ^[0-9]{8}T[0-9]{6}Z$ ]]
export ROMAN_CLASS_VOLUME=${ROMAN_CLASS_VOLUME:-1}
if [[ "$stage" == sprint_a || "$stage" == sprint_a2 || "$stage" == sprint_a3 ]]; then
  export ROMAN_CLASS_VARIANT=${stage#sprint_}
  for stage in ingest_dedup dry_run noise_and_canary class_scan holdout_gate pixels_v2 report_v2; do
    bash "$0" "$stage" "$run"
  done
  exit
fi
entry=roman_lmc_class_search.py
case "$stage" in
  ingest_dedup|dry_run|noise_and_canary|class_scan|holdout_gate|pixels_v2|report_v2)
    network=none; entry=roman_lmc_class_v2.py ;;
  catalog|supplement) network=bridge ;;
  scan|pixels|review|repeat|long|shape|aperture_check|report|flare_check|pulse_pixels) network=none ;;
  *) exit 2 ;;
esac
work="$PWD/tmp/roman-lmc-class-search/$run"
storage="${ROMAN_17DET_STORAGE_ROOT:-/Volumes/RomanSweep}/archives"
pixel_mounts=()
if [[ "$stage" == pixels_v2 && "${ROMAN_CLASS_VARIANT:-a}" != a ]]; then
  pixel_mounts+=(--mount "type=bind,src=$storage/../work/precision-holdout/20261212T013414Z/search,dst=/precision-pixels,readonly")
fi
mkdir -p "$work"
output="type=bind,src=$work,dst=/output"
if [[ "$ROMAN_CLASS_VOLUME" == 1 ]]; then
  output="type=volume,src=roman-classes-$run,dst=/output"
fi
docker run -i --rm --init --read-only --network "$network" --cpus 1.5 --memory 2g --memory-swap 2g \
  --name "roman-classes-$run" -e OMP_NUM_THREADS=1 -e MKL_NUM_THREADS=1 -e OPENBLAS_NUM_THREADS=1 \
  -e "ROMAN_CLASS_VARIANT=${ROMAN_CLASS_VARIANT:-a}" \
  -e TMPDIR=/output -e XDG_CACHE_HOME=/output/.cache -e PYTHONDONTWRITEBYTECODE=1 -e PYTHONUNBUFFERED=1 -e PYTHONHASHSEED=20261213 \
  -e PYTHONPATH=/app/src --mount "type=bind,src=$PWD/src,dst=/app/src,readonly" \
  --mount "type=bind,src=$PWD,dst=/repo,readonly" --workdir /repo \
  --mount "$output" \
  --mount "type=bind,src=$PWD/data,dst=/data,readonly" \
  --mount "type=bind,src=$PWD/outputs/roman-lmc-discovery,dst=/evidence,readonly" \
  --mount "type=bind,src=$PWD/tmp/roman-lmc-discovery,dst=/previous,readonly" \
  --mount "type=bind,src=$PWD/tmp/roman-lmc-discovery/fresh-patch,dst=/fresh,readonly" \
  --mount "type=bind,src=$PWD/outputs/roman-independent-transits/metadata,dst=/metadata,readonly" \
  --mount "type=bind,src=$PWD/outputs/roman-lmc-holdout/20261211T044638Z,dst=/original,readonly" \
  --mount "type=bind,src=$PWD/outputs/roman-lmc-followup/20261211T052729Z,dst=/followup,readonly" \
  --mount "type=bind,src=$PWD/tmp/roman-lmc-holdout/20261211T044638Z/micro-stamps,dst=/native,readonly" \
  --mount "type=bind,src=$storage/photometry-replay/20261211T230106Z,dst=/replay,readonly" \
  --mount "type=bind,src=$PWD/outputs/roman-lmc-phase/20261211T054459Z,dst=/phase,readonly" \
  --mount "type=bind,src=$storage/stellar-search/20261212T020952Z,dst=/stellar,readonly" \
  --mount "type=bind,src=$storage/20261211T134603Z,dst=/sweep,readonly" \
  --mount "type=bind,src=$storage/detector-vetting/20261211T231125Z,dst=/vet,readonly" \
  --mount "type=bind,src=$storage/precision-holdout/20261212T013414Z,dst=/precision,readonly" \
  ${pixel_mounts[@]+"${pixel_mounts[@]}"} \
  --entrypoint python sha256:9665fba5e966ddf97c20b23ab5e60f09f3c680f648aabf1b05d49bc8ec462d0c \
  "/app/src/$entry" "$stage"
