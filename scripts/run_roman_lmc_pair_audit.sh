#!/usr/bin/env bash
set -euo pipefail
cd "$(dirname "$0")/.."
stage=${1:?Choose audit stage}
run=${2:?UTC run ID}
[[ "$run" =~ ^[0-9]{8}T[0-9]{6}Z$ ]]
case "$stage" in
  catalogs|crosscheck) network=bridge ;;
  probe|extract|timing|spatial|assess|diagnostics|seal|stress|export) network=none ;;
  *) exit 2 ;;
esac
storage="${ROMAN_17DET_STORAGE_ROOT:-/Volumes/RomanSweep}/archives"
output="type=volume,src=roman-two-$run,dst=/output"
args=(/app/src/roman_lmc_pair_audit.py "$stage")
if [[ "$stage" == probe ]]; then args=(-); fi
extra=()
if [[ "$stage" == stress ]]; then
  primary=${3:?Primary UTC run ID}
  [[ "$primary" =~ ^[0-9]{8}T[0-9]{6}Z$ && "$primary" != "$run" ]]
  extra=(--mount "type=bind,src=$PWD/outputs/roman-lmc-pair-audit/$primary,dst=/audit,readonly")
  args=(/app/src/roman_lmc_pair_stress.py)
fi
if [[ "$stage" == export ]]; then
  output="$output,readonly"
  args=(-c 'import tarfile,sys,pathlib
root=pathlib.Path("/output")
with tarfile.open(fileobj=sys.stdout.buffer,mode="w|") as f:
 for s in (root/"SHA256SUMS").read_text().splitlines()+["  SHA256SUMS"]:
  p=s.split("  ",1)[1]
  if (root/p).resolve().parent.is_relative_to(root) and (root/p).is_file(): f.add(root/p,arcname=p)')
fi
docker run -i --rm --init --read-only --network "$network" --cpus 1.5 --memory 2g --memory-swap 2g \
  --name "roman-two-$run" -e OMP_NUM_THREADS=1 -e MKL_NUM_THREADS=1 -e OPENBLAS_NUM_THREADS=1 \
  -e TMPDIR=/output -e XDG_CACHE_HOME=/output/.cache -e PYTHONDONTWRITEBYTECODE=1 -e PYTHONUNBUFFERED=1 \
  -e PYTHONPATH=/app/src --mount "type=bind,src=$PWD/src,dst=/app/src,readonly" \
  --mount "$output" ${extra[@]+"${extra[@]}"} \
  --mount "type=bind,src=$PWD/outputs/roman-lmc-class-search/20261212T112900Z,dst=/search,readonly" \
  --mount "type=bind,src=$PWD/tmp/roman-lmc-phase/20261211T054459Z/micro-stamps,dst=/lead-pixels,readonly" \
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
  --entrypoint python sha256:9665fba5e966ddf97c20b23ab5e60f09f3c680f648aabf1b05d49bc8ec462d0c \
  "${args[@]}"
