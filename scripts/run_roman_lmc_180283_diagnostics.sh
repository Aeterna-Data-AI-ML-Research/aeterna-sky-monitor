#!/usr/bin/env bash
set -euo pipefail
cd "$(dirname "$0")/.."
stage=${1:?Specify the processing stage}
run=${2:?UTC identifier}
[[ "$run" =~ ^[0-9]{8}T[0-9]{6}Z$ ]]
network=none
args=(-c "import roman_lmc_180283_diagnostics as audit; audit.main()" "$stage")
case "$stage" in
  inspect) args=(-) ;;
  field|astrometry|deletion|qprepare|photometry|gp|report) ;;
  export) args=(-c 'import pathlib,tarfile,sys
root=pathlib.Path("/output")
with tarfile.open(mode="w|",fileobj=sys.stdout.buffer) as f:
 for name in ["SHA256SUMS"]+[line.split("  ",1)[1] for line in (root/"SHA256SUMS").read_text().splitlines()]:
  assert (root/name).resolve().is_relative_to(root) and (root/name).is_file()
  f.add(root/name,arcname=name)') ;;
  *) exit 2 ;;
esac
out="type=volume,src=roman-180283-diagnostics-$run,dst=/output"
if [[ "$stage" == export ]]; then out="$out,readonly"; fi
docker run --rm -i --init --read-only --cpus 1.5 --memory 2g --memory-swap 2g --network "$network" \
  --name "roman-180283-diagnostics-$run" -e MKL_NUM_THREADS=1 -e OMP_NUM_THREADS=1 -e OPENBLAS_NUM_THREADS=1 \
  -e PYTHONPATH=/app/src -e TMPDIR=/output -e PYTHONDONTWRITEBYTECODE=1 -e PYTHONUNBUFFERED=1 \
  -e XDG_CACHE_HOME=/output/.cache --mount "$out" \
  --mount "type=bind,src=$PWD/src,dst=/app/src,readonly" \
  --mount "type=bind,src=$PWD/outputs/roman-lmc-pair-audit/20261212T120650Z,dst=/audit,readonly" \
  --mount "type=bind,src=$PWD/outputs/roman-lmc-180283/20261212T125935Z,dst=/prior,readonly" \
  --mount "type=bind,src=$PWD/outputs/roman-lmc-class-search/20261212T112900Z,dst=/search,readonly" \
  --mount "type=bind,src=$PWD/outputs/roman-lmc-phase/20261211T054459Z,dst=/phase,readonly" \
  --mount "type=bind,src=$PWD/tmp/roman-lmc-phase/20261211T054459Z/micro-stamps,dst=/lead-pixels,readonly" \
  --mount "type=bind,src=$PWD/outputs/roman-independent-transits/metadata,dst=/metadata,readonly" \
  --mount "type=bind,src=$PWD/outputs/roman-lmc-180283-joint/20261212T131435Z,dst=/joint,readonly" \
  --mount "type=bind,src=$PWD/tmp/roman-lmc-discovery/repeat-audit/micro-headers,dst=/headers,readonly" \
  --mount "type=bind,src=$PWD/data,dst=/data,readonly" \
  --mount "type=bind,src=$PWD/outputs/roman-lmc-180283-review/20261212T140500Z,dst=/review,readonly" \
  --mount "type=bind,src=$PWD/docs/research/roman-lmc-classes/WFI09-180283/review/preregistration,dst=/lock,readonly" \
  --entrypoint python sha256:9665fba5e966ddf97c20b23ab5e60f09f3c680f648aabf1b05d49bc8ec462d0c "${args[@]}"


