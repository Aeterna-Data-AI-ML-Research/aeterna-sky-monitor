#!/usr/bin/env bash
set -euo pipefail
cd "$(dirname "$0")/.."
batch=${BATCH:-$(date -u +%Y%m%dT%H%M%SZ)}
[[ $batch =~ ^[0-9]{8}T[0-9]{6}Z$ ]]
work=tmp/campaign2-m13/$batch
mkdir -p "$work"
export COPYFILE_DISABLE=1
image=sha256:9665fba5e966ddf97c20b23ab5e60f09f3c680f648aabf1b05d49bc8ec462d0c
inputs(){
 tar --format=ustar -cf - src/{progress,roman_bjd_tdb,campaign2_m13}.py scripts/run_campaign2_m13.sh tmp/roman-independent-transits/metadata/visits_L.csv outputs/m13-known-variables/catalog_footprints.csv docs/M13_KNOWN_VARIABLES.md
}
run(){
  local job=$1 net=none disabled=1
  [[ $job =~ ^(sample|mast|clock|finish)$ ]]
  if [[ $job == sample || $job == mast ]]; then net=bridge; disabled=0; fi
  { inputs; if [[ $# -eq 2 ]]; then cat "$work/$2.tar"; fi; } | \
  docker run --rm --pull=never -i --init --read-only --network "$net" --cpus 1.5 --memory 2g --memory-swap 2g \
  --tmpfs /work:rw,exec,size=900m -w /work -e TMPDIR=/work -e HOME=/work -e ROMAN_NETWORK_DISABLED="$disabled" \
  -e OMP_NUM_THREADS=1 -e MKL_NUM_THREADS=1 -e NUMEXPR_NUM_THREADS=1 -e OPENBLAS_NUM_THREADS=1 \
  -e PYTHONHASHSEED=20261213 -e PYTHONDONTWRITEBYTECODE=1 -e PYTHONPATH=/work/src:/work -e ROMAN_CLASS_VOLUME=1 \
  -e BATCH="$batch" -e IMAGE="$image" -e ROMAN_VALIDATOR_DIGEST="$image" -e JOB="$job" --entrypoint sh "$image" -ec '
  tar --ignore-zeros -xf -
  if test -d recon; then (cd recon && sha256sum --quiet -c SHA256SUMS); fi
  python -u src/campaign2_m13.py "$JOB" >&2
  (cd recon && sha256sum --quiet -c SHA256SUMS)
  tar -cf - recon' > "$work/$job.tmp"
  mv "$work/$job.tmp" "$work/$job.tar"
}
if [[ $# -eq 0 ]]; then
  run sample
  run mast sample
  run clock mast
  run finish clock
else
  run "$@"
fi

