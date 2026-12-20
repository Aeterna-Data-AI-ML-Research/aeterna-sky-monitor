#!/usr/bin/env bash
# Acquire 21x21 Dataset M stamps (network), then extract/verify offline.
set -euo pipefail
cd "$(dirname "$0")/.."
export COPYFILE_DISABLE=1 PYTHONDONTWRITEBYTECODE=1
science=sha256:9665fba5e966ddf97c20b23ab5e60f09f3c680f648aabf1b05d49bc8ec462d0c
validator=$(docker image inspect --format '{{.Id}}' roman-verification:2026.4)
mkdir -p tmp/roman-known-target-e2e outputs/calibration/known-target-e2e
jsonschema_tar() {
  docker run --rm --pull=never --network none --entrypoint sh "$validator" -ec '
    cd /usr/local/lib/python3.12/site-packages
    tar -cf - attr attrs* jsonschema* referencing* rpds*'
}
run_python() {
  local disabled=1
  local net_args=(--network none)
  if [[ $1 == acquire ]]; then
    disabled=0
    net_args=(--network host)
  fi
  jsonschema_tar | docker run -i --rm --pull=never --init --read-only "${net_args[@]}" \
    --cpus 1.5 --memory 2g --memory-swap 2g \
    --tmpfs /work:rw,exec,size=512m -w /repo -e TMPDIR=/work -e HOME=/work \
    -e PYTHONDONTWRITEBYTECODE=1 -e PYTHONUNBUFFERED=1 \
    -e ROMAN_NETWORK_DISABLED="$disabled" -e ROMAN_ROOT=/repo \
    -e OMP_NUM_THREADS=1 -e OPENBLAS_NUM_THREADS=1 -e MKL_NUM_THREADS=1 \
    -e NUMEXPR_NUM_THREADS=1 -e PYTHONHASHSEED=20261220 \
    -e PYTHONPATH=/work/vendor:/repo/src:/repo -e ROMAN_VALIDATOR_DIGEST="$validator" \
    --entrypoint sh \
    --mount "type=bind,src=$PWD,dst=/repo,readonly" \
    --mount "type=bind,src=$PWD/outputs/calibration,dst=/repo/outputs/calibration" \
    --mount "type=bind,src=$PWD/tmp,dst=/repo/tmp" \
    "$science" -ec '
      mkdir -p /work/vendor && tar --ignore-zeros -xf - -C /work/vendor
      python /repo/scripts/run_known_target_e2e.py "$0"
    ' "$1"
}
stage=${1:-all}
if [[ $stage == acquire || $stage == all ]]; then
  run_python acquire
fi
if [[ $stage == verify || $stage == all ]]; then
  run_python verify
fi
