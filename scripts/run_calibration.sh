#!/usr/bin/env bash
# Offline v2026.4 calibration. Science image for numpy; verifier image for jsonschema.
set -euo pipefail
cd "$(dirname "$0")/.."
export COPYFILE_DISABLE=1 PYTHONDONTWRITEBYTECODE=1
science=sha256:9665fba5e966ddf97c20b23ab5e60f09f3c680f648aabf1b05d49bc8ec462d0c
validator=$(docker image inspect --format '{{.Id}}' roman-verification:2026.4)
limits=(--rm --pull=never --init --read-only --network none --cpus 1.5 --memory 2g --memory-swap 2g
        --tmpfs /work:rw,exec,size=512m -w /work -e TMPDIR=/work -e HOME=/work -e PYTHONDONTWRITEBYTECODE=1
        -e ROMAN_NETWORK_DISABLED=1 -e OMP_NUM_THREADS=1 -e OPENBLAS_NUM_THREADS=1 -e MKL_NUM_THREADS=1
        -e NUMEXPR_NUM_THREADS=1 -e PYTHONHASHSEED=20261220 -e PYTHONPATH=/work/src:/work
        -e ROMAN_VALIDATOR_DIGEST="$validator" --entrypoint sh)
mkdir -p tmp/roman-calibration outputs/calibration/v2026.4-calibrated
sources=(src/{progress,roman_block_null,roman_verification,roman_lmc_v2026_4_regrade,roman_lmc_receipts,roman_calibration}.py
         docs/protocols/gate_schema.json scripts/run_calibration.py
         tests/calibration tests/test_roman_verification.py)
dependencies() {
    docker run "${limits[@]}" "$validator" -ec '
        cd /usr/local/lib/python3.12/site-packages
        tar -cf - attr attrs* jsonschema* referencing* rpds* typing_extensions*'
}
{ dependencies && tar --format=ustar -cf - "${sources[@]}" \
    outputs/roman-verification/20261219T151058Z-sprint17/input \
    outputs/roman-verification/20261219T151058Z-sprint17/verified/gate_receipt.json \
    outputs/roman-verification/20261219T131127Z-v20264-regrade \
    outputs/roman-verification/20261218T092605Z-sprint1 \
    outputs/roman-b181101/20261214T134640Z/verified-run/input \
    outputs/roman-b181101/20261214T134640Z/hygiene.json \
    outputs/roman-lmc-nonperiodic/ogle-control-20261215T074754Z/known_variable_control.json \
    docs/research/roman-lmc-classes/time-domain-20261215T074300Z/wfi09-holdout-5440/gate_receipt.json \
    outputs/roman-lmc-class-search/20261213T165233Z/canonical.npz; } |
    docker run -i "${limits[@]}" \
      --mount "type=bind,src=$PWD/outputs/calibration,dst=/work/outputs/calibration" \
      --mount "type=bind,src=$PWD/tmp/roman-calibration,dst=/work/tmp/roman-calibration" \
      --mount "type=bind,src=$PWD/tmp/roman-lmc-discovery,dst=/work/tmp/roman-lmc-discovery" \
      --mount "type=bind,src=$PWD/outputs/roman-lmc-holdout/20261211T044638Z,dst=/work/outputs/roman-lmc-holdout/20261211T044638Z,readonly" \
      --mount "type=bind,src=$PWD/tmp/roman-lmc-holdout/20261211T044638Z/micro-stamps,dst=/work/tmp/roman-lmc-holdout/20261211T044638Z/micro-stamps,readonly" \
      "$science" -ec '
        tar --ignore-zeros -xf -
        mkdir -p src docs/protocols scripts tests/calibration
        mv gate_schema.json docs/protocols/ 2>/dev/null || true
        status=0
        python scripts/run_calibration.py "$@" || status=$?
        if [ -d /work/v2026.4-calibrated-staging ]; then
          mkdir -p /work/tmp/roman-calibration
          tar --format=ustar -C /work/v2026.4-calibrated-staging -cf /work/v2026.4-calibrated.tar . || true
          cp /work/v2026.4-calibrated.tar /work/tmp/roman-calibration/v2026.4-calibrated.tar 2>/dev/null || true
        fi
        exit $status
      ' sh "$@"
if [ -s tmp/roman-calibration/v2026.4-calibrated.tar ]; then
  mkdir -p outputs/calibration/v2026.4-calibrated
  tar -xf tmp/roman-calibration/v2026.4-calibrated.tar -C outputs/calibration/v2026.4-calibrated
fi
