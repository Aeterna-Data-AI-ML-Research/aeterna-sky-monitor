#!/usr/bin/env bash
# Read-only replay using the preserved WFI04 science volume. No downloads.
set -euo pipefail
cd "$(dirname "$0")/.."
run=${1:?Supply a fresh UTC run ID}
[[ "$run" =~ ^[0-9]{8}T[0-9]{6}Z$ ]]
base="tmp/roman-58529-verification/$run"
mkdir -p tmp/roman-58529-verification
mkdir "$base"
docker run --rm --init --read-only --network none --cpus 1.5 --memory 2g --memory-swap 2g \
  --tmpfs /work:size=192m -e TMPDIR=/work -e XDG_CACHE_HOME=/work/.cache \
  -e PYTHONDONTWRITEBYTECODE=1 -e PYTHONUNBUFFERED=1 -e PYTHONPATH=/repo/src \
  -e OMP_NUM_THREADS=1 -e OPENBLAS_NUM_THREADS=1 -e MKL_NUM_THREADS=1 \
  --mount "type=bind,src=$PWD,dst=/repo,readonly" \
  --mount "type=bind,src=${ROMAN_17DET_STORAGE_ROOT:-/Volumes/RomanSweep}/archives,dst=/sweep,readonly" \
  --mount type=volume,src=roman-new-leads-20261213T013838Z,dst=/acq,readonly \
  -w /repo --entrypoint sh sha256:9665fba5e966ddf97c20b23ab5e60f09f3c680f648aabf1b05d49bc8ec462d0c -c '
      mkdir -p /work/results
      rc=0
      python /repo/src/roman_58529_verification.py >&2 || rc=$?
      tar -C /work/results -cf - . || exit 1
      exit "$rc"
  ' | COPYFILE_DISABLE=1 tar -xf - -C "$base"
bash scripts/run_roman_verification.sh "$base/input" "$run-wfi04-58529"
