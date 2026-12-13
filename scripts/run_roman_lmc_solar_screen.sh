#!/usr/bin/env bash
set -euo pipefail
cd "$(dirname "$0")/.."
run=${1:?Supply a fresh UTC run ID}
[[ "$run" =~ ^[0-9]{8}T[0-9]{6}Z$ ]]
base="tmp/roman-lmc-solar-screen/$run"
mkdir -p tmp/roman-lmc-solar-screen
mkdir "$base"
docker run --rm --init --read-only --network none --cpus 1.5 --memory 2g --memory-swap 2g \
  --tmpfs /work:size=160m -e TMPDIR=/work -e XDG_CACHE_HOME=/work/.cache \
  -e PYTHONDONTWRITEBYTECODE=1 -e PYTHONUNBUFFERED=1 -e PYTHONPATH=/repo/src \
  -e OMP_NUM_THREADS=1 -e OPENBLAS_NUM_THREADS=1 -e MKL_NUM_THREADS=1 \
  --mount "type=bind,src=$PWD,dst=/repo,readonly" \
  --mount type=bind,src=/Volumes/RomanSweep/archives,dst=/sweep,readonly \
  -w /repo --entrypoint sh sha256:9665fba5e966ddf97c20b23ab5e60f09f3c680f648aabf1b05d49bc8ec462d0c -c '
      mkdir -p /work/results
      rc=0
      python /repo/src/roman_lmc_solar_screen.py >&2 || rc=$?
      tar -C /work/results -cf - . || exit 1
      exit "$rc"
  ' | COPYFILE_DISABLE=1 tar -xf - -C "$base"
(cd "$base" && shasum -a 256 -c SHA256SUMS)
