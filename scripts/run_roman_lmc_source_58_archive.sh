#!/usr/bin/env bash
set -euo pipefail
cd "$(dirname "$0")/.."
run=${1:?Supply a UTC run ID}
stage=${2:?Supply archive, retry, photometry, spectrum, register, photometry-direct or analysis}
[[ "$run" =~ ^[0-9]{8}T[0-9]{6}Z$ ]]
base="$PWD/tmp/roman-lmc-source-58-archive/$run"
case "$stage" in
  archive|retry|photometry|spectrum|register|photometry-direct) network=bridge ;;
  analysis) network=none ;;
  *) exit 2 ;;
esac
mkdir -p "$base"
mkdir "$base/$stage"
docker run --rm --init --read-only --network "$network" --cpus 1.5 --memory 2g --memory-swap 2g \
  --tmpfs /work:size=160m -e TMPDIR=/work -e HOME=/work -e XDG_CACHE_HOME=/work/.cache \
  -e PYTHONDONTWRITEBYTECODE=1 -e PYTHONUNBUFFERED=1 -e PYTHONPATH=/repo/src \
  -e OMP_NUM_THREADS=1 -e OPENBLAS_NUM_THREADS=1 -e MKL_NUM_THREADS=1 \
  --mount "type=bind,src=$PWD,dst=/repo,readonly" \
  --mount "type=bind,src=$base,dst=/receipt,readonly" \
  -w /repo --entrypoint sh sha256:9665fba5e966ddf97c20b23ab5e60f09f3c680f648aabf1b05d49bc8ec462d0c -c '
    mkdir -p /work/results
    rc=0
    python /repo/src/roman_lmc_source_58_archive.py "$1" >&2 || rc=$?
    tar -C /work/results -cf - . || exit 1
    exit "$rc"
  ' sh "$stage" | COPYFILE_DISABLE=1 tar -xf - -C "$base/$stage"
(cd "$base/$stage" && shasum -a 256 -c SHA256SUMS)
