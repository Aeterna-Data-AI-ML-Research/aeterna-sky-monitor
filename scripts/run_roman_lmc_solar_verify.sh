#!/usr/bin/env bash
set -euo pipefail
cd "$(dirname "$0")/.."
run=${1:?Supply a fresh UTC run ID}
stage=${2:?Supply aux, science or verify}
[[ "$run" =~ ^[0-9]{8}T[0-9]{6}Z$ ]]
base="$PWD/tmp/roman-lmc-solar-verify/$run"
science_image=sha256:9665fba5e966ddf97c20b23ab5e60f09f3c680f648aabf1b05d49bc8ec462d0c
mkdir -p "$base"
case "$stage" in
  aux) image=$science_image; network=bridge; entry=roman_lmc_solar_verify_aux.py ;;
  science) image=$science_image; network=none; entry=roman_lmc_solar_verify.py ;;
  verify)
    image=$(docker image inspect --format '{{.Id}}' roman-verification:2026.2)
    network=none
    entry=roman_lmc_solar_verify_report.py
    ;;
  *) exit 2 ;;
esac
mkdir "$base/$stage"
docker run --rm --init --read-only --network "$network" --cpus 1.5 --memory 2g --memory-swap 2g \
  --tmpfs /work:size=160m -e TMPDIR=/work -e HOME=/work -e XDG_CACHE_HOME=/work/.cache \
  -e PYTHONDONTWRITEBYTECODE=1 -e PYTHONUNBUFFERED=1 -e PYTHONPATH=/repo/src \
  -e OMP_NUM_THREADS=1 -e OPENBLAS_NUM_THREADS=1 -e MKL_NUM_THREADS=1 \
  -e ROMAN_VALIDATOR_DIGEST="$image" \
  -e ROMAN_SOLAR_AUDIT_RUN="$run" \
  --mount "type=bind,src=$PWD,dst=/repo,readonly" \
  --mount "type=bind,src=$base,dst=/audit,readonly" \
  --mount type=bind,src=/Volumes/RomanSweep/archives,dst=/sweep,readonly \
  --mount type=bind,src=/Volumes/RomanSweep/work,dst=/sweep-work,readonly \
  -w /repo --entrypoint sh "$image" -c '
    mkdir -p /work/results
    rc=0
    python "/repo/src/$1" >&2 || rc=$?
    tar -C /work/results -cf - . || exit 1
    exit "$rc"
  ' sh "$entry" | COPYFILE_DISABLE=1 tar -xf - -C "$base/$stage"
(cd "$base/$stage" && shasum -a 256 -c SHA256SUMS)
