#!/usr/bin/env bash
# Offline v2026.2 Roman science producers. The receipt finalizer runs separately.
set -euo pipefail
cd "$(dirname "$0")/.."
cohort=${1:?Use candidates, positive, or negative}
run=${2:?Supply a fresh run directory identifier}
[[ "$run" =~ ^[0-9A-Za-z][0-9A-Za-z_-]*$ ]]
dest="$PWD/tmp/roman-verification-2026-2/$run"
case "$cohort" in
  candidates) args=(roman_verification_followup.py 820 184508 212287) ;;
  positive) args=(roman_verification_followup.py dsct rrlyr) ;;
  negative) args=(roman_verification_controls.py) ;;
  *) echo "Unknown cohort $cohort" >&2; exit 2 ;;
esac
mkdir "$dest"
docker run --rm -i --init --read-only --network none --cpus 1.5 --memory 2g --memory-swap 2g \
  --tmpfs /work:size=160m -e TMPDIR=/work -e PYTHONDONTWRITEBYTECODE=1 -e PYTHONUNBUFFERED=1 \
  -e OMP_NUM_THREADS=1 -e OPENBLAS_NUM_THREADS=1 -e MKL_NUM_THREADS=1 -e PYTHONPATH=/repo/src \
  --mount "type=bind,src=$PWD,dst=/repo,readonly" \
  --mount type=bind,src=/Volumes/RomanSweep/archives,dst=/sweep,readonly -w /repo \
  --entrypoint sh sha256:9665fba5e966ddf97c20b23ab5e60f09f3c680f648aabf1b05d49bc8ec462d0c \
  -c '
    mkdir /work/results
    script=$1
    shift
    result=0
    python "/repo/src/$script" "$@" >&2 || result=$?
    tar -C /work/results -cf - .
    exit "$result"
  ' sh "${args[@]}" | COPYFILE_DISABLE=1 tar -xf - -C "$dest"
for input in "$dest"/*/; do
  id=$(basename "$input")
  (cd "$input" && shasum -a 256 --check --quiet SHA256SUMS)
  bash scripts/run_roman_verification.sh "$input" "$run-$id"
done
