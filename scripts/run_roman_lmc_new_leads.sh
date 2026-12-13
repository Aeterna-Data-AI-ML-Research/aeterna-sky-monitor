#!/usr/bin/env bash
set -euo pipefail
cd "$(dirname "$0")/.."
stage=${1:?Supply freeze, coverage, acquire, measure, native, catalogs, prepare-receipts, or export}
run=${2:?Supply a fresh UTC run ID}
[[ "$run" =~ ^[0-9]{8}T[0-9]{6}Z$ ]]
mode=none
image=sha256:9665fba5e966ddf97c20b23ab5e60f09f3c680f648aabf1b05d49bc8ec462d0c
case "$stage" in
    coverage|acquire|catalogs) mode=bridge ;;
    freeze|measure|native|prepare-receipts|export) ;;
    *) exit 2 ;;
esac
entry=(--entrypoint python "$image" /repo/src/roman_lmc_new_leads.py "$stage")
if [[ "$stage" == export ]]; then
    dest="tmp/roman-lmc-new-leads/$run"
    mkdir -p "$dest"
    entry=(--entrypoint sh "$image" -c "cd /work/results; tar --exclude='*/headers' --exclude='*/cutouts' -cf - .")
fi
call() {
    docker run --rm --init --network "$mode" --read-only --cpus 1.5 --memory 2g --memory-swap 2g \
      -e OMP_NUM_THREADS=1 -e MKL_NUM_THREADS=1 -e OPENBLAS_NUM_THREADS=1 -e PYTHONDONTWRITEBYTECODE=1 \
      -e PYTHONUNBUFFERED=1 -e PYTHONPATH=/repo/src -e TMPDIR=/work -e XDG_CACHE_HOME=/work/.cache \
      --mount "type=bind,src=$PWD,dst=/repo,readonly" \
      --mount "type=bind,src=${ROMAN_17DET_STORAGE_ROOT:-/Volumes/RomanSweep}/archives,dst=/sweep,readonly" \
      --mount "type=volume,src=roman-new-leads-$run,dst=/work" "${entry[@]}"
}
if [[ "$stage" == export ]]; then
    call | COPYFILE_DISABLE=1 tar -xf - -C "$dest"
else
    call
fi
