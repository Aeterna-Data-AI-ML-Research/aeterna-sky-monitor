#!/usr/bin/env bash
# Offline audit of the existing WFI01-820 images. No archive acquisition.
set -euo pipefail
cd "$(dirname "$0")/.."
run=${1:?Supply a fresh UTC run ID}
[[ "$run" =~ ^[0-9]{8}T[0-9]{6}Z$ ]]
mode=${2:-audit}
[[ "$mode" == audit || "$mode" == policy ]]
base="tmp/roman-820-verification/$run"
mkdir -p tmp/roman-820-verification
mkdir "$base"
image=sha256:9665fba5e966ddf97c20b23ab5e60f09f3c680f648aabf1b05d49bc8ec462d0c
replay() {
    local dir=$1
    shift
    mkdir "$dir"
    docker run --rm --init --network none --read-only --cpus 1.5 --memory 2g --memory-swap 2g \
      --tmpfs /work:size=416m -e TMPDIR=/work -e PYTHONDONTWRITEBYTECODE=1 -e PYTHONUNBUFFERED=1 \
      -e PYTHONPATH=/repo/src -e OMP_NUM_THREADS=1 -e OPENBLAS_NUM_THREADS=1 -e MKL_NUM_THREADS=1 \
      --mount "type=bind,src=$PWD,dst=/repo,readonly" \
      --mount type=bind,src=/Volumes/RomanSweep/archives,dst=/sweep,readonly -w /repo \
      --entrypoint sh "$image" -c '
        mkdir -p /work/results
        result=0
        python "$@" >&2 || result=$?
        tar -C /work/results -cf - . || exit 1
        exit "$result"
      ' sh "$@" | COPYFILE_DISABLE=1 tar -xf - -C "$dir"
}
if [[ "$mode" == policy ]]; then
    replay "$base/policy" /repo/src/roman_820_policy_replay.py
    bash scripts/run_roman_verification.sh "$base/policy/input" "$run-wfi01-820-policy"
    exit
fi
replay "$base/native" /repo/src/roman_820_verification.py extract "/repo/$base/native"
replay "$base/audit" /repo/src/roman_820_verification.py audit "/repo/$base/native"
bash scripts/run_roman_verification.sh "$base/audit/820" "$run-wfi01-820"
