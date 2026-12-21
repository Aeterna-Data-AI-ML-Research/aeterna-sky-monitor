#!/usr/bin/env bash
set -euo pipefail

export COPYFILE_DISABLE=1
cache=tmp/roman-verification/sprint8
nine=tmp/roman-verification/sprint9/20261218T145904Z-sprint9
ten=tmp/roman-verification/sprint10/20261218T150938Z-sprint10
eleven=tmp/roman-verification/sprint11/20261218T152906Z-sprint11
s=tmp/roman-verification/sprint12
mkdir -p "$s"
image=sha256:9665fba5e966ddf97c20b23ab5e60f09f3c680f648aabf1b05d49bc8ec462d0c
old=tmp/roman-verification/sprint7
batch=20261218T161927Z-sprint12
s="$s/$batch"
mkdir -p "$s"
run12() {
  local net=$1
  shift
  docker run --rm --pull=never -i --init --read-only --network "$net" --cpus 1.5 --memory 2g --memory-swap 2g --tmpfs /work:rw,exec,size=900m -w /work -e TMPDIR=/work -e HOME=/work -e ROMAN_NETWORK_DISABLED="$([[ $net == none ]] && echo 1 || echo 0)" -e OMP_NUM_THREADS=1 -e MKL_NUM_THREADS=1 -e NUMEXPR_NUM_THREADS=1 -e OPENBLAS_NUM_THREADS=1 -e PYTHONHASHSEED=20261213 -e PYTHONDONTWRITEBYTECODE=1 -e PYTHONPATH=/work/src:/work -e ROMAN_CLASS_VOLUME=1 -e PLAN_SHA="${PLAN_SHA:-}" -e COMMIT="${COMMIT:-}" ${local_bind:-} --entrypoint sh -e BATCH="$batch" -e ROMAN_VALIDATOR_DIGEST="$image" -e IMAGE="$image" "$image" -ec "tar --ignore-zeros -xf -
$1"
}

s2=tmp/roman-verification/sprint2-inputs
s6=tmp/roman-verification/sprint6

inputs() {
 cat "$old/src.tar" "$cache/audit.tar" "$nine/summary.tar" "$ten/report.tar" "$ten/header.tar" "$s6/headers.tar" "$eleven/support.tar" "$eleven/overlap.tar" "$eleven/report.tar" "$s/support.tar"
}

# Replay the sealed acquisition and science offline. Keep all writes in /work.
saved=outputs/roman-verification/$batch
(cd "$saved" && shasum -a 256 --check --quiet SHA256SUMS)
PLAN_SHA=b056cbd8b5165952b270177f3755fba52c22544d830dbb9c82b6e2c0a9864116
(
 inputs
 tar --format=ustar -cf - -C "$saved" code/measure.py code/stats.py plan.json stamps.tar fetch.json combined.csv new_visits.csv comparison.json
) | run12 none 'mkdir sprint12
mv plan.json fetch.json sprint12/
tar -xf stamps.tar -C sprint12
for dir in out sprint8 sprint9 sprint11; do (cd "$dir" && sha256sum -c --quiet SHA256SUMS); done
python -u code/measure.py measure
python -u code/stats.py stats
(cd sprint12 && sha256sum -c --quiet SHA256SUMS)
for f in combined.csv new_visits.csv comparison.json; do cmp "$f" "sprint12/$f"; done
echo "Offline replay matched archived results"'

