#!/usr/bin/env bash
set -euo pipefail

export COPYFILE_DISABLE=1
cache=tmp/roman-verification/sprint8
nine=tmp/roman-verification/sprint9/20261218T145904Z-sprint9
ten=tmp/roman-verification/sprint10/20261218T150938Z-sprint10
s=tmp/roman-verification/sprint11
mkdir -p "$s"
image=sha256:9665fba5e966ddf97c20b23ab5e60f09f3c680f648aabf1b05d49bc8ec462d0c
old=tmp/roman-verification/sprint7
batch=20261218T152906Z-sprint11
s="$s/$batch"
mkdir -p "$s"
run11() {
  local net=$1
  shift
  docker run --rm --pull=never -i --init --read-only --network "$net" --cpus 1.5 --memory 2g --memory-swap 2g --tmpfs /work:rw,exec,size=900m -w /work -e TMPDIR=/work -e HOME=/work -e ROMAN_NETWORK_DISABLED="$([[ $net == none ]] && echo 1 || echo 0)" -e OMP_NUM_THREADS=1 -e MKL_NUM_THREADS=1 -e NUMEXPR_NUM_THREADS=1 -e OPENBLAS_NUM_THREADS=1 -e PYTHONHASHSEED=20261213 -e PYTHONDONTWRITEBYTECODE=1 -e PYTHONPATH=/work/src:/work -e ROMAN_CLASS_VOLUME=1 -e PLAN_SHA="${PLAN_SHA:-}" -e COMMIT="${COMMIT:-}" --entrypoint sh -e BATCH="$batch" -e ROMAN_VALIDATOR_DIGEST="$image" -e IMAGE="$image" "$image" -ec "tar --ignore-zeros -xf -
$1"
}

s6=tmp/roman-verification/sprint6

inputs() {
 cat "$old/src.tar" "$cache/audit.tar" "$nine/summary.tar" "$ten/report.tar" "$ten/header.tar" "$s6/headers.tar" "$s/support.tar" "$s/overlap.tar"
}
plan=docs/protocols/WFI09-2986_SPRINT11_PREREGISTRATION.json
COMMIT=a45a603d693b950b48dbb8cc4ef50f0599942fae
PLAN_SHA=$(shasum -a 256 "$plan" | cut -d ' ' -f1)
[[ $(git show "$COMMIT:$plan" | shasum -a 256 | cut -d ' ' -f1) == "$PLAN_SHA" ]]
shasum -a 256 -c "$plan.sha256"

# Replay only. Keep new SQLite writes in an isolated tmpfs. No network or tier changes.
saved=outputs/roman-verification/$batch
(cd "$saved" && shasum -a 256 --check --quiet SHA256SUMS)
(
  inputs
  tar --format=ustar -cf - -C "$saved" code/analyze.py stamps fetch.json preregistration.json test.json visits.csv
) | run11 none 'mkdir sprint11
mv stamps fetch.json preregistration.json sprint11/
for dir in out sprint8 sprint9; do (cd "$dir" && sha256sum -c --quiet SHA256SUMS); done
python -u code/analyze.py analyze
(cd sprint11 && sha256sum -c --quiet SHA256SUMS)
cmp visits.csv sprint11/visits.csv
cmp test.json sprint11/test.json
echo "Offline replay matched both archived tables"'

