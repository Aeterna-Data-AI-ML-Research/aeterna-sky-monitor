#!/usr/bin/env bash
set -euo pipefail

export COPYFILE_DISABLE=1
cache=tmp/roman-verification/sprint8
nine=tmp/roman-verification/sprint9/20261218T145904Z-sprint9
ten=tmp/roman-verification/sprint10/20261218T150938Z-sprint10
eleven=tmp/roman-verification/sprint11/20261218T152906Z-sprint11
twelve=tmp/roman-verification/sprint12/20261218T161927Z-sprint12
s=tmp/roman-verification/sprint13
mkdir -p "$s"
image=sha256:9665fba5e966ddf97c20b23ab5e60f09f3c680f648aabf1b05d49bc8ec462d0c
old=tmp/roman-verification/sprint7
batch=20261218T163449Z-sprint13
s="$s/$batch"
mkdir -p "$s"
run13() {
  docker run --rm --pull=never -i --init --read-only --network none --cpus 1.5 --memory 2g --memory-swap 2g --tmpfs /work:rw,exec,size=900m -w /work -e TMPDIR=/work -e HOME=/work -e ROMAN_NETWORK_DISABLED=1 -e OMP_NUM_THREADS=1 -e MKL_NUM_THREADS=1 -e NUMEXPR_NUM_THREADS=1 -e OPENBLAS_NUM_THREADS=1 -e PYTHONHASHSEED=20261213 -e PYTHONDONTWRITEBYTECODE=1 -e PYTHONPATH=/work/src:/work -e ROMAN_CLASS_VOLUME=1 --entrypoint sh -e BATCH="$batch" -e ROMAN_VALIDATOR_DIGEST="$image" -e IMAGE="$image" "$image" -ec "tar --ignore-zeros -xf -
$1"
}

s6=tmp/roman-verification/sprint6

inputs() {
 cat "$old/src.tar" "$cache/audit.tar" "$nine/summary.tar" "$ten/report.tar" "$ten/header.tar" "$s6/headers.tar" "$eleven/support.tar" "$eleven/overlap.tar" "$eleven/report.tar" "$twelve/support.tar" "$twelve/report.tar" "$s/support.tar"
}

echo "c000a5031c9d6ebba89749b01b40c2e6becde05d49ecdcdfab633222c0d66f62  $s/fetch.tar" | shasum -a 256 --check --quiet
echo "006b4c241c119d48ea73f4c8116981497daf26bf60422e40df5ce1ba2411d4b7  $s/support.tar" | shasum -a 256 --check --quiet
saved=outputs/roman-verification/$batch
(cd "$saved" && shasum -a 256 --check --quiet SHA256SUMS)
(
 inputs
 cat "$s/fetch.tar"
 tar --format=ustar -cf - -C "$saved" code localization.csv leakage.csv modes.json harmonics.json physics.json
) | run13 'for dir in out sprint8 sprint9 sprint11 sprint12 sprint13; do (cd "$dir" && sha256sum -c --quiet SHA256SUMS); done
for job in spatial physics modes harmonics; do
  python "code/$job.py" "$job"
  (cd sprint13 && sha256sum -c --quiet SHA256SUMS)
done
for f in localization.csv leakage.csv modes.json harmonics.json physics.json; do cmp "$f" "sprint13/$f"; done
echo "Offline replay matched both PSFs, leakage, period search, radial-mode tests and distance calculations"'

