#!/usr/bin/env bash
set -euo pipefail
cd "$(dirname "$0")/.."
stage=${1:?extract, search, vet or diagnose}
case "$stage" in
  extract) parent=none ;;
  search|vet|diagnose) parent=${2:?pass the parent run timestamp}
          [[ $parent =~ ^[0-9]{8}T[0-9]{6}Z$ ]] ;;
  *) exit 2 ;;
esac
run=$(date -u +%Y%m%dT%H%M%SZ)
staging="tmp/roman-lmc-offcenter/$run"
archive="outputs/roman-lmc-offcenter"
mkdir -p "$(dirname "$staging")" "$archive"
mkdir "$staging"
[[ ! -e "$archive/$run" ]]
docker run --rm --pull=never --init --network none --read-only --cpus 1.5 --memory 2g --memory-swap 2g --tmpfs /output:rw,size=192m --tmpfs /tmp:rw,size=64m -e OPENBLAS_NUM_THREADS=1 -e OMP_NUM_THREADS=1 -e MKL_NUM_THREADS=1 -e NUMEXPR_NUM_THREADS=1 -e PYTHONHASHSEED=20261213 -e ROMAN_CLASS_VOLUME=1 -e ROMAN_CLASS_VARIANT=a2 -e PYTHONPATH=/repo/src:/repo/scripts -e PYTHONDONTWRITEBYTECODE=1 -e PYTHONUNBUFFERED=1 -v "$PWD:/repo:ro" -v "$PWD/data:/data:ro" -v "$PWD/data/lmc-sample:/discovery-data:ro" -v "$PWD/tmp/roman-lmc-discovery:/previous:ro" -v "$PWD/outputs/roman-lmc-discovery:/evidence:ro" -v "$PWD/outputs/roman-lmc-holdout/20261211T044638Z:/original:ro" -v "$PWD/tmp/roman-lmc-holdout/20261211T044638Z/micro-stamps:/native:ro" -w /repo --entrypoint /bin/sh sha256:9665fba5e966ddf97c20b23ab5e60f09f3c680f648aabf1b05d49bc8ec462d0c -ec '
   python /repo/src/roman_lmc_offcenter.py "$1" "$2" >&2
   cd /output
   sha256sum -c --quiet SHA256SUMS
   tar -cf - .
' roman-offcenter "$stage" "$parent" | COPYFILE_DISABLE=1 tar -xf - -C "$staging"
(cd "$staging" && shasum -a 256 --check --quiet SHA256SUMS && [[ $(sqlite3 -readonly progress.sqlite3 "PRAGMA integrity_check; PRAGMA foreign_key_check;") == ok ]])
mv "$staging" "$archive/$run"
echo "$archive/$run"
