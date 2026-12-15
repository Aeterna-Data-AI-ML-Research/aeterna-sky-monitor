#!/usr/bin/env bash
set -euo pipefail
cd "$(dirname "$0")/.."
parent=${1:?Pass the vetting run timestamp}
mode=${2:-primary}
[[ "$mode" == primary || "$mode" == gaia-mirror ]]
[[ $parent =~ ^[0-9]{8}T[0-9]{6}Z$ ]]
run=$(date -u +%Y%m%dT%H%M%SZ)
archive=outputs/roman-lmc-offcenter
staging=tmp/roman-lmc-offcenter/$run
[[ -f "$archive/$parent/followup.json" && ! -e "$archive/$run" ]]
mkdir -p tmp/roman-lmc-offcenter
mkdir "$staging"
docker run --rm --init --pull=never --network bridge --read-only --cpus 1.5 --memory 2g --memory-swap 2g \
  --tmpfs /output:rw,size=96m --tmpfs /tmp:rw,size=64m \
  -e OPENBLAS_NUM_THREADS=1 -e OMP_NUM_THREADS=1 -e MKL_NUM_THREADS=1 -e NUMEXPR_NUM_THREADS=1 \
  -e PYTHONDONTWRITEBYTECODE=1 -e PYTHONPATH=/src \
  -v "$PWD/src:/src:ro" -v "$PWD/$archive/$parent:/vet:ro" \
  --entrypoint /bin/sh sha256:9665fba5e966ddf97c20b23ab5e60f09f3c680f648aabf1b05d49bc8ec462d0c -ec '
  python /src/roman_lmc_offcenter_catalogs.py "$1" >&2
  cd /output
  sha256sum --quiet -c SHA256SUMS
  tar -cf - .
' roman-catalogs "$mode" | COPYFILE_DISABLE=1 tar -xf - -C "$staging"
(cd "$staging" && shasum -a 256 --check --quiet SHA256SUMS && [[ $(sqlite3 -readonly progress.sqlite3 "PRAGMA integrity_check; PRAGMA foreign_key_check;") == ok ]])
mv "$staging" "$archive/$run"
echo "$archive/$run"
