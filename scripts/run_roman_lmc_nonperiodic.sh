#!/usr/bin/env bash
set -euo pipefail
cd "$(dirname "$0")/.."
case "${1:-scan}" in
  scan) entry=roman_lmc_nonperiodic.py; prefix= ;;
  control) entry=roman_lmc_nonperiodic_control.py; prefix=ogle-control- ;;
  *) printf 'Usage: %s [scan|control]\n' "$0" >&2; exit 2 ;;
esac
run="${prefix}$(date -u +%Y%m%dT%H%M%SZ)"
staging="tmp/roman-lmc-nonperiodic/$run"
archive="outputs/roman-lmc-nonperiodic"
image=sha256:9665fba5e966ddf97c20b23ab5e60f09f3c680f648aabf1b05d49bc8ec462d0c
mkdir -p "$(dirname "$staging")" "$archive"
mkdir "$staging"
docker run --rm --pull=never --init --network none --read-only --cpus 1.5 --memory 2g --memory-swap 2g \
  --tmpfs /output:rw,nosuid,nodev,size=128m --tmpfs /tmp:rw,nosuid,nodev,size=64m \
  -e OMP_NUM_THREADS=1 -e OPENBLAS_NUM_THREADS=1 -e MKL_NUM_THREADS=1 -e NUMEXPR_NUM_THREADS=1 \
  -e PYTHONPATH=/repo/src -e PYTHONDONTWRITEBYTECODE=1 -e PYTHONUNBUFFERED=1 \
  --mount "type=bind,src=$PWD,dst=/repo,readonly" \
  --mount "type=bind,src=$PWD/data,dst=/data,readonly" \
  --mount "type=bind,src=$PWD/tmp/roman-lmc-discovery,dst=/previous,readonly" \
  --mount "type=bind,src=$PWD/tmp/roman-lmc-discovery/fresh-patch,dst=/fresh,readonly" \
  --mount "type=bind,src=$PWD/outputs/roman-lmc-discovery,dst=/evidence,readonly" \
  --mount "type=bind,src=$PWD/outputs/roman-independent-transits/metadata,dst=/metadata,readonly" \
  -w /repo --entrypoint /bin/sh "$image" -ec '
      python "/repo/src/$1"
      cd /output
      sha256sum --quiet -c SHA256SUMS
      tar -cf - .
  ' roman-search "$entry" | COPYFILE_DISABLE=1 tar -xf - -C "$staging"
find "$staging" -type f -name '._*' -delete
(cd "$staging" && shasum -a 256 --check --quiet SHA256SUMS)
mv "$staging" "$archive/$run"
printf '%s\n' "$archive/$run"
