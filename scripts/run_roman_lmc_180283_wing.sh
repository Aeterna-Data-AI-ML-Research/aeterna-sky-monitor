#!/usr/bin/env bash
set -euo pipefail
cd "$(dirname "$0")/.."

case "${1:-}" in
  wing) entry=roman_lmc_180283_wing_followup.py; prefix= ;;
  cadence) entry=roman_lmc_180283_cadence.py; prefix=cadence- ;;
  *) printf 'Usage: %s {wing|cadence}\n' "$0" >&2; exit 2 ;;
esac

run="${prefix}$(date -u +%Y%m%dT%H%M%SZ)"
staging="tmp/roman-180283-wing"
archive="outputs/roman-180283-wing"
parent="outputs/roman-180283-verification/20261213T232155Z"
image=sha256:9665fba5e966ddf97c20b23ab5e60f09f3c680f648aabf1b05d49bc8ec462d0c
schema_volume=roman-known-phase-a-20261213T205947Z

mkdir -p "$staging" "$archive"
[[ ! -e "$archive/$run" ]]
mkdir "$staging/$run"
docker run --rm --pull=never --init --network none --read-only \
  --cpus 1.5 --memory 2g --memory-swap 2g \
  --tmpfs /work:rw,nosuid,nodev,size=192m --tmpfs /tmp:rw,nosuid,nodev,size=64m \
  -e OMP_NUM_THREADS=1 -e OPENBLAS_NUM_THREADS=1 -e MKL_NUM_THREADS=1 -e NUMEXPR_NUM_THREADS=1 \
  -e PYTHONDONTWRITEBYTECODE=1 -e PYTHONHASHSEED=0 -e "ROMAN_VALIDATOR_DIGEST=$image" \
  -e "PYTHONPATH=/repo/src:/schema:/repo/$parent" \
  --mount "type=bind,src=$PWD,dst=/repo,readonly" \
  --mount "type=volume,src=$schema_volume,dst=/schema,volume-subpath=.schema-dependencies,readonly" \
  -w /repo --entrypoint /bin/sh "$image" -ec '
    (cd "$1" && sha256sum --quiet -c SHA256SUMS)
    python "/repo/src/$2"
    cd /work/results
    sha256sum --quiet -c SHA256SUMS
    tar -cf - .
  ' roman-replay "$parent" "$entry" | COPYFILE_DISABLE=1 tar -xf - -C "$staging/$run"
find "$staging/$run" -type f -name '._*' -delete
(cd "$staging/$run" && shasum -a 256 --check --quiet SHA256SUMS)
mv "$staging/$run" "$archive/$run"
printf '%s\n' "$archive/$run"
