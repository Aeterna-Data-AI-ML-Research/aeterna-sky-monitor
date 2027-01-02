#!/usr/bin/env bash
# Dashboard launcher for the Sprint B class search. Keeps the science runner unchanged
# and copies the finished Docker volume into a new outputs folder.
set -euo pipefail
cd "$(dirname "$0")/.."
config=${1:?Give a survey plan under configs}
[[ "$config" = configs/*.json && "$config" != *..* && -f "$config" ]]
run=$(date -u +%Y%m%dT%H%M%SZ)
archive=outputs/roman-lmc-class-search
mkdir -p "$archive"
test ! -e "$archive/$run"
bash scripts/run_roman_lmc_class_b.sh "$run" --config "$config"
stage=$(mktemp -d "$PWD/tmp/roman-class-export.XXXXXX")
trap 'rm -rf "$stage"' EXIT
docker run --rm --pull=never --network none --read-only \
  --mount "type=volume,src=roman-classes-$run,dst=/output,readonly" \
  --entrypoint tar sha256:9665fba5e966ddf97c20b23ab5e60f09f3c680f648aabf1b05d49bc8ec462d0c \
  -C /output -cf - . | tar -xf - -C "$stage"
test -f "$stage/summary.json"
mv "$stage" "$archive/$run"
trap - EXIT
echo "$archive/$run"
