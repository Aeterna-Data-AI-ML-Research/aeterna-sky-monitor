#!/usr/bin/env bash
set -euo pipefail
cd "$(dirname "$0")/.."
run=${1:?Supply a UTC run ID}
[[ "$run" =~ ^[0-9]{8}T[0-9]{6}Z$ ]]
stage="$PWD/tmp/roman-lmc-pair-audit/$run"
out="$PWD/outputs/roman-lmc-pair-audit/$run"
[[ ! -e "$out" ]]
docker volume inspect "roman-two-$run" >/dev/null
mkdir -p "$stage" "$(dirname "$out")"
dest=$(mktemp -d "$stage/verified-XXXXXXXX")
bash scripts/run_roman_lmc_pair_audit.sh export "$run" | COPYFILE_DISABLE=1 tar -xf - -C "$dest"
(cd "$dest" && shasum -a 256 --check --quiet SHA256SUMS)
mv "$dest" "$out"
printf 'Verified %s\n' "$out"
