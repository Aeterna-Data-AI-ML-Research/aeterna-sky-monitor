#!/usr/bin/env bash
set -euo pipefail
cd "$(dirname "$0")/.."
stage=${1:?Supply dry, diagnostics, report or export}
run=${2:?Supply a UTC run ID}
[[ "$run" =~ ^[0-9]{8}T[0-9]{6}Z$ ]]
export ROMAN_CLASS_VOLUME=1
image=sha256:9665fba5e966ddf97c20b23ab5e60f09f3c680f648aabf1b05d49bc8ec462d0c
volume="roman-classes-$run"
common=(--pull never --rm --init --read-only --network none --cpus 1.5 --memory 2g --memory-swap 2g
  -e OMP_NUM_THREADS=1 -e OPENBLAS_NUM_THREADS=1 -e MKL_NUM_THREADS=1
  -e ROMAN_CLASS_VOLUME=1 -e ROMAN_CLASS_VARIANT=a4 -e PYTHONHASHSEED=20261213
  -e TMPDIR=/output -e XDG_CACHE_HOME=/output/.cache
  -e PYTHONDONTWRITEBYTECODE=1 -e PYTHONUNBUFFERED=1 -e PYTHONPATH=/repo/src)
if [[ "$stage" == export ]]; then
  destination="$PWD/outputs/roman-lmc-class-search/$run"
  [[ ! -e "$destination" ]]
  work="$PWD/tmp/roman-lmc-class-search/$run"
  mkdir -p "$work" "$(dirname "$destination")"
  staged=$(mktemp -d "$work/archive-XXXXXXXX")
  docker volume inspect "$volume" >/dev/null
  docker run "${common[@]}" --mount "type=volume,src=$volume,dst=/output,readonly" \
    --workdir /output --entrypoint tar "$image" -cf - --exclude=.cache . | tar -xf - -C "$staged"
  (
    cd "$staged"
    [[ -s README.md && -s release_preflight.json && -s diagnostics.json ]]
    [[ "$(sqlite3 -readonly progress.sqlite3 'PRAGMA integrity_check; PRAGMA foreign_key_check;')" == ok ]]
    shasum -a 256 -- *.json *.csv README.md progress.sqlite3 > SHA256SUMS
    shasum -a 256 --check --quiet SHA256SUMS
  )
  mv "$staged" "$destination"
  printf 'Verified %s\n' "$destination"
  exit
fi
case "$stage" in dry|diagnostics|report) ;; *) exit 2 ;; esac
[[ -d /Volumes/RomanSweep/archives ]]
docker image inspect "$image" >/dev/null
docker run "${common[@]}" \
  --mount "type=bind,src=$PWD,dst=/repo,readonly" \
  --mount "type=bind,src=/Volumes/RomanSweep/archives,dst=/roman-sweep,readonly" \
  --mount "type=bind,src=$PWD/data,dst=/data,readonly" \
  --mount "type=bind,src=$PWD/outputs/roman-lmc-discovery,dst=/evidence,readonly" \
  --mount "type=bind,src=$PWD/tmp/roman-lmc-discovery,dst=/previous,readonly" \
  --mount "type=bind,src=$PWD/outputs/roman-independent-transits/metadata,dst=/metadata,readonly" \
  --mount "type=volume,src=$volume,dst=/output" \
  --entrypoint python "$image" /repo/src/roman_lmc_class_a4_run.py "$stage"
