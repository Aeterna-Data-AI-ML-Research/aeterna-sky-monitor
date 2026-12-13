#!/usr/bin/env bash
set -euo pipefail
cd "$(dirname "$0")/.."
run=$1
config=$2
image=sha256:9665fba5e966ddf97c20b23ab5e60f09f3c680f648aabf1b05d49bc8ec462d0c
plan=$(python3 - "$config" <<'PY'
import json, re, sys
from pathlib import Path
c = json.loads(Path(sys.argv[1]).read_text())
r = c['phase_a_run']
assert re.fullmatch(r'[0-9]{8}T[0-9]{6}Z', r)
assert c['blind_input'] == f'outputs/roman-known-objects-validation/{r}/phase_a/blind_stage_b'
print(r)
PY
)
phase_a="$PWD/outputs/roman-known-objects-validation/$plan/phase_a"
out="$PWD/outputs/roman-known-objects-validation/$run/phase_b"
results="roman-known-phase-b-$run"
mkdir -p "$(dirname "$out")"
mkdir "$out"
(cd "$phase_a" && shasum -a 256 --check --quiet SHA256SUMS)
cmp "$config" "$phase_a/known_objects_19.json"
docker image inspect "$image" >/dev/null
docker volume inspect "roman-known-phase-a-$plan" >/dev/null
common=(--rm --read-only --pull never --network none --cpus 1.5 --memory 2g --memory-swap 2g
  -e OMP_NUM_THREADS=1 -e OPENBLAS_NUM_THREADS=1 -e MKL_NUM_THREADS=1
  -e ROMAN_CLASS_VARIANT=a2 -e ROMAN_CLASS_VOLUME=1 -e PYTHONHASHSEED=20261213 -e PYTHONDONTWRITEBYTECODE=1
  -e PYTHONPATH=/src:/runner:/schema -e TMPDIR=/result
  --mount "type=bind,src=$PWD/src,dst=/src,readonly"
  --mount "type=bind,src=$PWD/scripts/known_objects_phase_b.py,dst=/runner/known_objects_phase_b.py,readonly"
  --mount "type=bind,src=$PWD/scripts/stage_a_fetch_roman.py,dst=/runner/stage_a_fetch_roman.py,readonly"
  --mount "type=bind,src=$PWD/configs/survey_config.schema.json,dst=/configs/survey_config.schema.json,readonly"
  --mount "type=bind,src=$PWD/configs/lmc_commissioning_m.json,dst=/inputs/survey.json,readonly"
  --mount "type=bind,src=$PWD/$config,dst=/inputs/known_objects.json,readonly"
  --mount "type=bind,src=$phase_a/blind_stage_b,dst=/blind,readonly"
  --mount "type=volume,src=roman-known-phase-a-$plan,dst=/schema,volume-subpath=.schema-dependencies,readonly"
  --mount "type=volume,src=$results,dst=/result")
docker run "${common[@]}" --entrypoint python "$image" /runner/known_objects_phase_b.py blind
docker run "${common[@]}" \
  --mount "type=bind,src=$phase_a/ground_truth_sealed.json,dst=/sealed/truth.json,readonly" \
  --mount "type=bind,src=$phase_a/catalog_receipts.tar,dst=/sealed/catalogs.tar,readonly" \
  --mount "type=bind,src=$phase_a/progress.sqlite3,dst=/sealed/phase_a.sqlite3,readonly" \
  --mount "type=volume,src=roman-known-phase-a-$plan,dst=/phase-a-cache,readonly" \
  --mount "type=bind,src=$PWD/outputs/roman-lmc-class-search/20261213T192505Z,dst=/previous-verification,readonly" \
  --mount "type=bind,src=$PWD/outputs/roman-lmc-class-search/20261213T174013Z,dst=/previous-curves,readonly" \
  --entrypoint python "$image" /runner/known_objects_phase_b.py compare
docker run --rm --read-only --pull never --network none --entrypoint tar \
  --mount "type=volume,src=$results,dst=/result,readonly" \
  "$image" -C /result -cf - blind_scores.json blind_scores.sha256 comparison.csv comparison_details.json quiet_controls.json progress.sqlite3 |
  COPYFILE_DISABLE=1 tar -xf - -C "$out"
find "$out" -type f -name '._*' -delete
[[ $(sqlite3 -readonly "$out/progress.sqlite3" 'PRAGMA integrity_check') == ok ]]
printf 'Run artifacts in %s\n' "$out"
