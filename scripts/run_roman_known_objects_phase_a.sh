#!/usr/bin/env bash
set -euo pipefail
cd "$(dirname "$0")/.."
stage=${1:?Supply a Phase A stage}
run=${2:?Supply a UTC run identifier}
[[ "$run" =~ ^[0-9]{8}T[0-9]{6}Z$ ]]
case "$stage" in
  plan|probe|acquire|controls|catalogs|calibrate) network=bridge;;
  photometry|local|status|bundle|export) network=none;;
  *) exit 2;;
esac
science=sha256:9665fba5e966ddf97c20b23ab5e60f09f3c680f648aabf1b05d49bc8ec462d0c
schema=sha256:8c55677e2dd29ae4d8fdbcf1c9bfe6be4b9e0ff696ea999a835db57f3bc9017b
volume="roman-known-phase-a-$run"
docker image inspect "$science" "$schema" >/dev/null
if [[ "$stage" == export ]]; then
  parent="outputs/roman-known-objects-validation/$run"
  [[ ! -e "$parent/phase_a" && ! -e "$parent/.phase_a-export" ]]
  mkdir -p "$parent/.phase_a-export"
  docker run --pull never --rm --read-only --network none --cpus 1.5 --memory 2g --memory-swap 2g \
    --mount "type=volume,src=$volume,dst=/output,readonly" --entrypoint /bin/sh "$schema" -ec '
      cd /output/bundle
      test -s SHA256SUMS
      tar -cf - .
    ' | COPYFILE_DISABLE=1 tar -xf - -C "$parent/.phase_a-export"
  find "$parent/.phase_a-export" -type f -name '._*' -delete
  (cd "$parent/.phase_a-export" && shasum -a 256 --check --quiet SHA256SUMS)
  [[ "$(sqlite3 -readonly "$parent/.phase_a-export/progress.sqlite3" 'PRAGMA integrity_check')" == ok ]]
  mv "$parent/.phase_a-export" "$parent/phase_a"
  cp "$parent/phase_a/known_objects_19.json" configs/known_objects_19.json
  cat "$parent/phase_a/status.csv"
  du -sh "$parent/phase_a"
  exit 0
fi
docker run --pull never --rm --read-only --network none --cpus 1.5 --memory 2g --memory-swap 2g \
  --mount "type=volume,src=$volume,dst=/output" --entrypoint /bin/sh "$schema" -ec '
    if test ! -d /output/.schema-dependencies; then
      mkdir /output/.schema-installing
      cd /usr/local/lib/python3.12/site-packages
      tar -cf - jsonschema jsonschema_specifications referencing rpds | tar -xf - -C /output/.schema-installing
      mv /output/.schema-installing /output/.schema-dependencies
    fi
  '
docker run --pull never --rm --init --read-only --network "$network" --cpus 1.5 --memory 2g --memory-swap 2g \
  --name "$volume-$stage" -e OMP_NUM_THREADS=1 -e OPENBLAS_NUM_THREADS=1 -e MKL_NUM_THREADS=1 \
  -e ROMAN_CLASS_VARIANT=a2 -e ROMAN_CLASS_VOLUME=1 -e PYTHONHASHSEED=20261213 \
  -e PYTHONDONTWRITEBYTECODE=1 -e PYTHONUNBUFFERED=1 \
  -e PYTHONPATH=/repo/scripts:/repo/src:/output/.schema-dependencies -e TMPDIR=/output \
  --mount "type=bind,src=$PWD,dst=/repo,readonly" \
  --mount "type=bind,src=/Volumes/RomanSweep,dst=/roman-sweep,readonly" \
  --mount "type=volume,src=$volume,dst=/output" \
  --workdir /repo --entrypoint python "$science" /repo/scripts/known_objects_phase_a.py "$stage" --run "$run"
