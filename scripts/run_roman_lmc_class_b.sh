#!/usr/bin/env bash
set -euo pipefail
cd "$(dirname "$0")/.."
if [[ ${1:-} == --config ]]; then
  run=$(date -u +%Y%m%dT%H%M%SZ)
else
  run=${1:?Pass a UTC run ID or --config}
  shift
fi
[[ "$run" =~ ^[0-9]{8}T[0-9]{6}Z$ && ${1:-} == --config && $# == 2 ]]
config=$2
config=${config#"$PWD"/}
[[ "$config" = configs/*.json && "$config" != *..* ]]
if python3 -c 'import json,sys; sys.exit(json.load(open(sys.argv[1])).get("validation") != "roman_known_objects_19")' "$config"; then
  exec bash scripts/run_roman_known_objects_phase_b.sh "$run" "$config"
fi
image=sha256:9665fba5e966ddf97c20b23ab5e60f09f3c680f648aabf1b05d49bc8ec462d0c
schema_image=sha256:8c55677e2dd29ae4d8fdbcf1c9bfe6be4b9e0ff696ea999a835db57f3bc9017b
export ROMAN_CLASS_VOLUME=1
storage=/Volumes/RomanSweep
[[ -d "$storage/archives" ]]
mount_plan=$(python3 - "$config" "$PWD" "$storage" <<'PY'
import json, sys
from pathlib import Path
plan = json.loads(Path(sys.argv[1]).read_text())['stage_b']['mounts']
for mount, relative in sorted(plan.items()):
    p = Path(relative)
    if p.is_absolute() or '..' in p.parts or ',' in relative or '/' in mount or ',' in mount:
        raise ValueError('Unsafe mount in survey config')
    if p.parts[0] in ('roman-sweep','roman-work'):
        path = Path(sys.argv[3], 'archives' if p.parts[0]=='roman-sweep' else 'work', *p.parts[1:])
    else:
        path = Path(sys.argv[2], p)
    if not path.is_dir():
        raise FileNotFoundError(path)
    print(f'type=bind,src={path},dst=/{mount},readonly')
PY
)
mounts=()
while IFS= read -r line; do mounts+=(--mount "$line"); done <<< "$mount_plan"
docker image inspect "$image" >/dev/null
docker image inspect "$schema_image" >/dev/null
volume=roman-classes-$run
# The science image is unchanged. Provision only the pinned schema packages from the local protocol image.
docker run --pull never --rm --read-only --network none --cpus 1.5 --memory 2g --memory-swap 2g \
  --mount "type=volume,src=$volume,dst=/output" \
  --entrypoint /bin/sh "$schema_image" -ec '
    mkdir /output/.schema-dependencies
    cd /usr/local/lib/python3.12/site-packages
    tar -cf - jsonschema jsonschema-4.25.1.dist-info jsonschema_specifications \
      jsonschema_specifications-2025.9.1.dist-info referencing referencing-0.36.2.dist-info \
      rpds rpds_py-0.27.1.dist-info | tar -xf - -C /output/.schema-dependencies
  '
docker run --pull never --rm --init --read-only --network none --cpus 1.5 --memory 2g --memory-swap 2g \
  -e OMP_NUM_THREADS=1 -e OPENBLAS_NUM_THREADS=1 -e MKL_NUM_THREADS=1 \
  -e ROMAN_CLASS_VARIANT=a2 -e ROMAN_CLASS_VOLUME=1 -e PYTHONHASHSEED=20261213 \
  -e PYTHONPATH=/repo/src:/repo/scripts:/output/.schema-dependencies -e PYTHONDONTWRITEBYTECODE=1 -e PYTHONUNBUFFERED=1 \
  -e "ROMAN_SCHEMA_DEPENDENCY_IMAGE=$schema_image" \
  -e TMPDIR=/output -e XDG_CACHE_HOME=/output/.cache \
  --mount "type=bind,src=$PWD,dst=/repo,readonly" \
  --mount "type=bind,src=$storage/archives,dst=/roman-sweep,readonly" \
  --mount "type=volume,src=$volume,dst=/output" \
  "${mounts[@]}" --workdir /repo --entrypoint python "$image" \
  /repo/src/roman_lmc_class_b.py --config "$config"
