#!/usr/bin/env bash
set -euo pipefail
cd "$(dirname "$0")/.."
run=${1:-$(date -u +%Y%m%dT%H%M%SZ)}
mode=${2:-fit}
[[ "$run" =~ ^[0-9]{8}T[0-9]{6}Z$ && "$mode" =~ ^(fit|inventory|seal)$ ]]
image=sha256:9665fba5e966ddf97c20b23ab5e60f09f3c680f648aabf1b05d49bc8ec462d0c

df -h . /System/Volumes/Data
minimum_kib=$((2 * 1024 * 1024))
for volume in . /System/Volumes/Data; do
    free=$(df -Pk "$volume" | awk 'END {print $4}')
    (( free >= minimum_kib )) || { printf 'Insufficient space on %s\n' "$volume" >&2; exit 1; }
done
docker info --format '{{.ServerVersion}} {{.DockerRootDir}}'
[[ $(docker image inspect --format '{{.Id}}' "$image") == "$image" ]]
limits=(--rm --pull never --network none --cpus 1.5 --memory 2g --memory-swap 2g)
docker run "${limits[@]}" --entrypoint sh "$image" -ec 'touch /var/tmp/roman-source-58-preflight'

staging="$PWD/tmp/roman-lmc-source-58-shape/$run"
mkdir -p "$(dirname "$staging")"
if [[ "$mode" == seal ]]; then
    [[ -f "$staging/shape_audit.json" && -f "$staging/README.md" ]]
else
    mkdir "$staging"
fi
docker run "${limits[@]}" --name "roman-source-58-shape-$run" --init --read-only --tmpfs /work:size=192m \
    --mount "type=bind,src=$PWD,dst=/repo,readonly" \
    --mount "type=bind,src=$staging,dst=/results" \
    -e TMPDIR=/work -e HOME=/work -e PYTHONDONTWRITEBYTECODE=1 -e PYTHONHASHSEED=20261213 \
    -e PYTHONUNBUFFERED=1 -e PYTHONPATH=/repo/src -e OMP_NUM_THREADS=1 -e OMP_THREAD_LIMIT=1 \
    -e OPENBLAS_NUM_THREADS=1 -e MKL_NUM_THREADS=1 -e NUMEXPR_NUM_THREADS=1 \
    -e "ROMAN_VALIDATOR_DIGEST=$image" -e "ROMAN_SHAPE_RUN=$run" \
    --entrypoint python "$image" /repo/src/roman_lmc_source_58_shape.py "$mode"
(cd "$staging" && shasum -a 256 -c SHA256SUMS)
if [[ "$mode" != inventory ]]; then
    destination="$PWD/outputs/roman-lmc-source-58-shape/$run"
    mkdir -p "$(dirname "$destination")"
    [[ ! -e "$destination" ]]
    mkdir "$destination"
    while read -r digest filename; do
        COPYFILE_DISABLE=1 cp "$staging/$filename" "$destination/$filename"
    done < "$staging/SHA256SUMS"
    COPYFILE_DISABLE=1 cp "$staging/SHA256SUMS" "$destination/SHA256SUMS"
    (cd "$destination" && shasum -a 256 -c SHA256SUMS)
fi
