#!/usr/bin/env bash
# Build once. Only the validator and protocol are included, never the science archive.
set -euo pipefail
cd "$(dirname "$0")/.."
image=roman-verification:2026.4
if [[ ${1:-} == build ]]; then
    COPYFILE_DISABLE=1 tar --format=ustar -cf - docs/protocols/{Dockerfile,requirements.txt,gate_schema.json} \
        src/{progress,roman_verification,roman_block_null}.py tests/test_roman_verification.py |
        docker build --file docs/protocols/Dockerfile -t "$image" -
    exit
fi
digest=$(docker image inspect --format '{{.Id}}' "$image")
limits=(--rm --init --read-only --network none --cpus 1.5 --memory 2g --memory-swap 2g
        --tmpfs /work:size=64m -e TMPDIR=/work -e PYTHONPATH=/app/src -e ROMAN_VALIDATOR_DIGEST="$digest"
        -e ROMAN_NETWORK_DISABLED=1)
if [[ ${1:-} == test ]]; then
    exec docker run "${limits[@]}" --entrypoint python "$digest" -m unittest discover -s /app/tests -v
fi
if [[ $# != 2 || ! -d "$1" || ! "$2" =~ ^[a-zA-Z0-9][a-zA-Z0-9_-]*$ ]]; then
    echo "Usage: $0 build | test | INPUT_DIRECTORY NEW_RUN_ID" >&2
    exit 2
fi
source_path=$(cd "$1" && pwd -P)
base="$PWD/tmp/roman-verification"
mkdir -p "$base"
mkdir "$base/$2" || { echo "Use a new run ID" >&2; exit 1; }
# Keep SQLite and the read-after-write check on a Linux filesystem. Export
# completed files (including failure diagnostics) in one pass to the Mac.
docker run "${limits[@]}" --mount "type=bind,src=$source_path,dst=/input,readonly" \
    --entrypoint sh "$digest" -c '
        rc=0
        python /app/src/roman_verification.py /input /work/result >&2 || rc=$?
        tar -C /work/result -cf - . || exit 1
        exit "$rc"
    ' | COPYFILE_DISABLE=1 tar -xf - -C "$base/$2"
(cd "$base/$2" && shasum -a 256 --check SHA256SUMS)
printf 'Verified %s\n' "$base/$2"
