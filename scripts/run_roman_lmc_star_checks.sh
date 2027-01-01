#!/usr/bin/env bash
# Exploratory pixel checks on chosen ranked stars. Offline, read-only inputs, no image pulls.
# Options: --stars WFI09-243430,WFI09-244831 --window-minutes --controls
# WFI03-80941 also needs SWEEP, the archives folder of the mounted roman-lmc-17det disk image.
# The code must be committed, because the result records the commit. For a trial: ALLOW_UNCOMMITTED=1.
set -euo pipefail
cd "$(dirname "$0")/.."
source scripts/code_state.sh
code_state src scripts/run_roman_lmc_star_checks.sh scripts/code_state.sh
sweep=${SWEEP:-/Volumes/RomanSweep/archives}
mounts=()
if [[ "$*" == *80941* ]]; then
    head -c 1 "$sweep/20261211T134603Z/SHA256SUMS" >/dev/null || { echo "Cannot read $sweep" >&2; exit 1; }
    mounts=(-v "$sweep:/sweep:ro")
fi
batch=$(date -u +%Y%m%dT%H%M%SZ)
archive=outputs/roman-lmc-star-checks
s=tmp/roman-lmc-star-checks/$batch
mkdir -p "$s/result" "$archive"
trap 'rm -rf "$s"' EXIT
export COPYFILE_DISABLE=1
image=sha256:9665fba5e966ddf97c20b23ab5e60f09f3c680f648aabf1b05d49bc8ec462d0c
docker run --rm --name roman-lmc-star-checks --pull=never --init --read-only --network none --cpus 1.5 --memory 2g --memory-swap 2g \
    --cap-drop ALL --security-opt no-new-privileges \
    --tmpfs /work:rw,size=100m -w /work -e TMPDIR=/work -e HOME=/work -e ROMAN_NETWORK_DISABLED=1 \
    -e OMP_NUM_THREADS=1 -e MKL_NUM_THREADS=1 -e NUMEXPR_NUM_THREADS=1 -e OPENBLAS_NUM_THREADS=1 \
    -e PYTHONHASHSEED=0 -e PYTHONDONTWRITEBYTECODE=1 -e PYTHONPATH=/work/src \
    -e RANKING="${RANKING:-}" \
    -e CODE_COMMIT="$code_commit" -e CODE_COMMITTED="$code_committed" \
    -v "$PWD/src:/work/src:ro" -v "$PWD/outputs:/work/outputs:ro" ${mounts[@]+"${mounts[@]}"} \
    -v "$PWD/tmp/roman-lmc-holdout:/work/tmp/roman-lmc-holdout:ro" \
    -v "$PWD/tmp/roman-lmc-discovery:/work/tmp/roman-lmc-discovery:ro" \
    -v "$PWD/data/lmc-sample:/work/data/lmc-sample:ro" \
    --entrypoint sh "$image" -ec '
        python -u src/roman_lmc_star_checks.py "$@" >&2
        tar -C result -cf - .
    ' sh "$@" > "$s/result.tar"
tar -xf "$s/result.tar" -C "$s/result"
(cd "$s/result" && shasum -a 256 --check --quiet SHA256SUMS)
test ! -e "$archive/$batch"
mv "$s/result" "$archive/$batch"
echo "$archive/$batch"
