#!/usr/bin/env bash
# Catalog search around ranked stars. Sends positions only. Downloads no ASDF files.
# Options: star names such as WFI09-243430. RANKING may name one sealed ranking folder.
set -euo pipefail
cd "$(dirname "$0")/.."
source scripts/code_state.sh
code_state src scripts/run_roman_lmc_star_check_catalogs.sh scripts/code_state.sh
batch=$(date -u +%Y%m%dT%H%M%SZ)
archive=outputs/roman-lmc-star-check-catalogs
s=tmp/roman-lmc-star-check-catalogs/$batch
mkdir -p "$s/result" "$archive"
trap 'rm -rf "$s"' EXIT
export COPYFILE_DISABLE=1
image=sha256:9665fba5e966ddf97c20b23ab5e60f09f3c680f648aabf1b05d49bc8ec462d0c
docker run --rm --name roman-lmc-star-check-catalogs --pull=never --init --read-only --network bridge \
    --cpus 1.5 --memory 2g --memory-swap 2g \
    --cap-drop ALL --security-opt no-new-privileges \
    --tmpfs /work:rw,size=100m -w /work -e TMPDIR=/work -e HOME=/work \
    -e OMP_NUM_THREADS=1 -e MKL_NUM_THREADS=1 -e NUMEXPR_NUM_THREADS=1 -e OPENBLAS_NUM_THREADS=1 \
    -e PYTHONHASHSEED=0 -e PYTHONDONTWRITEBYTECODE=1 -e PYTHONPATH=/work/src \
    -e RANKING="${RANKING:-}" \
    -e CODE_COMMIT="$code_commit" -e CODE_COMMITTED="$code_committed" \
    -v "$PWD/src:/work/src:ro" -v "$PWD/outputs:/work/outputs:ro" \
    --entrypoint sh "$image" -ec '
        python -u src/roman_lmc_star_checks_catalogs.py "$@" >&2
        tar -C result -cf - .
    ' sh "$@" > "$s/result.tar"
tar -xf "$s/result.tar" -C "$s/result"
(cd "$s/result" && shasum -a 256 --check --quiet SHA256SUMS)
test ! -e "$archive/$batch"
mv "$s/result" "$archive/$batch"
echo "$archive/$batch"
