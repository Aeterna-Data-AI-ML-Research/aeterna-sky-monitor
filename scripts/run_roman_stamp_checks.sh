#!/usr/bin/env bash
# Pixel check of stars from a catalog ranking, or of moving objects from a track search.
#   run_roman_stamp_checks.sh RANKING_RUN MAX_MB STAR [STAR ...]      does the change sit on the star?
#   run_roman_stamp_checks.sh TRACK_RUN MAX_MB OBJECT [OBJECT ...]    is a trail at every predicted place? (stage M3)
# Reads only the parts of each image that hold the stars. The first step needs the network; the check is offline.
# The code, rules and lists must be committed, because the result records the commit. For a trial: ALLOW_UNCOMMITTED=1.
set -euo pipefail
cd "$(dirname "$0")/.."
source scripts/code_state.sh
ranking="${1:?Give a run folder name from outputs/roman-catalog-search}"
max_mb="${2:?Give a download limit in MB}"
shift 2
[[ "$ranking" =~ ^[0-9]{8}T[0-9]{6}Z$ && "$max_mb" =~ ^[1-9][0-9]{0,4}$ && $# -ge 1 ]] || { echo 'See the usage note in this script' >&2; exit 1; }
kind=${1:0:1}
for name in "$@"; do [[ "$name" =~ ^$kind[0-9]+\.[0-9]{5}[+-][0-9]+\.[0-9]{5}$ ]] || { echo "Not a star or object name, or a mix of both: $name" >&2; exit 1; }; done
case "$kind" in J) module=roman_stamps ;; M) module=roman_mover_stamps ;; *) echo 'Names start with J or M' >&2; exit 1 ;; esac
source=outputs/roman-catalog-search/$ranking
(cd "$source" && shasum -a 256 --check --quiet SHA256SUMS)
dataset=$(python3 -c 'import json,sys; print(json.load(open(sys.argv[1]))["dataset"])' "$source/summary.json")
stamps=data/roman-datasets/$dataset/stamps/$ranking
code=(src configs/moving_object_pixels_v1.json "configs/datasets/$dataset.json")
code_state "${code[@]}" scripts/run_roman_stamp_checks.sh scripts/code_state.sh
batch=$(date -u +%Y%m%dT%H%M%SZ)
archive=outputs/roman-stamp-checks
s=tmp/roman-stamp-checks/$batch
mkdir -p "$stamps" "$s/result" "$archive"
trap 'rm -rf "$s"' EXIT
export COPYFILE_DISABLE=1
image=sha256:9665fba5e966ddf97c20b23ab5e60f09f3c680f648aabf1b05d49bc8ec462d0c
tar -cf "$s/code.tar" --exclude '._*' "${code[@]}"
limits=(--rm --pull=never -i --init --read-only --cpus 1.5 --memory 2g --memory-swap 2g --cap-drop ALL --security-opt no-new-privileges
        --tmpfs /work:rw,size=500m -w /work -e TMPDIR=/work -e HOME=/work -e OMP_NUM_THREADS=1 -e MKL_NUM_THREADS=1
        -e OPENBLAS_NUM_THREADS=1 -e PYTHONDONTWRITEBYTECODE=1 -e PYTHONPATH=/work/src -e LIMIT="${LIMIT:-}"
        -e BATCH="$batch" -e IMAGE="$image" -e CODE_COMMIT="$code_commit" -e CODE_COMMITTED="$code_committed" -e DATASETS="$dataset" -e RANKING="$ranking" -e STARS="$*" -e MAX_MB="$max_mb")
unpack='tar --no-same-owner --warning=no-unknown-keyword -xf -'
docker run "${limits[@]}" --name roman-stamp-plan --network none -e ROMAN_NETWORK_DISABLED=1 \
    --mount "type=bind,src=$PWD/$source,dst=/ranking,readonly" --entrypoint sh "$image" -ec "$unpack; python src/$module.py plan" \
    < "$s/code.tar" > "$s/plan.json"
if [[ -f "$stamps/plan.json" ]] && ! cmp -s "$s/plan.json" "$stamps/plan.json"; then
  echo "$stamps holds cutouts of a different star list. Move it aside first." >&2; exit 1
fi
cp "$s/plan.json" "$stamps/plan.json"
docker run "${limits[@]}" --name roman-stamp-fetch --mount "type=bind,src=$PWD/$stamps,dst=/stamps" \
    --entrypoint sh "$image" -ec "$unpack; python -u src/$module.py fetch" < "$s/code.tar" >&2
docker run "${limits[@]}" --name roman-stamp-check --network none -e ROMAN_NETWORK_DISABLED=1 \
    --mount "type=bind,src=$PWD/$stamps,dst=/stamps,readonly" --mount "type=bind,src=$PWD/$source,dst=/ranking,readonly" --entrypoint sh "$image" -ec "$unpack
        python -u src/$module.py check >&2; tar -C result -cf - ." < "$s/code.tar" > "$s/result.tar"
tar -xf "$s/result.tar" -C "$s/result"
(cd "$s/result" && shasum -a 256 --check --quiet SHA256SUMS)
test ! -e "$archive/$batch"
mv "$s/result" "$archive/$batch"
echo "$archive/$batch"
