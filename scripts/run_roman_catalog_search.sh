#!/usr/bin/env bash
# Offline search of official catalogs that scripts/fetch_roman_products.py downloaded. Opens no images.
#   run_roman_catalog_search.sh rank 1098-f129-wfi09-a          one long series: ranking, and a test of the few-visit method
#   run_roman_catalog_search.sh few-visit FIELD-f087 FIELD-f106 ...   frozen few-visit search over one or more lists
#   run_roman_catalog_search.sh movers 1083-f106-wfi09-a         moving objects in a series with fixed pointing
#   TRACKS=configs/tracks-NAME.json run_roman_catalog_search.sh movers-again 1083-f158-wfi09-a ...   frozen tracks in unseen series
# Every catalog of a list must be present. Only for a first look at a new field: ALLOW_PARTIAL=1 with rank.
# The code, rules and lists must be committed, because the result records the commit. For a trial: ALLOW_UNCOMMITTED=1.
set -euo pipefail
cd "$(dirname "$0")/.."
source scripts/code_state.sh
mode="${1:?Choose rank, few-visit, movers or movers-again}"
shift
case "$mode" in
  rank) module=roman_catalog_ranking; [[ $# == 1 ]] || { echo 'rank takes one dataset' >&2; exit 1; } ;;
  few-visit) module=roman_few_visit; [[ $# -ge 1 ]] || { echo 'few-visit takes one or more datasets' >&2; exit 1; } ;;
  movers) module=roman_movers; [[ $# == 1 ]] || { echo 'movers takes one dataset' >&2; exit 1; } ;;
  movers-again) module=roman_mover_check; tracks=${TRACKS:?Set TRACKS to a frozen track list in configs}
    [[ $# -ge 1 && "$tracks" =~ ^configs/tracks-[a-z0-9-]+\.json$ && -f "$tracks" ]] || { echo 'movers-again needs TRACKS=configs/tracks-... and datasets' >&2; exit 1; } ;;
  *) echo 'Choose rank, few-visit, movers or movers-again' >&2; exit 1 ;;
esac
mounts=()
manifests=
for name in "$@"; do
  [[ "$name" =~ ^[a-z0-9][a-z0-9-]{2,60}$ && -f "configs/datasets/$name.json" ]] || { echo "No frozen list named $name" >&2; exit 1; }
  [[ -f "data/roman-datasets/$name/cat/manifest.json" ]] || { echo "Fetch the catalogs of $name first" >&2; exit 1; }
  mounts+=(--mount "type=bind,src=$PWD/data/roman-datasets/$name,dst=/data/$name,readonly")
  manifests+="$(shasum -a 256 "data/roman-datasets/$name/cat/manifest.json" | cut -d" " -f1)  /data/$name/cat/manifest.json"$'\n'
done
batch=$(date -u +%Y%m%dT%H%M%SZ)
archive=outputs/roman-catalog-search
s=tmp/roman-catalog-search/$batch
mkdir -p "$s/result" "$archive"
trap 'rm -rf "$s"' EXIT
export COPYFILE_DISABLE=1
image=sha256:9665fba5e966ddf97c20b23ab5e60f09f3c680f648aabf1b05d49bc8ec462d0c
code=(src/progress.py src/code_version.py src/roman_catalog_photometry.py src/roman_few_visit.py src/roman_catalog_ranking.py
      src/roman_lmc_variability_ranking.py src/roman_movers.py src/roman_mover_check.py configs/few_visit_v1.json configs/moving_object_v1.json)
for name in "$@"; do code+=("configs/datasets/$name.json"); done
[[ -z "${tracks:-}" ]] || code+=("$tracks")
code_state "${code[@]}" scripts/run_roman_catalog_search.sh scripts/code_state.sh
tar -cf "$s/code.tar" "${code[@]}"
docker run --rm --name roman-catalog-search --pull=never -i --init --read-only --network none --cpus 1.5 --memory 2g --memory-swap 2g \
    --cap-drop ALL --security-opt no-new-privileges "${mounts[@]}" \
    --tmpfs /work:rw,size=300m -w /work -e TMPDIR=/work -e HOME=/work -e ROMAN_NETWORK_DISABLED=1 \
    -e OMP_NUM_THREADS=1 -e MKL_NUM_THREADS=1 -e NUMEXPR_NUM_THREADS=1 -e OPENBLAS_NUM_THREADS=1 \
    -e PYTHONHASHSEED=0 -e PYTHONDONTWRITEBYTECODE=1 -e PYTHONPATH=/work/src \
    -e BATCH="$batch" -e IMAGE="$image" -e CODE_COMMIT="$code_commit" -e CODE_COMMITTED="$code_committed" -e DATASETS="$*" -e MODULE="$module" -e TRACKS="${tracks:-}" -e ALLOW_PARTIAL="${ALLOW_PARTIAL:-}" -e MANIFESTS="$manifests" --entrypoint sh "$image" -ec '
        tar --no-same-owner --warning=no-unknown-keyword -xf -
        # An external disk can take several seconds to show a renamed file to Docker.
        tries=0
        until printf %s "$MANIFESTS" | sha256sum --check --status 2>/dev/null; do
            tries=$((tries+1))
            [ "$tries" -le 30 ] || { echo "The mounted catalogs do not match this computer" >&2; exit 1; }
            sleep 1
        done
        python -u "src/$MODULE.py" >&2
        tar -C result -cf - .
    ' < "$s/code.tar" > "$s/result.tar"
tar -xf "$s/result.tar" -C "$s/result"
(cd "$s/result" && shasum -a 256 --check --quiet SHA256SUMS)
test ! -e "$archive/$batch"
mv "$s/result" "$archive/$batch"
echo "$archive/$batch"
