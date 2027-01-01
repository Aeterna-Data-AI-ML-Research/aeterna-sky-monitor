#!/usr/bin/env bash
# Frozen 25-catalog evidence for WFI09-184508. query needs the network; assess and preflight do not.
# Stages: query, assess, preflight. Supply a fresh UTC run ID.
set -euo pipefail
cd "$(dirname "$0")/.."
stage=${1:?Supply query, assess, or preflight}
run=${2:?Supply a fresh UTC run ID}
[[ "$run" =~ ^[0-9]{8}T[0-9]{6}Z$ ]]
case "$stage" in
  query) network=bridge ;;
  assess|preflight) network=none ;;
  *) echo "Unknown stage $stage" >&2; exit 2 ;;
esac
need=(
  docs/dataset/zenodo_wfi09_184508_v1/SHA256SUMS
  outputs/roman-verification-followup/20261212T163500Z/184508/input/run.json
  outputs/roman-lmc-180283-review/20261212T140500Z/clock.csv
  outputs/roman-verification-replay/roman-six-replay-20261212/scripts/spacecraft.json
  outputs/roman-lmc-phase/20261211T054459Z/lead_m_products.json
  tmp/zenodo_other_discoveries_v1/zenodo_wfi09_184508_v1.zip
  tmp/zenodo_other_discoveries_v1/zenodo_wfi09_184508_v1.zip.sha256
)
for path in "${need[@]}"; do
  test -e "$path" || { echo "Missing $path" >&2; exit 1; }
done
archive=outputs/roman-lmc-184508-catalogs
query_dir="$archive/${QUERY_RUN:-$run}-query"
assess_dir="$archive/${ASSESS_RUN:-$run}-assess"
if [[ "$stage" != query ]]; then
  test -f "$query_dir/SHA256SUMS" || { echo "Missing sealed query archive $query_dir" >&2; exit 1; }
fi
if [[ "$stage" == preflight ]]; then
  test -f "$assess_dir/SHA256SUMS" || { echo "Missing sealed assessment archive $assess_dir" >&2; exit 1; }
fi
base="tmp/roman-lmc-184508-catalogs/$run-$stage"
mkdir -p tmp/roman-lmc-184508-catalogs "$archive"
mkdir "$base"
mounts=(
  --mount "type=bind,src=$PWD,dst=/repo,readonly"
  --mount "type=bind,src=$PWD/$base,dst=/work,readonly=false"
)
if [[ "$stage" != query ]]; then
  mounts+=(--mount "type=bind,src=$PWD/$query_dir,dst=/query,readonly")
fi
if [[ "$stage" == preflight ]]; then
  mounts+=(--mount "type=bind,src=$PWD/$assess_dir,dst=/assessment,readonly")
fi
status=0
docker run --rm --pull=never --init --read-only --network "$network" --cpus 1.5 --memory 2g --memory-swap 2g \
  --tmpfs /tmp:size=64m -e TMPDIR=/tmp -e PYTHONDONTWRITEBYTECODE=1 -e PYTHONUNBUFFERED=1 \
  -e PYTHONPATH=/repo/src -e OMP_NUM_THREADS=1 -e OPENBLAS_NUM_THREADS=1 -e MKL_NUM_THREADS=1 \
  "${mounts[@]}" -w /repo --entrypoint python \
  sha256:9665fba5e966ddf97c20b23ab5e60f09f3c680f648aabf1b05d49bc8ec462d0c \
  /repo/src/roman_lmc_184508_catalogs.py "$stage" || status=$?
(cd "$base/results" && shasum -a 256 --check --quiet SHA256SUMS)
test ! -e "$archive/$run-$stage"
mv "$base/results" "$archive/$run-$stage"
echo "$archive/$run-$stage"
exit "$status"
