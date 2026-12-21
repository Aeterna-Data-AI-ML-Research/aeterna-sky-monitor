#!/usr/bin/env bash
# Offline replay with the same verified Sprint 3–5 input caches.
cd "$(dirname "$0")/.."
set -euo pipefail
export COPYFILE_DISABLE=1
s=tmp/roman-verification/sprint6
batch=$(date -u +%Y%m%dT%H%M%SZ-sprint6)
image=sha256:9665fba5e966ddf97c20b23ab5e60f09f3c680f648aabf1b05d49bc8ec462d0c
mkdir -p "$s"
echo "$batch" > "$s/batch"

test -s tmp/roman-verification/sprint5/pixels.tar
follow=outputs/roman-lmc-followup/20261211T052729Z
tar --format=ustar -cf "$s/follow.tar" "$follow"/{develop_flux.npz,holdout_flux.npz,SHA256SUMS}
if [[ ! -s "$s/headers.tar" ]]; then
    tar -cf "$s/headers.tar" tmp/roman-lmc-discovery/repeat-audit/micro-headers
fi
{ cat "$s/follow.tar" "$s/headers.tar" tmp/roman-verification/sprint4/data.tar tmp/roman-verification/sprint3-inputs/modules.tar && tar --format=ustar -cf - src/{roman_lmc_class_scoring,roman_lmc_class_a2,roman_lmc_sprint4,roman_lmc_sprint5,roman_lmc_sprint5_pixels,roman_lmc_sprint6,roman_lmc_offline_differences}.py outputs/roman-verification/20261218T102319Z-sprint4/{scores.csv,controls.csv,diagnostics.json,SHA256SUMS} outputs/roman-lmc-discovery/catalogs/rrlyr_RRab.dat outputs/roman-lmc-followup/20261211T052729Z/{targeted_catalogs/ogle_rrd_rows.json,SHA256SUMS} tmp/roman-lmc-nonperiodic/ogle-12010/{RRab.dat,RRc.dat,ogle_I.dat,SHA256SUMS} outputs/roman-verification/20261218T104011Z-sprint5/{rr.csv,periods.csv,localization.json,SHA256SUMS} outputs/roman-lmc-discovery/{catalogs/wfi09-fresh_*,repeat-audit/live_catalog_summary.csv,repeat-audit/repeat-micro-acquire_report.json} outputs/roman-lmc-discovery/candidate_light_curves/wfi09-fresh_2986.csv; } | docker run --rm --pull=never -i --init --read-only --network none --cpus 1.5 --memory 2g --memory-swap 2g --tmpfs /work:rw,size=900m -w /work -e TMPDIR=/work -e HOME=/work -e ROMAN_NETWORK_DISABLED=1 -e OMP_NUM_THREADS=1 -e MKL_NUM_THREADS=1 -e NUMEXPR_NUM_THREADS=1 -e OPENBLAS_NUM_THREADS=1 -e PYTHONHASHSEED=20261213 -e PYTHONDONTWRITEBYTECODE=1 -e PYTHONPATH=/work/src -e ROMAN_CLASS_VOLUME=1 --entrypoint sh -e BATCH="$batch" -e IMAGE="$image" "$image" -ec 'tar --ignore-zeros -xf -

(cd outputs/roman-lmc-followup/20261211T052729Z && grep "_flux.npz$" SHA256SUMS | sha256sum -c - >&2)
python -c "from roman_lmc_sprint6 import first; first()" >&2
(cd result && sha256sum -c --quiet SHA256SUMS)
tar -cf - result' > "$s/timing.tar"
{ cat "$s/timing.tar" tmp/roman-verification/sprint5/pixels.tar tmp/roman-verification/sprint4/data.tar tmp/roman-verification/sprint3-inputs/modules.tar && tar --format=ustar -cf - src/{roman_lmc_class_scoring,roman_lmc_class_a2,roman_lmc_sprint4,roman_lmc_sprint5,roman_lmc_sprint5_pixels,roman_lmc_sprint6,roman_lmc_offline_differences}.py outputs/roman-verification/20261218T102319Z-sprint4/{scores.csv,controls.csv,diagnostics.json,SHA256SUMS} outputs/roman-lmc-discovery/catalogs/rrlyr_RRab.dat outputs/roman-lmc-followup/20261211T052729Z/{targeted_catalogs/ogle_rrd_rows.json,SHA256SUMS} tmp/roman-lmc-nonperiodic/ogle-12010/{RRab.dat,RRc.dat,ogle_I.dat,SHA256SUMS} outputs/roman-verification/20261218T104011Z-sprint5/{groups.json,rr.csv,periods.csv,localization.json,SHA256SUMS} outputs/roman-lmc-discovery/{catalogs/wfi09-fresh_*,repeat-audit/live_catalog_summary.csv,repeat-audit/repeat-micro-acquire_report.json} outputs/roman-lmc-discovery/candidate_light_curves/wfi09-fresh_2986.csv; } | docker run --rm --pull=never -i --init --read-only --network none --cpus 1.5 --memory 2g --memory-swap 2g --tmpfs /work:rw,size=900m -w /work -e TMPDIR=/work -e HOME=/work -e ROMAN_NETWORK_DISABLED=1 -e OMP_NUM_THREADS=1 -e MKL_NUM_THREADS=1 -e NUMEXPR_NUM_THREADS=1 -e OPENBLAS_NUM_THREADS=1 -e PYTHONHASHSEED=20261213 -e PYTHONDONTWRITEBYTECODE=1 -e PYTHONPATH=/work/src -e ROMAN_CLASS_VOLUME=1 --entrypoint sh -e BATCH="$batch" -e IMAGE="$image" "$image" -ec 'tar --ignore-zeros -xf -

(cd result && sha256sum -c --quiet SHA256SUMS)
python -c "from roman_lmc_sprint6 import second; second()" >&2
cd result; sha256sum -c --quiet SHA256SUMS; tar -cf - .' > "$s/$batch.tar"
stage="tmp/roman-verification/.$batch.incoming"
mkdir "$stage"
tar -xf "$s/$batch.tar" -C "$stage"
mkdir -p "$s/$batch-metadata"
for meta in "$stage"/._*; do
    [[ -f "$meta" ]] || continue
    mv "$meta" "$s/$batch-metadata/"
done
(cd "$stage" && [[ $(ls -A | wc -l) -eq $((1+$(wc -l < SHA256SUMS))) ]])
(cd "$stage" && shasum -a 256 --check --quiet SHA256SUMS && [[ $(sqlite3 -readonly progress.sqlite3 'pragma integrity_check; pragma foreign_key_check;') == ok ]] && sqlite3 -readonly progress.sqlite3 'select job,status from runs;')
test ! -e outputs/roman-verification/"$batch"
mv "$stage" outputs/roman-verification/"$batch"
echo "Verified $batch"

