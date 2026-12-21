#!/usr/bin/env bash
# Sprint 17. Only the archive metadata query may use the network.
set -euo pipefail
cd "$(dirname "$0")/.."
export COPYFILE_DISABLE=1
base=tmp/roman-verification
batch=${BATCH:-$(date -u +%Y%m%dT%H%M%SZ-sprint17)}
[[ $batch =~ ^[0-9]{8}T[0-9]{6}Z-sprint17$ ]]
if [[ ${1:-all} == replay ]]; then
batch=${BATCH:-20261219T151058Z-sprint17}
archive=outputs/roman-verification/$batch
image=sha256:9665fba5e966ddf97c20b23ab5e60f09f3c680f648aabf1b05d49bc8ec462d0c
(cd "$archive"
 if [[ $batch == 20261219T151058Z-sprint17 ]]; then
   echo "a4622f30a2ff3b295388040ac0a0919618d71017aba8926a120a5120d83cb37e  SHA256SUMS" | shasum -a 256 --check --quiet
 fi
 shasum -a 256 --check --quiet SHA256SUMS)
mkdir -p tmp/roman-verification/sprint17
run=$(mktemp -d tmp/roman-verification/sprint17/replay.XXXXXXXX)
export COPYFILE_DISABLE=1
deps=tmp/roman-verification/sprint10/20261218T150938Z-sprint10/validator.tar
echo "d2629c3adb3fea75b689f69fc834071de16db81dd0252603cc5523d9806c31f0  $deps" | shasum -a 256 --check --quiet
tar --format=ustar -cf - "$deps" -C "$archive" progress.py roman_verification.py gate_schema.json \
 input/SHA256SUMS input/progress.sqlite3 input/run.json $(cd "$archive" && printf '%s ' input/stage_[0-6]_*.json) \
 verified/gate_receipt.json verified/summary.md | \
 docker run --rm --pull=never -i --init --read-only --network none --cpus 1.5 --memory 2g --memory-swap 2g \
 --tmpfs /work:rw,exec,size=900m -w /work -e TMPDIR=/work -e HOME=/work -e ROMAN_NETWORK_DISABLED=1 \
 -e OMP_NUM_THREADS=1 -e MKL_NUM_THREADS=1 -e NUMEXPR_NUM_THREADS=1 -e OPENBLAS_NUM_THREADS=1 \
 -e PYTHONHASHSEED=20261213 -e PYTHONDONTWRITEBYTECODE=1 -e PYTHONPATH=/work/src:/work -e ROMAN_CLASS_VOLUME=1 \
 -e ROMAN_VALIDATOR_DIGEST="$image" --entrypoint sh "$image" -ec '
 tar -xf -
 tar -xf tmp/roman-verification/sprint10/20261218T150938Z-sprint10/validator.tar
 mkdir -p src docs/protocols
 mv gate_schema.json docs/protocols/
 mv progress.py roman_verification.py src/
 python -c "import roman_verification as v; v.verify(\"input\", \"replay\")"
 cmp verified/gate_receipt.json replay/gate_receipt.json
 cmp verified/summary.md replay/summary.md
 (cd replay && sha256sum -c --quiet SHA256SUMS)
 tar -cf - replay' > "$run/verified.tar"
echo "Byte-identical receipt and report. Replay ledger in $run/verified.tar"


exit 0
fi
work=$base/sprint17/$batch
mkdir -p "$work"
image=sha256:9665fba5e966ddf97c20b23ab5e60f09f3c680f648aabf1b05d49bc8ec462d0c
echo "$batch"
inputs(){
  cat "$base"/sprint7/{src,final,pos,checked}.tar "$base/sprint8/audit.tar" \
     "$base/sprint9/20261218T145904Z-sprint9/summary.tar" \
     "$base/sprint10/20261218T150938Z-sprint10/"{validator,locked}.tar \
     "$base/sprint11/20261218T152906Z-sprint11/support.tar" "$base"/sprint1{0,1,2,3}/*Z-sprint*/report.tar \
     "$base"/sprint12/*Z-sprint12/support.tar "$base/sprint14/20261219T092757Z-sprint14/grade.tar" \
     "$base/sprint15/20261219T100943Z-sprint15/grade.tar" "$base/sprint16/20261219T130355Z-sprint16/grade.tar"
  tar --format=ustar -cf - src/{roman_bjd_tdb,progress,roman_verification,roman_lmc_sprint10,roman_lmc_sprint14,roman_lmc_sprint15,roman_lmc_sprint17}.py docs/protocols/gate_schema.json scripts/run_roman_lmc_sprint17.sh
}
run(){
  local job=$1 net=none disabled=1
  if [[ $job == coverage ]]; then net=bridge; disabled=0; fi
  { inputs; if [[ $# -eq 2 ]]; then cat "$work/$2.tar"; fi; } | \
  docker run --rm --pull=never -i --init --read-only --network "$net" --cpus 1.5 --memory 2g --memory-swap 2g \
  --tmpfs /work:rw,exec,size=900m -w /work -e TMPDIR=/work -e HOME=/work -e ROMAN_NETWORK_DISABLED="$disabled" \
  -e OMP_NUM_THREADS=1 -e MKL_NUM_THREADS=1 -e NUMEXPR_NUM_THREADS=1 -e OPENBLAS_NUM_THREADS=1 \
  -e PYTHONHASHSEED=20261213 -e PYTHONDONTWRITEBYTECODE=1 -e PYTHONPATH=/work/src:/work -e ROMAN_CLASS_VOLUME=1 \
  -e BATCH="$batch" -e IMAGE="$image" -e ROMAN_VALIDATOR_DIGEST="$image" -e JOB="$job" --entrypoint sh "$image" -ec '
  tar --ignore-zeros -xf -
  for dir in result sprint8 sprint9 out sprint11 sprint12 sprint13 sprint14 sprint15 sprint16; do
    (cd "$dir" && sha256sum -c --quiet SHA256SUMS)
  done
  if test -d sprint17; then (cd sprint17 && sha256sum -c --quiet SHA256SUMS); fi
  python -u src/roman_lmc_sprint17.py "$JOB" >&2
  (cd sprint17 && sha256sum -c --quiet SHA256SUMS)
  tar -cf - sprint17' > "$work/$job.tmp"
  mv "$work/$job.tmp" "$work/$job.tar"
}
case ${1:-all} in
 coverage) run coverage ;;
 analysis) run analysis coverage ;;
 physical) run physical analysis ;;
 robustness) run robustness physical ;;
 flexible) run flexible robustness ;;
 grade) run grade flexible ;;
 all) run coverage; run analysis coverage; run physical analysis; run robustness physical; run flexible robustness; run grade flexible ;;
 *) exit 1 ;;
esac


