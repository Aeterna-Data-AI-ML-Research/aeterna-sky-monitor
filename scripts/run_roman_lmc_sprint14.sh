#!/usr/bin/env bash
# Replay the sealed Sprint 14 grade without acquiring, opening or modifying source pixels.
set -euo pipefail
cd "$(dirname "$0")/.."
batch=20261219T092757Z-sprint14
archive=outputs/roman-verification/$batch
image=sha256:9665fba5e966ddf97c20b23ab5e60f09f3c680f648aabf1b05d49bc8ec462d0c
(cd "$archive"
 echo "d401b16fe95d7d587b33ada9379247b8dde81b9798d39e016048ad1e03c60500  SHA256SUMS" | shasum -a 256 --check --quiet
 shasum -a 256 --check --quiet SHA256SUMS)
echo "4d195ccae16a6c59b44ff0124fea075331258e2545904e17f5d1acc779681966  src/progress.py" | shasum -a 256 --check --quiet
mkdir -p tmp/roman-verification/sprint14
run=$(mktemp -d tmp/roman-verification/sprint14/replay.XXXXXXXX)
export COPYFILE_DISABLE=1
deps=tmp/roman-verification/sprint10/20261218T150938Z-sprint10/validator.tar
echo "d2629c3adb3fea75b689f69fc834071de16db81dd0252603cc5523d9806c31f0  $deps" | shasum -a 256 --check --quiet
tar --format=ustar -cf - src/progress.py "$deps" -C "$archive" roman_verification.py gate_schema.json \
 input/SHA256SUMS input/progress.sqlite3 input/run.json $(cd "$archive" && printf '%s ' input/stage_[0-6]_*.json) \
 verified/gate_receipt.json verified/summary.md | \
 docker run --rm --pull=never -i --init --read-only --network none --cpus 1.5 --memory 2g --memory-swap 2g \
 --tmpfs /work:rw,exec,size=900m -w /work -e TMPDIR=/work -e HOME=/work -e ROMAN_NETWORK_DISABLED=1 \
 -e OMP_NUM_THREADS=1 -e MKL_NUM_THREADS=1 -e NUMEXPR_NUM_THREADS=1 -e OPENBLAS_NUM_THREADS=1 \
 -e PYTHONHASHSEED=20261213 -e PYTHONDONTWRITEBYTECODE=1 -e PYTHONPATH=/work/src:/work -e ROMAN_CLASS_VOLUME=1 \
 -e ROMAN_VALIDATOR_DIGEST="$image" --entrypoint sh "$image" -ec '
 tar -xf -
 tar -xf tmp/roman-verification/sprint10/20261218T150938Z-sprint10/validator.tar
 mkdir -p docs/protocols
 mv gate_schema.json docs/protocols/
 mv roman_verification.py src/
 python -c "import roman_verification as v; v.verify(\"input\", \"replay\")"
 cmp verified/gate_receipt.json replay/gate_receipt.json
 cmp verified/summary.md replay/summary.md
 (cd replay && sha256sum -c --quiet SHA256SUMS)
 tar -cf - replay' > "$run/verified.tar"
echo "Byte-identical receipt and report. Replay ledger in $run/verified.tar"

