#!/usr/bin/env bash
set -euo pipefail
cd "$(dirname "$0")/.."
script=$PWD/src/roman_lmc_sprint9.py

export COPYFILE_DISABLE=1
cache=tmp/roman-verification/sprint8
s=tmp/roman-verification/sprint9
mkdir -p "$s"
image=sha256:9665fba5e966ddf97c20b23ab5e60f09f3c680f648aabf1b05d49bc8ec462d0c
old=tmp/roman-verification/sprint7
batch=$(date -u +%Y%m%dT%H%M%SZ-sprint9)
test ! -e "$s/$batch"
s="$s/$batch"
mkdir -p "$s"
echo "Sprint 9 batch $batch"
run9() {
  local net=$1
  shift
  docker run --rm --pull=never -i --init --read-only --network "$net" --cpus 1.5 --memory 2g --memory-swap 2g --tmpfs /work:rw,size=900m -w /work -e TMPDIR=/work -e HOME=/work -e ROMAN_NETWORK_DISABLED="$([[ $net == none ]] && echo 1 || echo 0)" -e OMP_NUM_THREADS=1 -e MKL_NUM_THREADS=1 -e NUMEXPR_NUM_THREADS=1 -e OPENBLAS_NUM_THREADS=1 -e PYTHONHASHSEED=20261213 -e PYTHONDONTWRITEBYTECODE=1 -e PYTHONPATH=/work/src -e ROMAN_CLASS_VOLUME=1 --entrypoint sh -e BATCH="$batch" -e IMAGE="$image" "$image" -ec "tar --ignore-zeros -xf -
$1"
}
tar --format=ustar -cf "$s/src.tar" src/roman_lmc_sprint9.py
tar --format=ustar -cf "$s/neighbors.tar" outputs/roman-verification/20261218T111021Z-sprint6/{SHA256SUMS,leakage.json}
cat "$old/src.tar" "$old/pos.tar" "$old/final.tar" "$old/checked.tar" "$cache/audit.tar" "$s/src.tar" "$old/offline.tar" tmp/roman-verification/sprint6/headers.tar "$cache/local.tar" "$s/neighbors.tar" | run9 none '(cd sprint8 && sha256sum -c --quiet SHA256SUMS)
(cd result && sha256sum -c --quiet SHA256SUMS)

python -u src/roman_lmc_sprint9.py prepare >&2
(cd sprint9 && sha256sum -c --quiet SHA256SUMS)
tar -cf - sprint9' > "$s/prepare.tar"
cat "$old/src.tar" "$old/pos.tar" "$old/final.tar" "$old/checked.tar" "$cache/audit.tar" "$s/src.tar" "$s/prepare.tar" | run9 none '(cd sprint8 && sha256sum -c --quiet SHA256SUMS)
(cd result && sha256sum -c --quiet SHA256SUMS)
(cd sprint9 && sha256sum -c --quiet SHA256SUMS)
python -u src/roman_lmc_sprint9.py extract >&2
(cd sprint9 && sha256sum -c --quiet SHA256SUMS)
tar -cf - sprint9' > "$s/extract.tar"
cat "$old/src.tar" "$old/pos.tar" "$old/final.tar" "$old/checked.tar" "$cache/audit.tar" "$s/src.tar" "$s/extract.tar" | run9 none '(cd sprint8 && sha256sum -c --quiet SHA256SUMS)
(cd result && sha256sum -c --quiet SHA256SUMS)
(cd sprint9 && sha256sum -c --quiet SHA256SUMS)
python -u src/roman_lmc_sprint9.py phased >&2
(cd sprint9 && sha256sum -c --quiet SHA256SUMS)
tar -cf - sprint9' > "$s/phased.tar"
cat "$old/src.tar" "$old/pos.tar" "$old/final.tar" "$old/checked.tar" "$cache/audit.tar" "$s/src.tar" "$s/phased.tar" | run9 none '(cd sprint8 && sha256sum -c --quiet SHA256SUMS)
(cd result && sha256sum -c --quiet SHA256SUMS)
(cd sprint9 && sha256sum -c --quiet SHA256SUMS)
python -u src/roman_lmc_sprint9.py grid >&2
(cd sprint9 && sha256sum -c --quiet SHA256SUMS)
tar -cf - sprint9' > "$s/grid.tar"
cat "$old/src.tar" "$old/pos.tar" "$old/final.tar" "$old/checked.tar" "$cache/audit.tar" "$s/src.tar" "$s/grid.tar" | run9 none '(cd sprint8 && sha256sum -c --quiet SHA256SUMS)
(cd result && sha256sum -c --quiet SHA256SUMS)
(cd sprint9 && sha256sum -c --quiet SHA256SUMS)
python -u src/roman_lmc_sprint9.py compare >&2
(cd sprint9 && sha256sum -c --quiet SHA256SUMS)
tar -cf - sprint9' > "$s/compare.tar"
cat "$old/src.tar" "$old/pos.tar" "$old/final.tar" "$old/checked.tar" "$cache/audit.tar" "$s/src.tar" "$s/compare.tar" | run9 none '(cd sprint8 && sha256sum -c --quiet SHA256SUMS)
(cd result && sha256sum -c --quiet SHA256SUMS)
(cd sprint9 && sha256sum -c --quiet SHA256SUMS)
python -u src/roman_lmc_sprint9.py sensitivity >&2
(cd sprint9 && sha256sum -c --quiet SHA256SUMS)
tar -cf - sprint9' > "$s/sensitivity.tar"
cat "$old/src.tar" "$old/pos.tar" "$old/final.tar" "$old/checked.tar" "$cache/audit.tar" "$s/src.tar" "$s/sensitivity.tar" | run9 none '(cd sprint8 && sha256sum -c --quiet SHA256SUMS)
(cd result && sha256sum -c --quiet SHA256SUMS)
(cd sprint9 && sha256sum -c --quiet SHA256SUMS)
python -u src/roman_lmc_sprint9.py summary >&2
(cd sprint9 && sha256sum -c --quiet SHA256SUMS)
tar -cf - sprint9' > "$s/summary.tar"
stage="$s/$batch-archive"
mkdir "$stage"
tar -xf "$s/summary.tar" -C "$stage"
dest="$stage/sprint9"
mkdir -p "$stage/metadata"
python3 -B - "$dest" <<'PY'
import sys, pathlib, shutil
p=pathlib.Path(sys.argv[1])
for meta in p.rglob('._*'):
    if meta.is_file() and meta.read_bytes()[:4]==b'\x00\x05\x16\x07':
        shutil.move(str(meta),str(p.parent/'metadata'/str(meta.relative_to(p)).replace('/','_')))
manifest={r.split("  ",1)[1] for r in (p/'SHA256SUMS').read_text().splitlines()}
assert {str(f.relative_to(p)) for f in p.rglob("*") if f.is_file()}==manifest|{"SHA256SUMS"}
PY
(cd "$dest" && shasum -a 256 --check --quiet SHA256SUMS &&
  [[ $(sqlite3 -readonly progress.sqlite3 "pragma integrity_check; pragma foreign_key_check;") == ok ]] &&
  [[ $(sqlite3 -readonly progress.sqlite3 "select count(*) from runs where status='succeeded';") == 7 ]] &&
  [[ $(sqlite3 -readonly progress.sqlite3 "select distinct json_extract(details,'$.batch') from events;") == "$batch" ]] &&
  [[ $(sqlite3 -readonly progress.sqlite3 "select distinct json_extract(details,'$.code') from events where stage='begin';") == "$(shasum -a 256 "$script" | cut -d ' ' -f1)" ]] &&
  sqlite3 -readonly progress.sqlite3 'select id,job,status from runs;' &&
  shasum -a 256 SHA256SUMS)
test ! -e "outputs/roman-verification/$batch"
mv "$dest" "outputs/roman-verification/$batch"
echo "Verified $batch"


