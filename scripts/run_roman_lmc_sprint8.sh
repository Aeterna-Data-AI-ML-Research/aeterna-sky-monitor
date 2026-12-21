#!/usr/bin/env bash
set -euo pipefail
cd "$(dirname "$0")/.."
export COPYFILE_DISABLE=1
s=tmp/roman-verification/sprint8
mkdir -p "$s"
image=sha256:9665fba5e966ddf97c20b23ab5e60f09f3c680f648aabf1b05d49bc8ec462d0c
old=tmp/roman-verification/sprint7

run8() {
  local net=$1
  shift
  docker run --rm --pull=never -i --init --read-only --network "$net" --cpus 1.5 --memory 2g --memory-swap 2g --tmpfs /work:rw,size=850m -w /work -e TMPDIR=/work -e HOME=/work -e ROMAN_NETWORK_DISABLED="$([[ $net == none ]] && echo 1 || echo 0)" -e OMP_NUM_THREADS=1 -e MKL_NUM_THREADS=1 -e NUMEXPR_NUM_THREADS=1 -e OPENBLAS_NUM_THREADS=1 -e PYTHONHASHSEED=20261213 -e PYTHONDONTWRITEBYTECODE=1 -e PYTHONPATH=/work/src -e ROMAN_CLASS_VOLUME=1 --entrypoint sh -e BATCH="$batch" -e IMAGE="$image" "$image" -ec "tar --ignore-zeros -xf -
$1"
}

cache=$s
case "${1:-replay}" in
  replay)
    # Replay the original acquisition batch and ledger in a separate scratch directory.
    batch=$(cat "$cache/batch")
    s="$cache/replay-$(date -u +%Y%m%dT%H%M%SZ)"
    mkdir "$s"
    cp "$cache/F213.tar" "$cache/local.tar" "$s/"
    ;;
  acquire)
    batch=$(date -u +%Y%m%dT%H%M%SZ-sprint8)
    s="$cache/$batch"
    mkdir "$s"
    echo "$batch" > "$s/batch"
tar --format=ustar -cf "$s/latest.tar" src/roman_lmc_sprint8.py
cat "$old/src.tar" "$old/pos.tar" "$old/final.tar" "$old/checked.tar" "$s/latest.tar"  | run8 none '(cd result && sha256sum -c --quiet SHA256SUMS)
python -u src/roman_lmc_sprint8.py plan >&2
(cd sprint8 && sha256sum -c --quiet SHA256SUMS)
tar -cf - sprint8' > "$s/plan.tar"
docker run --rm --pull=never --network none --read-only --cpus 1.5 --memory 2g --memory-swap 2g -e OMP_NUM_THREADS=1 -e OPENBLAS_NUM_THREADS=1 -e ROMAN_NETWORK_DISABLED=1 -e PYTHONDONTWRITEBYTECODE=1 --mount "type=bind,src=$PWD/src,dst=/src,readonly" --mount "type=bind,src=$PWD/$s,dst=/stage,readonly" --mount "type=bind,src=$PWD/tmp/roman-lmc-discovery/repeat-audit/micro-stamps,dst=/sample,readonly" --entrypoint python "$image" /src/roman_storage_preflight.py --stage /stage --sample /sample --sample-pattern '[0-9]*.npz' --visits 357
cat "$old/src.tar" "$old/pos.tar" "$old/final.tar" "$old/checked.tar" "$s/latest.tar"  "$s/plan.tar" | run8 bridge '(cd result && sha256sum -c --quiet SHA256SUMS)
(cd sprint8 && sha256sum -c --quiet SHA256SUMS)
python -u src/roman_lmc_sprint8.py headers >&2
(cd sprint8 && sha256sum -c --quiet SHA256SUMS)
tar -cf - sprint8' > "$s/headers.tar"
tar --format=ustar -cf "$s/latest.tar" src/roman_lmc_sprint8.py
prev=headers
for band in F062 F087 F106 F129 F158 F184 F213; do
    if [[ ! -s "$s/$band.tar" ]]; then
        echo "Acquiring $band"
        cat "$old/src.tar" "$old/pos.tar" "$old/final.tar" "$old/checked.tar" "$s/latest.tar" "$s/$prev.tar" | run8 bridge "(cd result && sha256sum -c --quiet SHA256SUMS)
(cd sprint8 && sha256sum -c --quiet SHA256SUMS)
python -u src/roman_lmc_sprint8.py $band >&2
(cd sprint8 && sha256sum -c --quiet SHA256SUMS)
tar -cf - sprint8" > "$s/$band.part"
        mv "$s/$band.part" "$s/$band.tar"
    fi
    prev=$band
done
python3 -B - "$s" <<'PY'
from pathlib import Path
import json, tarfile, sys
s=Path(sys.argv[1])
dir=Path("outputs/roman-lmc-discovery/repeat-audit")
manifest=dir/"repeat-micro-acquire_report.json"
raw=Path("tmp/roman-lmc-discovery/repeat-audit/micro-stamps")
with tarfile.open(s/"local.tar","w") as t:
    for f in [manifest,dir/"SHA256SUMS",dir/"microstamp_lightcurves.csv"]:
        t.add(f,arcname=str(f))
    for r in json.loads(manifest.read_text())["results"]:
        v=r['visit']
        assert v.isdigit() and r["stamp"]==v+".npz"
        t.add(raw/(v+".npz"),arcname="native/"+v+".npz")
PY

    ;;
  *) echo "Usage: $0 [replay|acquire]" >&2; exit 2 ;;
esac
tar --format=ustar -cf "$s/latest.tar" src/roman_lmc_sprint8.py
cat "$old/src.tar" "$old/pos.tar" "$old/final.tar" "$old/checked.tar" "$s/latest.tar" "$old/offline.tar" tmp/roman-verification/sprint6/headers.tar "$s/local.tar" "$s/F213.tar" | run8 none '(cd result && sha256sum -c --quiet SHA256SUMS)
(cd sprint8 && sha256sum -c --quiet SHA256SUMS)
python -u src/roman_lmc_sprint8.py native >&2
(cd sprint8 && sha256sum -c --quiet SHA256SUMS)
tar -cf - sprint8' > "$s/native.tar"
cat "$old/src.tar" "$old/pos.tar" "$old/final.tar" "$old/checked.tar" "$s/latest.tar" "$old/offline.tar" "$s/native.tar" | run8 none '(cd result && sha256sum -c --quiet SHA256SUMS)
(cd sprint8 && sha256sum -c --quiet SHA256SUMS)
python -u src/roman_lmc_sprint8.py colors >&2
(cd sprint8 && sha256sum -c --quiet SHA256SUMS)
tar -cf - sprint8' > "$s/colors.tar"
cat "$old/src.tar" "$old/pos.tar" "$old/final.tar" "$old/checked.tar" "$s/latest.tar"  "$s/colors.tar" | run8 none '(cd result && sha256sum -c --quiet SHA256SUMS)
(cd sprint8 && sha256sum -c --quiet SHA256SUMS)
python -u src/roman_lmc_sprint8.py analysis >&2
(cd sprint8 && sha256sum -c --quiet SHA256SUMS)
tar -cf - sprint8' > "$s/analysis.tar"
cat "$old/src.tar" "$old/pos.tar" "$old/final.tar" "$old/checked.tar" "$s/latest.tar"  "$s/analysis.tar" | run8 none '(cd result && sha256sum -c --quiet SHA256SUMS)
(cd sprint8 && sha256sum -c --quiet SHA256SUMS)
python -u src/roman_lmc_sprint8.py harmonic >&2
(cd sprint8 && sha256sum -c --quiet SHA256SUMS)
tar -cf - sprint8' > "$s/harmonic.tar"
cat "$old/src.tar" "$old/pos.tar" "$old/final.tar" "$old/checked.tar" "$s/latest.tar"  "$s/harmonic.tar" | run8 none '(cd result && sha256sum -c --quiet SHA256SUMS)
(cd sprint8 && sha256sum -c --quiet SHA256SUMS)
python -u src/roman_lmc_sprint8.py audit >&2
(cd sprint8 && sha256sum -c --quiet SHA256SUMS)
tar -cf - sprint8' > "$s/audit.tar"

if [[ ${1:-replay} == replay ]]; then
  echo "Verified offline replay in $s/audit.tar"
  exit 0
fi
stage="$s/$batch-archive"
mkdir "$stage"
tar -xf "$s/audit.tar" -C "$stage"
dest="$stage/sprint8"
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
  [[ $(sqlite3 -readonly progress.sqlite3 "select count(*) from runs where status='succeeded';") == 14 ]] &&
  [[ $(sqlite3 -readonly progress.sqlite3 "select distinct json_extract(details,'$.batch') from events;") == "$batch" ]] &&
  sqlite3 -readonly progress.sqlite3 'select id,job,status from runs;' &&
  shasum -a 256 SHA256SUMS)
test ! -e "outputs/roman-verification/$batch"
mv "$dest" "outputs/roman-verification/$batch"
echo "Verified $batch"

