#!/usr/bin/env bash
set -euo pipefail
cd "$(dirname "$0")/.."
export COPYFILE_DISABLE=1
s=tmp/roman-verification/sprint7
mkdir -p "$s"
image=sha256:9665fba5e966ddf97c20b23ab5e60f09f3c680f648aabf1b05d49bc8ec462d0c

run7() {
  local net=$1
  shift
  docker run --rm --pull=never -i --init --read-only --network "$net" --cpus 1.5 --memory 2g --memory-swap 2g --tmpfs /work:rw,size=850m -w /work -e TMPDIR=/work -e HOME=/work -e ROMAN_NETWORK_DISABLED="$([[ $net == none ]] && echo 1 || echo 0)" -e OMP_NUM_THREADS=1 -e MKL_NUM_THREADS=1 -e NUMEXPR_NUM_THREADS=1 -e OPENBLAS_NUM_THREADS=1 -e PYTHONHASHSEED=20261213 -e PYTHONDONTWRITEBYTECODE=1 -e PYTHONPATH=/work/src -e ROMAN_CLASS_VOLUME=1 --entrypoint sh -e BATCH="$batch" -e IMAGE="$image" "$image" -ec "tar --ignore-zeros -xf -
$1"
}

# Recompute photometry and catalog matching without connections or modifying archives.
case "${1:-replay}" in
replay)
  cache=$s
  batch=$(cat "$cache/batch")
  s="$cache/replay-$(date -u +%Y%m%dT%H%M%SZ)"
  mkdir "$s"
  for f in src pos offline pixels; do cp "$cache/$f.tar" "$s/$f.tar"; done
tar --format=ustar -cf "$s/final.tar" src/roman_lmc_sprint7.py
cat "$s/src.tar" "$s/pos.tar" tmp/roman-verification/sprint4/data.tar "$s/offline.tar" "$s/final.tar" "$s/pixels.tar" | run7 none '(cd result && sha256sum -c --quiet SHA256SUMS)
python -u src/roman_lmc_sprint7.py analysis >&2
(cd result && sha256sum -c --quiet SHA256SUMS)
tar -cf - result' > "$s/checked.tar"

  echo "Offline replay in $s/checked.tar"
  exit 0 ;;
acquire)
  batch=$(date -u +%Y%m%dT%H%M%SZ-sprint7)
  s="$s/$batch"
  mkdir "$s"
  echo "$batch" > "$s/batch" ;;
*) echo "Usage: $0 [replay|acquire]" >&2; exit 2 ;;
esac
tar --format=ustar -cf "$s/src.tar" src/*.py
tar --format=ustar -cf "$s/pos.tar" outputs/roman-verification/20261218T111021Z-sprint6/{SHA256SUMS,catalogs.json,variability.json} outputs/roman-independent-transits/metadata/visits_M.csv data/kepler-ngc6811/roman_siaf.xml
tar --format=ustar -cf "$s/init.tar" src/roman_lmc_sprint7.py outputs/roman-independent-transits/metadata/visits_*.csv
cat "$s/src.tar" "$s/pos.tar" "$s/init.tar" | run7 none 'python -u src/roman_lmc_sprint7.py coverage >&2
(cd result && sha256sum -c --quiet SHA256SUMS)
tar -cf - result' > "$s/coverage.tar"
cat "$s/src.tar" "$s/pos.tar" "$s/init.tar" "$s/coverage.tar" | run7 bridge '(cd result && sha256sum -c --quiet SHA256SUMS)
python -u src/roman_lmc_sprint7.py fetch >&2
(cd result && sha256sum -c --quiet SHA256SUMS)
tar -cf - result' > "$s/fetch.tar"
docker run --rm --pull=never --network none --read-only --cpus 1.5 --memory 2g --memory-swap 2g -e OMP_NUM_THREADS=1 -e OPENBLAS_NUM_THREADS=1 -e ROMAN_NETWORK_DISABLED=1 -e PYTHONDONTWRITEBYTECODE=1 --mount "type=bind,src=$PWD/src,dst=/src,readonly" --mount "type=bind,src=$PWD/$s,dst=/stage,readonly" --mount "type=bind,src=$PWD/tmp/roman-lmc-discovery/repeat-audit/micro-stamps,dst=/sample,readonly" --entrypoint python "$image" /src/roman_storage_preflight.py --stage /stage --sample /sample --sample-pattern '[0-9]*.npz' --visits 51
tar --format=ustar -cf "$s/update.tar" src/roman_lmc_sprint7.py
cat "$s/src.tar" "$s/pos.tar" "$s/update.tar" "$s/fetch.tar" | run7 bridge '(cd result && sha256sum -c --quiet SHA256SUMS)
python -u src/roman_lmc_sprint7.py headers >&2
(cd result && sha256sum -c --quiet SHA256SUMS)
tar -cf - result' > "$s/headers.tar"
tar --format=ustar -cf "$s/update.tar" src/roman_lmc_sprint7.py
cat "$s/src.tar" "$s/pos.tar" "$s/update.tar" "$s/headers.tar" | run7 bridge '(cd result && sha256sum -c --quiet SHA256SUMS)
python -u src/roman_lmc_sprint7.py pixels >&2
(cd result && sha256sum -c --quiet SHA256SUMS)
tar -cf - result' > "$s/pixels.tar"
python3 -B - "$s" <<'PY'
from pathlib import Path
import sys,tarfile,hashlib,json
out=Path(sys.argv[1])/'offline.tar'
src=Path('tmp/roman-lmc-discovery/wfi09-fresh_pixels.npz')
meta=Path('outputs/roman-lmc-discovery/wfi09-fresh_extraction.json')
base=Path('outputs/roman-verification/20261218T102319Z-sprint4')
with tarfile.open(out,'w') as t:
    for path in [src,meta,*[base/n for n in ('scores.csv','controls.csv','diagnostics.json','SHA256SUMS')]]:
        t.add(path,arcname=str(path))
with tarfile.open(out,'r') as t:
    assert hashlib.sha256(t.extractfile(str(src)).read()).hexdigest()==json.loads(meta.read_text())['checkpoint_sha256']
PY
tar --format=ustar -cf "$s/final.tar" src/roman_lmc_sprint7.py
cat "$s/src.tar" "$s/pos.tar" tmp/roman-verification/sprint4/data.tar "$s/offline.tar" "$s/final.tar" "$s/pixels.tar" | run7 none '(cd result && sha256sum -c --quiet SHA256SUMS)
python -u src/roman_lmc_sprint7.py analysis >&2
(cd result && sha256sum -c --quiet SHA256SUMS)
tar -cf - result' > "$s/checked.tar"
stage="$s/$batch-archive"
mkdir "$stage"
tar -xf "$s/checked.tar" -C "$stage"
dest="$stage/result"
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
  [[ $(sqlite3 -readonly progress.sqlite3 "select count(*) from runs where status='succeeded';") == 5 ]] &&
  [[ $(sqlite3 -readonly progress.sqlite3 "select distinct json_extract(details,'$.batch') from events;") == "$batch" ]] &&
  sqlite3 -readonly progress.sqlite3 'select id,job,status from runs;' &&
  shasum -a 256 SHA256SUMS)
test ! -e "outputs/roman-verification/$batch"
mv "$dest" "outputs/roman-verification/$batch"
echo "Verified $batch"

