#!/usr/bin/env bash
set -euo pipefail

export COPYFILE_DISABLE=1
cache=tmp/roman-verification/sprint8
nine=tmp/roman-verification/sprint9/20261218T145904Z-sprint9
s=tmp/roman-verification/sprint10
mkdir -p "$s"
image=sha256:9665fba5e966ddf97c20b23ab5e60f09f3c680f648aabf1b05d49bc8ec462d0c
old=tmp/roman-verification/sprint7
batch=$(date -u +%Y%m%dT%H%M%SZ-sprint10)
echo "$batch" > "$s/batch"
echo "$batch"
s="$s/$batch"
mkdir -p "$s"
run10() {
  local net=$1
  shift
  docker run --rm --pull=never -i --init --read-only --network "$net" --cpus 1.5 --memory 2g --memory-swap 2g --tmpfs /work:rw,exec,size=900m -w /work -e TMPDIR=/work -e HOME=/work -e ROMAN_NETWORK_DISABLED="$([[ $net == none ]] && echo 1 || echo 0)" -e OMP_NUM_THREADS=1 -e MKL_NUM_THREADS=1 -e NUMEXPR_NUM_THREADS=1 -e OPENBLAS_NUM_THREADS=1 -e PYTHONHASHSEED=20261213 -e PYTHONDONTWRITEBYTECODE=1 -e PYTHONPATH=/work/src:/work -e ROMAN_CLASS_VOLUME=1 --entrypoint sh -e BATCH="$batch" -e ROMAN_VALIDATOR_DIGEST="$image" -e IMAGE="$image" "$image" -ec "tar --ignore-zeros -xf -
$1"
}

s2=tmp/roman-verification/sprint2-inputs
s6=tmp/roman-verification/sprint6
vt=sha256:d327e7b62587288070c83efebf73cd8ef13f8d278062942255c8d67d0914ce2c
docker run --rm --pull=never --network none --read-only --cpus 1.5 --memory 2g --memory-swap 2g --entrypoint sh "$vt" -ec 'cd /usr/local/lib/python3.12/site-packages; tar -cf - attr attrs* jsonschema* referencing* rpds*' > "$s/validator.tar"
python3 -B - "$s2/inputs.tar" "$s/header.tar" <<'PY'
import tarfile,sys
with tarfile.open(sys.argv[1]) as t,tarfile.open(sys.argv[2],"w") as out:
 for a in t:
  if a.isfile() and a.name.startswith('outputs/roman-lmc-180283-review/20261212T140500Z/') and a.name.endswith(('.asdf','clock.csv')):
   out.addfile(a,t.extractfile(a))
PY
tar --format=ustar -cf "$s/locked.tar" docs/protocols/{gate_schema.json,VERIFICATION_PROTOCOL.md} src/{progress,roman_block_null,roman_verification,roman_lmc_source_820_pl,roman_lmc_source_820_pl_science}.py docs/dataset/zenodo_wfi01_820_v1/provenance/calibration_receipts.json 
tar --format=ustar -cf "$s/coverage_src.tar" src/roman_lmc_sprint10.py
cat "$old/src.tar" "$old/final.tar" "$old/checked.tar" "$cache/audit.tar" "$nine/summary.tar" "$s/validator.tar" "$s/locked.tar" "$s/coverage_src.tar"  "$s/header.tar" "$s6/headers.tar" | run10 none '(cd result && sha256sum -c --quiet SHA256SUMS)
(cd sprint8 && sha256sum -c --quiet SHA256SUMS)
(cd sprint9 && sha256sum -c --quiet SHA256SUMS)

python -u src/roman_lmc_sprint10.py coverage >&2
(cd out && sha256sum -c --quiet SHA256SUMS)
tar -cf - out' > "$s/coverage.tar"

tar --format=ustar -cf "$s/metadata_src.tar" src/roman_lmc_sprint10.py
cat "$old/src.tar" "$old/final.tar" "$old/checked.tar" "$cache/audit.tar" "$nine/summary.tar" "$s/validator.tar" "$s/locked.tar" "$s/metadata_src.tar" "$s/coverage.tar"  | run10 bridge '(cd result && sha256sum -c --quiet SHA256SUMS)
(cd sprint8 && sha256sum -c --quiet SHA256SUMS)
(cd sprint9 && sha256sum -c --quiet SHA256SUMS)
(cd out && sha256sum -c --quiet SHA256SUMS)
python -u src/roman_lmc_sprint10.py metadata >&2
(cd out && sha256sum -c --quiet SHA256SUMS)
tar -cf - out' > "$s/metadata.tar"

tar --format=ustar -cf "$s/hygiene_src.tar" src/roman_lmc_sprint10.py
cat "$old/src.tar" "$old/final.tar" "$old/checked.tar" "$cache/audit.tar" "$nine/summary.tar" "$s/validator.tar" "$s/locked.tar" "$s/hygiene_src.tar" "$s/metadata.tar" "$s6/headers.tar" "$cache/local.tar" "$s/header.tar" | run10 none '(cd result && sha256sum -c --quiet SHA256SUMS)
(cd sprint8 && sha256sum -c --quiet SHA256SUMS)
(cd sprint9 && sha256sum -c --quiet SHA256SUMS)
(cd out && sha256sum -c --quiet SHA256SUMS)
python -u src/roman_lmc_sprint10.py hygiene >&2
(cd out && sha256sum -c --quiet SHA256SUMS)
tar -cf - out' > "$s/hygiene.tar"

tar --format=ustar -cf "$s/retry_src.tar" src/roman_lmc_sprint10.py
cat "$old/src.tar" "$old/final.tar" "$old/checked.tar" "$cache/audit.tar" "$nine/summary.tar" "$s/validator.tar" "$s/locked.tar" "$s/retry_src.tar" "$s/hygiene.tar"  | run10 bridge '(cd result && sha256sum -c --quiet SHA256SUMS)
(cd sprint8 && sha256sum -c --quiet SHA256SUMS)
(cd sprint9 && sha256sum -c --quiet SHA256SUMS)
(cd out && sha256sum -c --quiet SHA256SUMS)
python -u src/roman_lmc_sprint10.py retry >&2
(cd out && sha256sum -c --quiet SHA256SUMS)
tar -cf - out' > "$s/retry.tar"

tar --format=ustar -cf "$s/scene.tar" tmp/roman-lmc-discovery/wfi09-fresh_pixels.npz
tar --format=ustar -cf "$s/scenes_src.tar" src/roman_lmc_sprint10.py
cat "$old/src.tar" "$old/final.tar" "$old/checked.tar" "$cache/audit.tar" "$nine/summary.tar" "$s/validator.tar" "$s/locked.tar" "$s/scenes_src.tar" "$s/retry.tar" "$s/scene.tar" | run10 none '(cd result && sha256sum -c --quiet SHA256SUMS)
(cd sprint8 && sha256sum -c --quiet SHA256SUMS)
(cd sprint9 && sha256sum -c --quiet SHA256SUMS)
(cd out && sha256sum -c --quiet SHA256SUMS)
python -u src/roman_lmc_sprint10.py scenes >&2
(cd out && sha256sum -c --quiet SHA256SUMS)
tar -cf - out' > "$s/scenes.tar"

tar --format=ustar -cf "$s/science_src.tar" src/roman_lmc_sprint10.py
cat "$old/src.tar" "$old/final.tar" "$old/checked.tar" "$cache/audit.tar" "$nine/summary.tar" "$s/validator.tar" "$s/locked.tar" "$s/science_src.tar" "$s/scenes.tar"  | run10 none '(cd result && sha256sum -c --quiet SHA256SUMS)
(cd sprint8 && sha256sum -c --quiet SHA256SUMS)
(cd sprint9 && sha256sum -c --quiet SHA256SUMS)
(cd out && sha256sum -c --quiet SHA256SUMS)
python -u src/roman_lmc_sprint10.py science >&2
(cd out && sha256sum -c --quiet SHA256SUMS)
tar -cf - out' > "$s/science.tar"

mkdir -p "$s/snapshots"
for job in coverage metadata hygiene retry scenes science; do
  tar -xOf "$s/${job}_src.tar" src/roman_lmc_sprint10.py > "$s/snapshots/$job.py"
done
tar --format=ustar -cf "$s/snapshots.tar" scripts/run_roman_lmc_sprint10.sh -C "$s" snapshots
tar --format=ustar -cf "$s/report_src.tar" src/roman_lmc_sprint10.py
cat "$old/src.tar" "$old/final.tar" "$old/checked.tar" "$cache/audit.tar" "$nine/summary.tar" "$s/validator.tar" "$s/locked.tar" "$s/report_src.tar" "$s/science.tar" "$s/snapshots.tar" | run10 none '(cd result && sha256sum -c --quiet SHA256SUMS)
(cd sprint8 && sha256sum -c --quiet SHA256SUMS)
(cd sprint9 && sha256sum -c --quiet SHA256SUMS)
(cd out && sha256sum -c --quiet SHA256SUMS)
for sub in input verified intake; do (cd "out/$sub" && sha256sum -c --quiet SHA256SUMS); done
python -u src/roman_lmc_sprint10.py report >&2
(cd out && sha256sum -c --quiet SHA256SUMS)
tar -cf - out' > "$s/report.tar"

stage="$s/$batch-archive"
mkdir "$stage"
tar -xf "$s/report.tar" -C "$stage"
dest="$stage/out"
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
  sqlite3 -readonly progress.sqlite3 'select id,job,status from runs;' &&
  shasum -a 256 SHA256SUMS)
for sub in intake input verified; do
  (cd "$dest/$sub" && shasum -a 256 --check --quiet SHA256SUMS &&
   [[ $(sqlite3 -readonly progress.sqlite3 "pragma integrity_check; pragma foreign_key_check;") == ok ]] &&
   [[ $(sqlite3 -readonly progress.sqlite3 "select count(*) from runs where status!='succeeded';") == 0 ]])
done
test ! -e "outputs/roman-verification/$batch"
mv "$dest" "outputs/roman-verification/$batch"
cp "outputs/roman-verification/$batch/report.md" docs/research/ROMAN_LMC_SPRINT10.md
echo "Verified $batch"

