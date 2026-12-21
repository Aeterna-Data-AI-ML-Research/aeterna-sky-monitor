#!/usr/bin/env bash
# Rebuild Sprint 4 inputs from the existing archives. No image pulls or catalog requests.
set -euo pipefail
cd "$(dirname "$0")/.."
s=tmp/roman-verification/$(date -u +%Y%m%dT%H%M%SZ)-sprint4-inputs
mkdir -p "$s"
export COPYFILE_DISABLE=1
python3 -B - "$s" <<'PY'
from pathlib import Path
import sys,tarfile
s=Path(sys.argv[1])
o=Path('outputs')
archives={'roman-lmc-class-search/20261213T174013Z':['canonical.npz','ingest.json','star_provenance.csv'],
'roman-known-objects-validation/20261213T205947Z/phase_a':['blind_stage_b/canonical.npz','blind_stage_b/ingest.json','ground_truth_sealed.json'],
'roman-lmc-discovery/repeat-audit':['microstamp_lightcurves.csv'],
'roman-verification/20261218T100145Z-sprint3':['cases.csv','inputs.json','window_test.csv'],
'roman-lmc-discovery':['catalogs/ogle_iii_lpv_ident.dat']}
with tarfile.open(s/'data.tar','w') as t:
    for root,files in archives.items():
        for name in files+['SHA256SUMS']:
            t.add(o/root/name)
    for f in sorted(Path('data/ogle-lmc').glob('*-ident.dat')):
        t.add(f)
PY
python3 -B - <<'PY' > "$s/modules"
from pathlib import Path
import ast
files=set()
def walk(n):
 p=Path("src/"+n+".py")
 if not p.exists() or n in files:return
 files.add(n)
 for a in ast.parse(p.read_text()).body:
  if isinstance(a,ast.ImportFrom):walk(a.module)
  if isinstance(a,ast.Import):
   for v in a.names:walk(v.name)
walk("catalog_match")
for f in sorted(files):print("src/"+f+".py")
PY
tar --format=ustar -cf "$s/modules.tar" -T "$s/modules"
image=sha256:9665fba5e966ddf97c20b23ab5e60f09f3c680f648aabf1b05d49bc8ec462d0c
for suffix in "" "_sensitivity"; do
    batch=$(date -u +%Y%m%dT%H%M%SZ-sprint4)${suffix//_/-}
    echo "$batch"
    files=(src/roman_lmc_class_scoring.py src/roman_lmc_class_a2.py src/roman_lmc_sprint4.py)
    if [[ -n $suffix ]]; then files+=(src/roman_lmc_sprint4_sensitivity.py); fi
    { cat "$s/data.tar" "$s/modules.tar" && tar --format=ustar -cf - "${files[@]}"; } |
        docker run --rm --pull=never -i --init --read-only --network none --cpus 1.5 --memory 2g --memory-swap 2g \
        --tmpfs /work:rw,size=520m -w /work -e TMPDIR=/work -e HOME=/work -e ROMAN_NETWORK_DISABLED=1 \
        -e OMP_NUM_THREADS=1 -e MKL_NUM_THREADS=1 -e NUMEXPR_NUM_THREADS=1 -e OPENBLAS_NUM_THREADS=1 \
        -e PYTHONHASHSEED=20261213 -e PYTHONDONTWRITEBYTECODE=1 -e PYTHONPATH=/work/src -e ROMAN_CLASS_VOLUME=1 \
        --entrypoint sh -e BATCH="$batch" -e IMAGE="$image" -e SUFFIX="$suffix" "$image" -ec '
            tar --ignore-zeros -xf -
            python -u "src/roman_lmc_sprint4${SUFFIX}.py" >&2
            cd result
            sha256sum -c --quiet SHA256SUMS
            tar -cf - .
        ' > "$s/$batch.tar"
    stage="$s/$batch"
    mkdir "$stage"
    tar -xf "$s/$batch.tar" -C "$stage"
    (cd "$stage"
     shasum -a 256 --check --quiet SHA256SUMS
     [[ $(sqlite3 -readonly progress.sqlite3 'pragma integrity_check; pragma foreign_key_check;') == ok ]]
     sqlite3 -readonly progress.sqlite3 'select job,status from runs;')
    test ! -e "outputs/roman-verification/$batch"
    mv "$stage" "outputs/roman-verification/$batch"
done
