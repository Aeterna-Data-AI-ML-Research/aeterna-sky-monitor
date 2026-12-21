#!/usr/bin/env bash
# Offline replay of the six Tier 3 rows from 20261218T092605Z-sprint1.
set -euo pipefail
cd "$(dirname "$0")/.."
export COPYFILE_DISABLE=1
s=tmp/roman-verification/sprint2-inputs
mkdir -p "$s"
if [[ $1 == prepare ]]; then
    # Read only the targeted files. Source paths can span the early header archive
    # and the microstamp archive. The latter contains all 438 supplemental visits.
    python3 -B - <<'PY' > "$s/selection"
import json,csv
from pathlib import Path
s=Path('outputs/roman-verification/20261218T092605Z-sprint1')
d=Path('outputs/roman-lmc-discovery')
r=d/'repeat-audit'
a=Path("outputs/roman-lmc-180283-review/20261212T140500Z")
b=Path("outputs/roman-wfi09-blind45/20261214T110711Z")
for x in (s,d,r,d/'offline-refinement',d/'confirmation',a,b):print(x/'SHA256SUMS')
for x in (s/'leads.json',s/'producer_summary.json',d/'candidate_vetting.json',a/'clock.csv',b/'curves.npz',r/'microstamp_lightcurves.csv',r/'repeat-micro-acquire_report.json'):print(x)
for f in ['independent_lightcurve.csv','dataset_q_photometry.csv','dataset_q_manifest.json']:print(d/'target_followups/wfi09-fresh-8649'/f)
for e in json.load(open(s/'producer_summary.json')):
    if e['tier']!='TIER_3_EXPLORATORY':continue
    k=e['candidate_id']; name='_'.join(k.rsplit('-',1))
    print(s/k/'verification/gate_receipt.json')
    print(d/'candidate_native_stamps'/(name+'.npz'));print(d/'candidate_light_curves'/(name+'.csv'))
    if not k.endswith(('631','8649')):print(d/'confirmation/targets'/(k+'_light_curve.csv'))
for p in ('wfi09-development','wfi09-holdout','wfi09-fresh'):
    print(d/(p+'_extraction.json'));print('tmp/roman-lmc-discovery/'+p+'_pixels.npz')
h=Path('tmp/roman-lmc-discovery/repeat-audit')
micro=json.load(open(r/'repeat-micro-acquire_report.json'))['results']
vis={x['visit'] for x in micro}
for x in csv.DictReader(open(a/'clock.csv')):
    if x['detector']!='WFI09':continue
    i=x['visit'];print((h/'micro-headers' if i in vis else a/'headers')/(i+'.asdf'))
for x in micro:print(h/'micro-stamps'/(x['visit']+'.npz'))
for f in (d/'catalogs').iterdir():
    if f.name.startswith(('wfi09','ogle_iii')):print(f)
for f in Path("data/ogle-lmc").glob("*-ident.dat"):
    if not f.name.startswith("."):print(f)
PY
    tar --format=ustar -cf "$s/selected.tar" -T "$s/selection"
set -eo pipefail
s=tmp/roman-verification/sprint2-inputs
b=outputs/roman-wfi09-blind45/20261214T110711Z
COPYFILE_DISABLE=1 tar --format=ustar -cf "$s/raw.tar" src/{roman_lmc_six_frames,progress}.py "$b"/{manifest.json,SHA256SUMS} outputs/roman-verification/20261218T092605Z-sprint1/{producer_summary.json,SHA256SUMS}
{ cat "$s/raw.tar"; python3 -B -c 'import shutil,sys,json,pathlib
for r in json.load(open(sys.argv[1])):
 p=pathlib.Path("data")/r["path"]
 assert p.resolve().is_relative_to(pathlib.Path("data").resolve())
 print(p.stat().st_size,flush=True)
 with p.open("rb") as f:shutil.copyfileobj(f,sys.stdout.buffer,1048576)' "$b/manifest.json"; } | docker run --rm -i --pull=never --init --read-only --network none --cpus 1.5 --memory 2g --memory-swap 2g --tmpfs /work:rw,exec,size=800m -e TMPDIR=/work -e HOME=/work -e ROMAN_NETWORK_DISABLED=1 -e OMP_NUM_THREADS=1 -e OPENBLAS_NUM_THREADS=1 -e MKL_NUM_THREADS=1 -e PYTHONPATH=/work/src:/work/web/discovery-browser:/work -e PYTHONDONTWRITEBYTECODE=1 -w /work -e NUMEXPR_NUM_THREADS=1 -e PYTHONHASHSEED=20261213 --entrypoint sh sha256:9665fba5e966ddf97c20b23ab5e60f09f3c680f648aabf1b05d49bc8ec462d0c -ec "head -c $(wc -c < "$s/raw.tar") | tar -xf -; python src/roman_lmc_six_frames.py; cat six.npz" > "$s/native45.npz"
shasum -a 256 "$s/native45.npz"
    exit
fi
[[ $1 == replay ]] || { echo "Use prepare then replay" >&2; exit 1; }
run="$(date -u +%Y%m%dT%H%M%SZ)-sprint2"
echo "$run"
native=tmp/roman-verification/sprint2-inputs/native45.npz
test -s "$native" || exit 1
mkdir "tmp/roman-verification/.incoming-$run"
set -eo pipefail
s=tmp/roman-verification/sprint2-inputs
export COPYFILE_DISABLE=1
sources=(src/{progress,roman_lmc_receipts,roman_lmc_open_leads_verify,roman_verification,roman_verification_timing,roman_verification_pixels,roman_block_null,roman_lmc_sprint2,roman_lmc_six_frames}.py docs/protocols/gate_schema.json outputs/roman-wfi09-blind45/20261214T110711Z/manifest.json)
{ docker run --rm --pull=never --init --read-only --network none --cpus 1.5 --memory 2g --memory-swap 2g --tmpfs /work:rw,exec,size=800m -e TMPDIR=/work -e HOME=/work -e ROMAN_NETWORK_DISABLED=1 -e OMP_NUM_THREADS=1 -e OPENBLAS_NUM_THREADS=1 -e MKL_NUM_THREADS=1 -e PYTHONPATH=/work/src:/work/web/discovery-browser:/work -e PYTHONDONTWRITEBYTECODE=1 -w /work -e NUMEXPR_NUM_THREADS=1 -e PYTHONHASHSEED=20261213 --entrypoint sh sha256:d327e7b62587288070c83efebf73cd8ef13f8d278062942255c8d67d0914ce2c -ec 'cd /usr/local/lib/python3.12/site-packages; tar -cf - attr attrs* jsonschema* referencing* rpds*' && tar --format=ustar -cf - "${sources[@]}" $native && cat "$s/selected.tar"; } | docker run --rm -i --pull=never --init --read-only --network none --cpus 1.5 --memory 2g --memory-swap 2g --tmpfs /work:rw,exec,size=800m -e TMPDIR=/work -e HOME=/work -e ROMAN_NETWORK_DISABLED=1 -e OMP_NUM_THREADS=1 -e OPENBLAS_NUM_THREADS=1 -e MKL_NUM_THREADS=1 -e PYTHONPATH=/work/src:/work/web/discovery-browser:/work -e PYTHONDONTWRITEBYTECODE=1 -w /work -e NUMEXPR_NUM_THREADS=1 -e PYTHONHASHSEED=20261213 --entrypoint sh -e ROMAN_VALIDATOR_DIGEST=sha256:9665fba5e966ddf97c20b23ab5e60f09f3c680f648aabf1b05d49bc8ec462d0c -e ROMAN_SCHEMA_DEPENDENCY_IMAGE=sha256:d327e7b62587288070c83efebf73cd8ef13f8d278062942255c8d67d0914ce2c -e ROMAN_ARCHIVE="$PWD/outputs/roman-verification/$run" -e ROMAN_DISCOVERY_ROOT=/work/outputs/roman-lmc-discovery sha256:9665fba5e966ddf97c20b23ab5e60f09f3c680f648aabf1b05d49bc8ec462d0c -ec 'tar --ignore-zeros -xf -
python -u src/roman_lmc_sprint2.py >&2
cd result
sha256sum --check --quiet SHA256SUMS
tar -cf - .' | tar -xf - -C "tmp/roman-verification/.incoming-$run"
cd "tmp/roman-verification/.incoming-$run"
shasum -a 256 --check --quiet SHA256SUMS
echo "validated $run"
cd ../../..
archive="outputs/roman-verification/$run"
mv "tmp/roman-verification/.incoming-$run" "$archive"
python3 -B src/roman_lmc_receipts.py "$archive" tmp/roman-lmc-discovery/progress.sqlite3 docs/protocols/gate_schema.json

