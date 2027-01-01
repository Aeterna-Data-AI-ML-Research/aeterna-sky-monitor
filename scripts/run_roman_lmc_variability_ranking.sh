#!/usr/bin/env bash
# Exploratory variability ranking of the archived light curves. Offline, read-only inputs, no image pulls.
# Options: --min-period-h --max-period-h --min-points --review-percent --max-shared-trend --seed
# The code must be committed, because the result records the commit. For a trial: ALLOW_UNCOMMITTED=1.
set -euo pipefail
cd "$(dirname "$0")/.."
source scripts/code_state.sh
code_state src scripts/run_roman_lmc_variability_ranking.sh scripts/code_state.sh
batch=$(date -u +%Y%m%dT%H%M%SZ)
archive=outputs/roman-lmc-variability-ranking
s=tmp/roman-lmc-variability-ranking/$batch
mkdir -p "$s/result" "$archive"
trap 'rm -rf "$s"' EXIT
export COPYFILE_DISABLE=1
python3 -B - "$s" <<'PY'
import ast
import sys
import tarfile
from pathlib import Path

modules = set()
def walk(name):
    path = Path(f"src/{name}.py")
    if path in modules or not path.is_file():
        return
    modules.add(path)
    for node in ast.walk(ast.parse(path.read_text())):
        if isinstance(node, ast.ImportFrom) and node.module:
            walk(node.module)
        elif isinstance(node, ast.Import):
            for alias in node.names:
                walk(alias.name)
walk("roman_lmc_variability_ranking")
o = Path("outputs")
files = [*modules, *Path("data/ogle-lmc").glob("[!.]*-ident.dat"),
         Path("docs/research/roman-lmc-classes/shortlist.csv"),
         *Path("docs/dataset").glob("zenodo_*/provenance/build.json"),
         *Path(o/"roman-lmc-discovery/catalogs").glob("[!.]*")]
for root, names in {
        "roman-lmc-class-search/20261213T174013Z": ["canonical.npz", "ingest.json", "SHA256SUMS"],
        "roman-lmc-class-search/20261213T192505Z": ["holdout_scores.json", "SHA256SUMS"],
        "roman-lmc-discovery": ["candidate_vetting.json", "SHA256SUMS"],
        "roman-verification/20261218T092605Z-sprint1": ["producer_summary.json", "SHA256SUMS"]}.items():
    files += [o/root/name for name in names]
with tarfile.open(Path(sys.argv[1])/"data.tar", "w") as tar:
    for path in sorted(files):
        tar.add(path)
PY
image=sha256:9665fba5e966ddf97c20b23ab5e60f09f3c680f648aabf1b05d49bc8ec462d0c
docker run --rm --name roman-lmc-variability-ranking --pull=never -i --init --read-only --network none --cpus 1.5 --memory 2g --memory-swap 2g \
    --cap-drop ALL --security-opt no-new-privileges \
    --tmpfs /work:rw,size=400m -w /work -e TMPDIR=/work -e HOME=/work -e ROMAN_NETWORK_DISABLED=1 \
    -e OMP_NUM_THREADS=1 -e MKL_NUM_THREADS=1 -e NUMEXPR_NUM_THREADS=1 -e OPENBLAS_NUM_THREADS=1 \
    -e PYTHONHASHSEED=0 -e PYTHONDONTWRITEBYTECODE=1 -e PYTHONPATH=/work/src \
    -e CODE_COMMIT="$code_commit" -e CODE_COMMITTED="$code_committed" \
    -e BATCH="$batch" -e IMAGE="$image" --entrypoint sh "$image" -ec '
        tar --no-same-owner -xf -
        python -u src/roman_lmc_variability_ranking.py "$@" >&2
        tar -C result -cf - .
    ' sh "$@" < "$s/data.tar" > "$s/result.tar"
tar -xf "$s/result.tar" -C "$s/result"
(cd "$s/result"
 shasum -a 256 --check --quiet SHA256SUMS
 [[ $(sqlite3 -readonly progress.sqlite3 'pragma integrity_check; pragma foreign_key_check;') == ok ]])
test ! -e "$archive/$batch"
mv "$s/result" "$archive/$batch"
echo "$archive/$batch"
