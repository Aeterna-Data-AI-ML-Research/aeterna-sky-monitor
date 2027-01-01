#!/usr/bin/env bash
# Rebuild the static homepage sky map from the sealed discovery exposure and article files.
set -euo pipefail
cd "$(dirname "$0")/.."
image=sha256:9665fba5e966ddf97c20b23ab5e60f09f3c680f648aabf1b05d49bc8ec462d0c
test -f data/lmc-sample/r0101802001001001001_0001_wfi09_f146_cal.asdf
test -d tmp/roman-lmc-graphics/wheels
mkdir -p tmp/roman-lmc-graphics/map
docker run --rm --pull=never --init --network none --cpus 1.5 --memory 2g --memory-swap 2g \
  -e OMP_NUM_THREADS=1 -e OPENBLAS_NUM_THREADS=1 -e MKL_NUM_THREADS=1 \
  -e TMPDIR=/night -e MPLCONFIGDIR=/night/matplotlib -e PYTHONDONTWRITEBYTECODE=1 \
  -e PYTHONPATH=/app/src:/opt/roman-graphics \
  -v "$PWD/src:/app/src:ro" -v "$PWD/scripts:/app/scripts:ro" \
  -v "$PWD/config/roman-graphics-requirements.txt:/graphics-requirements:ro" \
  -v "$PWD/tmp/roman-lmc-graphics/wheels:/wheels:ro" \
  -v "$PWD/tmp/roman-lmc-graphics/map:/night" \
  -v "$PWD/docs:/repo/docs:ro" -v "$PWD/data:/science:ro" \
  -v "$PWD/site:/repo/site" \
  -w /repo --entrypoint /bin/sh "$image" -ec '
    mkdir -p /opt/roman-wheel-build
    TMPDIR=/opt/roman-wheel-build python -m pip install --disable-pip-version-check --no-index \
      --find-links=/wheels --require-hashes --no-deps --target=/opt/roman-graphics -r /graphics-requirements
    python /app/scripts/render_dashboard_map.py
  '
