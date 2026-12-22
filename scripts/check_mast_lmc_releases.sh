#!/usr/bin/env bash
# Catalog-only MAST check for new Roman LMC Level-2 listings. Does not download ASDF.
set -euo pipefail
ROOT="$(cd "$(dirname "$0")/.." && pwd)"
cd "$ROOT"
export PYTHONPATH="$ROOT/web/discovery-browser${PYTHONPATH:+:$PYTHONPATH}"
exec python3 "$ROOT/scripts/check_mast_lmc_releases.py" "$@"
