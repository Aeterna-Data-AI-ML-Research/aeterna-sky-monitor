#!/usr/bin/env bash
# Whole-archive watcher: new Roman files in any program, and where the same sky was photographed repeatedly.
# Reads the public MAST catalog only. Options: --json --limit
set -euo pipefail
cd "$(dirname "$0")/.."
exec python3 scripts/watch_mast_archive.py run "$@"
