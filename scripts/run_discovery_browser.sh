#!/usr/bin/env bash
# Browse local discovery SQLite, screening, light curves, and stamps at http://127.0.0.1:8080
# Dockerfile and usage: web/discovery-browser/README.md
set -euo pipefail
cd "$(dirname "$0")/.."
disc="$PWD/tmp/roman-lmc-discovery"
ver="$PWD/tmp/roman-verification"
if [[ ! -f "$disc/progress.sqlite3" ]]; then
  printf 'Missing discovery ledger: %s\n' "$disc/progress.sqlite3" >&2
  exit 1
fi
if [[ ! -d "$ver" ]]; then
  printf 'Missing verification dir: %s\n' "$ver" >&2
  exit 1
fi
export COPYFILE_DISABLE=1
set -o pipefail
tar --no-xattrs --exclude='._*' --exclude='.DS_Store' -C web/discovery-browser -cf - \
  Dockerfile requirements.txt browser.py app.py static \
  | docker build -t roman-discovery-browser -
exec docker run --rm --read-only --tmpfs /tmp \
  --cpus 1.5 --memory 1g --memory-swap 1g \
  -p 127.0.0.1:8080:8080 \
  -e ROMAN_DISCOVERY_ROOT=/data/discovery \
  -e ROMAN_VERIFICATION_ROOT=/data/verification \
  --mount "type=bind,src=$disc,dst=/data/discovery,readonly" \
  --mount "type=bind,src=$ver,dst=/data/verification,readonly" \
  roman-discovery-browser
