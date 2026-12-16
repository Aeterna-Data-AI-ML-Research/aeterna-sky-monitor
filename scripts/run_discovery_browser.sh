#!/usr/bin/env bash
# Aeterna Sky Monitor — http://127.0.0.1:8080
# https://github.com/Aeterna-Data-AI-ML-Research/aeterna-sky-monitor
# Dockerfile and usage: web/discovery-browser/README.md
set -euo pipefail
cd "$(dirname "$0")/.."
disc="$PWD/tmp/roman-lmc-discovery"
ver="$PWD/tmp/roman-verification"
pubs="$PWD/docs/discoveries"
site="$PWD/site"
if [[ ! -f "$disc/progress.sqlite3" ]]; then
  printf 'Missing discovery ledger: %s\n' "$disc/progress.sqlite3" >&2
  exit 1
fi
if [[ ! -d "$ver" ]]; then
  printf 'Missing verification dir: %s\n' "$ver" >&2
  exit 1
fi
if [[ ! -d "$pubs/variable-stars" ]]; then
  printf 'Missing published discoveries: %s\n' "$pubs/variable-stars" >&2
  exit 1
fi
if [[ ! -f "$site/index.html" ]]; then
  printf 'Missing public site: %s\n' "$site/index.html" >&2
  exit 1
fi
export COPYFILE_DISABLE=1
set -o pipefail
tar --no-xattrs --exclude='._*' --exclude='.DS_Store' -C web/discovery-browser -cf - \
  Dockerfile requirements.txt browser.py app.py static \
  | docker build -t aeterna-sky-monitor -
exec docker run --rm --name aeterna-sky-monitor --read-only --tmpfs /tmp \
  --cpus 1.5 --memory 1g --memory-swap 1g \
  -p 127.0.0.1:8080:8080 \
  -e ROMAN_DISCOVERY_ROOT=/data/discovery \
  -e ROMAN_VERIFICATION_ROOT=/data/verification \
  -e ROMAN_DISCOVERIES_ROOT=/data/discoveries \
  -e ROMAN_SITE_ROOT=/data/site \
  --mount "type=bind,src=$disc,dst=/data/discovery,readonly" \
  --mount "type=bind,src=$ver,dst=/data/verification,readonly" \
  --mount "type=bind,src=$pubs,dst=/data/discoveries,readonly" \
  --mount "type=bind,src=$site,dst=/data/site,readonly" \
  aeterna-sky-monitor
