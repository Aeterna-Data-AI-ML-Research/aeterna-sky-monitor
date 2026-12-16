#!/usr/bin/env bash
# Browse local discovery SQLite, screening, light curves, and stamps at http://127.0.0.1:8080
# Dockerfile and usage: web/discovery-browser/README.md
set -euo pipefail
cd "$(dirname "$0")/.."
export COPYFILE_DISABLE=1
set -o pipefail
tar --no-xattrs --exclude='._*' --exclude='.DS_Store' -C web/discovery-browser -cf - \
  Dockerfile requirements.txt browser.py app.py static \
  | docker build -t roman-discovery-browser -
exec docker run --rm --cpus 1.5 --memory 1g --memory-swap 1g \
  -p 127.0.0.1:8080:8080 \
  -e ROMAN_DISCOVERY_ROOT=/data/discovery \
  -e ROMAN_VERIFICATION_ROOT=/data/verification \
  --mount "type=bind,src=$PWD/tmp/roman-lmc-discovery,dst=/data/discovery,readonly" \
  --mount "type=bind,src=$PWD/tmp/roman-verification,dst=/data/verification,readonly" \
  roman-discovery-browser
