#!/usr/bin/env bash
# Aeterna Sky Monitor — http://127.0.0.1:8080
# https://github.com/Aeterna-Data-AI-ML-Research/aeterna-sky-monitor
# Dockerfile and usage: web/discovery-browser/README.md
# host (default): local server that can start scans. ROMAN_DASHBOARD_PORT changes the port
# view: Docker read-only UI
set -euo pipefail
cd "$(dirname "$0")/.."
disc="$PWD/tmp/roman-lmc-discovery"
ver="$PWD/tmp/roman-verification"
pubs="$PWD/docs/discoveries"
site="$PWD/site"
outputs="$PWD/outputs"
port="${ROMAN_DASHBOARD_PORT:-8080}"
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
if [[ ! -d "$outputs" ]]; then
  printf 'Missing results: %s\n' "$outputs" >&2
  exit 1
fi

run_view() {
  export COPYFILE_DISABLE=1
  set -o pipefail
  tar --no-xattrs --exclude='._*' --exclude='.DS_Store' -C web/discovery-browser -cf - \
    Dockerfile requirements.txt browser.py app.py jobs.py results.py sources.py static \
    | docker build -t aeterna-sky-monitor -
  exec docker run --rm --name aeterna-sky-monitor --read-only --tmpfs /tmp \
    --cpus 1.5 --memory 1g --memory-swap 1g \
    -p "127.0.0.1:$port:8080" \
    -e ROMAN_DISCOVERY_ROOT=/data/discovery \
    -e ROMAN_VERIFICATION_ROOT=/data/verification \
    -e ROMAN_DISCOVERIES_ROOT=/data/discoveries \
    -e ROMAN_SITE_ROOT=/data/site \
    -e ROMAN_OUTPUTS_ROOT=/data/outputs \
    --mount "type=bind,src=$outputs,dst=/data/outputs,readonly" \
    --mount "type=bind,src=$disc,dst=/data/discovery,readonly" \
    --mount "type=bind,src=$ver,dst=/data/verification,readonly" \
    --mount "type=bind,src=$pubs,dst=/data/discoveries,readonly" \
    --mount "type=bind,src=$site,dst=/data/site,readonly" \
    aeterna-sky-monitor
}

run_host() {
  local venv="$PWD/web/discovery-browser/.venv"
  local py="$venv/bin/python"
  if [[ ! -x "$py" ]]; then
    python3 -m venv "$venv"
  fi
  if curl -fsS -m 3 "http://127.0.0.1:$port/api/health" >/dev/null 2>&1; then
    printf 'The dashboard is already running: http://127.0.0.1:%s\n' "$port" >&2
    printf 'Stop it with Ctrl-C in its terminal, then start it again to load new code.\n' >&2
    exit 1
  fi
  "$py" -m pip install -q -r web/discovery-browser/requirements.txt
  docker rm -f aeterna-sky-monitor >/dev/null 2>&1 || true
  export COPYFILE_DISABLE=1
  export ROMAN_DISCOVERY_ROOT="$disc"
  export ROMAN_VERIFICATION_ROOT="$ver"
  export ROMAN_DISCOVERIES_ROOT="$pubs"
  export ROMAN_SITE_ROOT="$site"
  export ROMAN_REPO_ROOT="$PWD"
  export ROMAN_JOBS_ENABLED=1
  export OMP_NUM_THREADS=1
  export OPENBLAS_NUM_THREADS=1
  export MKL_NUM_THREADS=1
  export PYTHONDONTWRITEBYTECODE=1
  export PYTHONUNBUFFERED=1
  cd web/discovery-browser
  exec "$py" -m uvicorn app:app --host 127.0.0.1 --port "$port"
}

case "${1:-host}" in
  view) run_view ;;
  host) run_host ;;
  -h|--help)
    printf 'usage: %s [host|view]\n' "${0##*/}"
    printf '  host  local server; scans are on (default)\n'
    printf '  view  Docker read-only UI\n'
    ;;
  *)
    printf 'unknown command: %s (try host or view)\n' "$1" >&2
    exit 2
    ;;
esac
