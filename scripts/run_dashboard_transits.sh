#!/usr/bin/env bash
# Dashboard launcher for the LMC transit benchmark. The overnight runner detaches,
# so this script waits and then fails if the pinned image or the archive is missing.
set -euo pipefail
cd "$(dirname "$0")/.."
mode=${1:?Choose transits or bright}
prior=${2:?Give an overnight run name}
[[ "$mode" == transits || "$mode" == bright ]]
[[ "$prior" =~ ^[0-9]{8}T[0-9]{6}Z$ && -d "outputs/roman-lmc-night/$prior" ]]
image=sha256:e30b983ce15858ae8408e6eb3e730d16e1580c4f93fb8809b864e65acc5ec502
docker image inspect "$image" >/dev/null
flag=--transits-only
[[ "$mode" == bright ]] && flag=--bright-transits
bash scripts/run_roman_lmc_night.sh --continue-from "$prior" "$flag"
# The night runner prints the container name, work folder, and results folder.
container=$(docker ps --format '{{.Names}}' | awk '/^roman-lmc-night-/ {print; exit}')
[[ -n "$container" ]] || { echo "The transit container did not start" >&2; exit 1; }
echo "waiting for $container"
docker wait "$container"
docker logs "$container"
