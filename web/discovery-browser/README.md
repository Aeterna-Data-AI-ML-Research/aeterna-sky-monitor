# Aeterna Sky Monitor

Local dashboard for [Aeterna Sky Monitor](https://github.com/Aeterna-Data-AI-ML-Research/aeterna-sky-monitor).

Read-only web UI over the discovery ledger: `progress.sqlite3`, screening JSON, light curves, and native stamps.

## Start

From the repository root, with Docker running and discovery files under `tmp/`:

```sh
bash scripts/run_discovery_browser.sh
```

Open [http://127.0.0.1:8080](http://127.0.0.1:8080).

The launcher refuses to start if `tmp/roman-lmc-discovery/progress.sqlite3` is missing (so Docker cannot create empty bind-mount dirs). It builds [`Dockerfile`](Dockerfile) (tar stream, so macOS `._*` xattr errors are skipped) and mounts:

| Host path | Container path | Mode |
| --- | --- | --- |
| `tmp/roman-lmc-discovery` | `/data/discovery` | read-only |
| `tmp/roman-verification` | `/data/verification` | read-only |

Stop with Ctrl-C. The container uses `--rm`.

## What you can do

- Dashboard: last scan, waiting stars, open findings, pipeline runs
- Charts: how the last scan ended, pipeline activity, discovery scores, photos on hand for waiting stars
- Time filter: 24 hours / 7 days / 30 days / all time
- Open a star: period, catalog cone, light curve, median stamp
- Search any star id

This does not download MAST exposures or re-run discovery.

## Dockerfile (manual)

```sh
cd web/discovery-browser
docker build -t aeterna-sky-monitor .
docker run --rm --read-only --tmpfs /tmp --cpus 1.5 --memory 1g --memory-swap 1g \
  -p 127.0.0.1:8080:8080 \
  -e ROMAN_DISCOVERY_ROOT=/data/discovery \
  -e ROMAN_VERIFICATION_ROOT=/data/verification \
  --mount "type=bind,src=$(cd ../.. && pwd)/tmp/roman-lmc-discovery,dst=/data/discovery,readonly" \
  --mount "type=bind,src=$(cd ../.. && pwd)/tmp/roman-verification,dst=/data/verification,readonly" \
  aeterna-sky-monitor
```

On a macOS volume where `docker build .` fails with `failed to xattr …/._*`, use the root launcher instead of a directory build.

Health check: `GET /api/health`.
