# Local research dashboard

Graphic local web server for [Aeterna Sky Monitor](https://github.com/Aeterna-Data-AI-ML-Research/aeterna-sky-monitor).

Use this when you already have discovery files on disk and want to browse them in a browser: `progress.sqlite3`, screening JSON, light curves, and native stamps. It is read-only. It does not download MAST exposures and does not re-run discovery.

This is not the [published GitHub Pages site](https://aeterna-data-ai-ml-research.github.io/aeterna-sky-monitor/site/). That static site is a separate Docker preview on port 8000; see [docs/DASHBOARD.md](../../docs/DASHBOARD.md#serve-with-docker).

## Need

- Docker running
- Repository root as the working directory
- `tmp/roman-lmc-discovery/progress.sqlite3`
- `tmp/roman-verification/` (screening JSON from local research runs)

## Start

```sh
bash scripts/run_discovery_browser.sh
```

Open [http://127.0.0.1:8080](http://127.0.0.1:8080) on this machine only (`127.0.0.1`).

The launcher refuses to start if the SQLite ledger is missing, so Docker cannot create empty bind-mount directories. It builds [`Dockerfile`](Dockerfile) from a tar stream (skips macOS `._*` xattr errors) and mounts:

| Host path | Container path | Mode |
| --- | --- | --- |
| `tmp/roman-lmc-discovery` | `/data/discovery` | read-only |
| `tmp/roman-verification` | `/data/verification` | read-only |
| `docs/discoveries` | `/data/discoveries` | read-only |
| `site` | `/data/site` | read-only |

The image and container are named `aeterna-sky-monitor`. Stop with Ctrl-C. The container uses `--rm`.

Health check: `GET /api/health`.

## What you can do

- Published findings: the five verified articles (WFI01-820, WFI09-184508, WFI09-212287, LMC-1272, WFI09-180283) with tier and a link to the report
- Dashboard: last scan, waiting stars (need more photos), open findings, pipeline runs
- Charts: how the last scan ended, pipeline activity, discovery scores, photos on hand for waiting stars
- Top findings ranked by score (human names such as WFI01-820)
- Time filter: 24 hours / 7 days / 30 days / all time
- Open a star: period, catalog cone, light curve, median stamp
- Search any star id

## Dockerfile (manual)

Prefer the root launcher above. On a macOS volume, `docker build .` inside this folder often fails with `failed to xattr …/._*`.

```sh
cd web/discovery-browser
docker build -t aeterna-sky-monitor .
docker run --rm --name aeterna-sky-monitor --read-only --tmpfs /tmp --cpus 1.5 --memory 1g --memory-swap 1g \
  -p 127.0.0.1:8080:8080 \
  -e ROMAN_DISCOVERY_ROOT=/data/discovery \
  -e ROMAN_VERIFICATION_ROOT=/data/verification \
  -e ROMAN_DISCOVERIES_ROOT=/data/discoveries \
  -e ROMAN_SITE_ROOT=/data/site \
  --mount "type=bind,src=$(cd ../.. && pwd)/tmp/roman-lmc-discovery,dst=/data/discovery,readonly" \
  --mount "type=bind,src=$(cd ../.. && pwd)/tmp/roman-verification,dst=/data/verification,readonly" \
  --mount "type=bind,src=$(cd ../.. && pwd)/docs/discoveries,dst=/data/discoveries,readonly" \
  --mount "type=bind,src=$(cd ../.. && pwd)/site,dst=/data/site,readonly" \
  aeterna-sky-monitor
```
