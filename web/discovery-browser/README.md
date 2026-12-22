# Local research dashboard

Graphic local web server for [Aeterna Sky Monitor](https://github.com/Aeterna-Data-AI-ML-Research/aeterna-sky-monitor).

Use this when you already have discovery files on disk and want to browse them in a browser: `progress.sqlite3`, screening JSON, light curves, and native stamps.

The default launcher (`host`) can start a new search from the page and show live progress. That search only runs the finder on photos already on this computer. **Downloaded sources** in the sidebar opens that list. On **Downloaded sources**, the header button is **Check for new files**. It asks MAST whether Dataset M 1018 F146 or Dataset Q 1006 F146 has exposures that are not on disk. **Select files to download** opens that list grouped by detector and date, with the visit and program on each row. Click a detector row for a map and counts of the files already saved.

This is not the [published GitHub Pages site](https://aeterna-data-ai-ml-research.github.io/aeterna-sky-monitor/site/). That static site is a separate Docker preview on port 8000; see [docs/DASHBOARD.md](../../docs/DASHBOARD.md#serve-with-docker).

## Need

- Repository root as the working directory
- `tmp/roman-lmc-discovery/progress.sqlite3`
- `tmp/roman-verification/` (screening JSON from local research runs)
- Python 3 with `venv` (for the default `host` server)
- Docker running, if you want **Start new scan** (the finder still uses the science image) or the read-only `view` container

## Start

```sh
bash scripts/run_discovery_browser.sh
```

Open [http://127.0.0.1:8080](http://127.0.0.1:8080) on this machine only (`127.0.0.1`).

The default `host` mode installs pinned FastAPI/Uvicorn into `web/discovery-browser/.venv`, binds localhost, and turns **Start new scan** on. Stop with Ctrl-C.

On the page, **Start new scan** starts the finder. The same button becomes **Pause scan** and **Resume scan**. While the scan is running, paused, or failed, click the status chip (**Scan in progress**, **Scan paused**, **Scan stopped**, or **Scan failed**) to open the live progress modal. It shows this run’s pipeline steps, elapsed time, ETA, stars scored, alerts, a small sky of alerts, and the event feed. The elapsed clock and progress bar keep moving while the finder runs. **Stop** on the chip ends the job and does not open the modal. **Dismiss** clears a stopped or failed chip. Pause, Resume, and Stop inside the modal use the same controls. Those actions send a local header so another website cannot start a scan on this server.

Read-only Docker UI (no search from the page):

```sh
bash scripts/run_discovery_browser.sh view
```

`view` refuses to start if the SQLite ledger is missing, so Docker cannot create empty bind-mount directories. It builds [`Dockerfile`](Dockerfile) from a tar stream (skips macOS `._*` xattr errors) and mounts:

| Host path | Container path | Mode |
| --- | --- | --- |
| `tmp/roman-lmc-discovery` | `/data/discovery` | read-only |
| `tmp/roman-verification` | `/data/verification` | read-only |
| `docs/discoveries` | `/data/discoveries` | read-only |
| `site` | `/data/site` | read-only |

The image and container are named `aeterna-sky-monitor`. Stop with Ctrl-C. The container uses `--rm`.

Health check: `GET /api/health` (`jobs` is `true` in `host` mode).

## Run a new search

On the dashboard, **Start new scan** starts `scripts/run_roman_lmc_discovery.sh search` (existing photos only). The same button becomes **Pause scan** and **Resume scan**. Click the in-progress status chip to open the live progress modal. Its counts, progress bar, elapsed time, and ETA are for this run. The page polls `GET /api/jobs` about every 1.5 seconds while a scan is running, and the open modal refreshes the clock about once a second. It shows:

- scanning / paused / succeeded / failed
- stars scored, interesting alerts, and fields written so far
- a sky of live alerts (sized by score) as they appear in SQLite
- the latest pipeline events
- the log tail
- **Stop**, which ends the running job

Only one search at a time. The scan does not launch the science MAST acquire script. New exposures are the separate sidebar download. If the pinned finder image `sha256:e30b983c…` is not on this computer, the dashboard uses the local ARM64 rebuild `sha256:9665fba5…` (`roman-lmc-pilot:wfi10-rebuild-20261211`) and does not retag it as the old digest.

A command-line catalog check, without downloading ASDF files, is `bash scripts/check_mast_lmc_releases.sh` from the repository root. It reuses this search client and MAST CAOM TAP.

## What you can do

- Run a new search from the page and watch progress (`host` mode)
- Published findings: the five verified articles (WFI01-820, WFI09-184508, WFI09-212287, LMC-1272, WFI09-180283) with tier and a link to the report
- Dashboard: last scan, waiting stars (need more photos), open findings, pipeline runs
- Charts: how the last scan ended, pipeline activity, discovery scores, photos on hand for waiting stars
- Top findings ranked by score (human names such as WFI01-820)
- Time filter: 24 hours / 7 days / 30 days / all time
- Open a star: period, catalog cone, light curve, median stamp
- Search any star id

## Dockerfile (manual)

Prefer the root launcher above. On a macOS volume, `docker build .` inside this folder often fails with `failed to xattr …/._*`. This path is view-only.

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
