# Local research dashboard

Graphic local web server for [Aeterna Sky Monitor](https://github.com/Aeterna-Data-AI-ML-Research/aeterna-sky-monitor).

Use this when you already have discovery files on disk and want to browse them in a browser: `progress.sqlite3`, screening JSON, light curves, and native stamps.

The default launcher (`host`) can start every discovery search from the page, change its settings, show live progress and list saved results. See [Run a scan](#run-a-scan). Archive watch and the LMC release check stay catalog helpers. Catalog downloads stay on Downloaded sources. **Downloaded sources** in the sidebar opens that list. On **Downloaded sources**, the header button is **Check for new files**. It asks MAST for Dataset M 1018 F146, Dataset Q 1006 F146, and later LMC listings such as program 1028. **Select files to download** opens that catalog grouped by detector and date. Each row is marked **Already downloaded** or **Not on this computer**. Choose files that are not on disk, then **Download selected**. A transfer is digest-checked and refused when MAST supplies no digest. Click a detector row for a map and counts of the files already saved.

This is not the [published GitHub Pages site](https://aeterna-data-ai-ml-research.github.io/aeterna-sky-monitor/site/). That static site is a separate Docker preview on port 8000; see [docs/DASHBOARD.md](../../docs/DASHBOARD.md#serve-with-docker).

## Need

- Repository root as the working directory
- `tmp/roman-lmc-discovery/progress.sqlite3`
- `tmp/roman-verification/` (screening JSON from local research runs)
- Python 3 with `venv` (for the default `host` server)
- Docker running, if you want to run a scan (all but the release check use the science image) or the read-only `view` container

## Start

```sh
bash scripts/run_discovery_browser.sh
```

Open [http://127.0.0.1:8080](http://127.0.0.1:8080) on this machine only (`127.0.0.1`).

The default `host` mode installs pinned FastAPI/Uvicorn into `web/discovery-browser/.venv`, binds localhost, and turns scans on. Stop with Ctrl-C. Start it again after updating the code, because a running server keeps the old version. `ROMAN_DASHBOARD_PORT=8081` uses another port.

On the page, **Start new scan** opens the **New scan** tab. While a scan runs, the same button becomes **Pause scan** and **Resume scan**. While the scan is running, paused, or failed, click the status chip (**Scan in progress**, **Scan paused**, **Scan stopped**, or **Scan failed**) to open the live progress modal. For the finder it shows this run’s pipeline steps, elapsed time, ETA, stars scored, alerts, a small sky of alerts, and the event feed. The elapsed clock and progress bar keep moving while the finder runs. **Stop** on the chip ends the job and does not open the modal. **Dismiss** clears a stopped or failed chip. Pause, Resume, and Stop inside the modal use the same controls. Those actions send a local header so another website cannot start a scan on this server.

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
| `outputs` | `/data/outputs` | read-only |

The image and container are named `aeterna-sky-monitor`. Stop with Ctrl-C. The container uses `--rm`.

Health check: `GET /api/health` (`jobs` is `true` in `host` mode).

## Run a scan

Open **New scan** in the sidebar. Each card starts one scan. Change a setting, press **Start**, or press **Reset to defaults**. Values outside the limits are refused before anything starts.

| Scan | Script | Settings (default, limits) | Time |
| --- | --- | --- | --- |
| Search existing photos | `run_roman_lmc_discovery.sh search` | Include `wfi09-fresh` (off) | 2 to 6 min |
| Rank stars by variability | `run_roman_lmc_variability_ranking.sh` | Shortest period (0.45 h, 0.2–6), longest period (12 h, 1–48), fewest measurements (40, 24–400), review the top (1%, 0.1–5), shared trend limit (0.5, 0.1–1), random seed | about 1 min |
| Check stars in the pixels | `run_roman_lmc_star_checks.sh` | Stars (1 to 4 names), neighbor window (15 min, 6–60), control stars (30, 10–60) | 3 to 8 min per star |
| Watch the whole Roman archive | `watch_mast_archive.sh` | Regions to list (15, 5–25) | about 3 min the first time, then under 1 min, needs the internet |
| Check for new LMC releases | `check_mast_lmc_releases.sh` | none | 1 to 2 min, needs the internet |

The scripts take the same settings on the command line, for example `--min-period-h 0.3`. The finder's thresholds and the pixel gate are frozen, so they are not settings. Results of the ranking and the star checks are exploratory and promote nothing.

Below the cards, the tab lists saved runs from `outputs/roman-lmc-variability-ranking/` and `outputs/roman-lmc-star-checks/` after checking their `SHA256SUMS`. A run with changed settings says so. **Check pixels** on a ranked WFI09 star fills in the star form.

One scan runs at a time. The first three run offline in a container limited to 1.5 CPUs and 2 GiB. The page warns when the computer is already busy.

The ranking and the star checks save the commit and the checksums of their source files with each result. They stop when `src/` or their script differs from the last commit. To try out uncommitted code, start the script or the dashboard with `ALLOW_UNCOMMITTED=1`; the result then says that its code was not committed.

### Live progress

Click the in-progress status chip to open the live progress modal. Its counts, progress bar, elapsed time, and ETA are for this run. The page polls `GET /api/jobs` about every 1.5 seconds while a scan is running, and the open modal refreshes the clock about once a second. For the finder it shows:

- scanning / paused / succeeded / failed
- stars scored, interesting alerts, and fields written so far
- a sky of live alerts (sized by score) as they appear in SQLite
- the latest pipeline events
- the log tail
- **Stop**, which ends the running job

The other scans show the elapsed time, their settings, the latest output line, and the saved stats when the run has finished.

The finder does not launch the science MAST acquire script. New exposures are the separate sidebar download. If the pinned finder image `sha256:e30b983c…` is not on this computer, the dashboard uses the local ARM64 rebuild `sha256:9665fba5…` (`roman-lmc-pilot:wfi10-rebuild-20261211`) and does not retag it as the old digest.

Two command-line catalog checks download no ASDF files. `bash scripts/watch_mast_archive.sh` covers every Roman program and maps repeated sky ([guide](../../docs/ARCHIVE_WATCH.md)). `bash scripts/check_mast_lmc_releases.sh` covers the LMC lists and reuses this search client.

## What you can do

- Run every discovery search from the page with its own settings and watch progress (`host` mode)
- Read saved results for those searches, including catalog ranking, few-visit, moving objects, stamp checks, and known asteroids
- Published findings: the six candidate articles (WFI09-2986, WFI01-820, WFI09-184508, WFI09-212287, LMC-1272, WFI09-180283) with tier and a link to the report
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
  -e ROMAN_OUTPUTS_ROOT=/data/outputs \
  --mount "type=bind,src=$(cd ../.. && pwd)/tmp/roman-lmc-discovery,dst=/data/discovery,readonly" \
  --mount "type=bind,src=$(cd ../.. && pwd)/tmp/roman-verification,dst=/data/verification,readonly" \
  --mount "type=bind,src=$(cd ../.. && pwd)/docs/discoveries,dst=/data/discoveries,readonly" \
  --mount "type=bind,src=$(cd ../.. && pwd)/site,dst=/data/site,readonly" \
  --mount "type=bind,src=$(cd ../.. && pwd)/outputs,dst=/data/outputs,readonly" \
  aeterna-sky-monitor
```
