# Aeterna Sky Monitor

**Aeterna Sky Monitor** is an open, reproducible framework for independent researchers studying how the sky changes over time. It uses public space-telescope observations to search for variable stars, eclipses, isolated dimmings and brightenings, starting with the **Nancy Grace Roman Space Telescope**.

The central question is whether a change in brightness comes from the target star, a nearby source or the detector. The framework measures light on the original detector pixels, tests signals on separate observations and records the evidence for accepting, deferring or rejecting each claim.

[Explore the sky map and dashboard](https://aeterna-data-ai-ml-research.github.io/aeterna-sky-monitor/site/) · [Run the local research dashboard](#run-the-local-research-dashboard) · [Read the verification protocol](docs/protocols/VERIFICATION_PROTOCOL.md) · [Browse the documentation](docs/README.md)

## How the framework works

| Step | What happens |
| --- | --- |
| **1. Fetch** | Check sky coverage and cadence, acquire calibrated native-pixel cutouts, compare local SHA-256 to the archive-supplied digest (never an ETag) and record identifiers. Resume from cache only when the locked cutout hash still matches. |
| **2. Scan** | Search light curves offline without catalog labels. Test timing on held-out visits and use the pixels to locate the changing light. |
| **3. Catalog** | Compare sky positions and periods against 25 catalogs. An empty search leaves novelty open. |
| **4. Confirm** | Apply preregistered checks for detector effects, nearby stars, competing periods and other explanations. Record the outcome in a sealed verification receipt. |

Each receipt follows a [shared JSON schema](docs/protocols/gate_schema.json) and records which checks passed, failed or remain open. **Tier 1** confirms variability under the protocol, with a provisional subtype at 1A and a supported classification at 1B. **Tier 2** prioritizes a candidate for follow-up. **Tier 3** is exploratory. **Tier 4** withholds or rejects the claim.

## Campaign 1 · Roman Space Telescope · Large Magellanic Cloud

The first campaign uses Roman commissioning observations. Dataset M (program 1018) provides repeated F146 images for measuring brightness changes. Dataset Q (program 1006) adds multiband measurements where the fields overlap.

The showcase follows six variable-star candidates. Open a source record to inspect its measurements, figures and limitations.

| Candidate | Question under investigation |
| --- | --- |
| [WFI09-2986](docs/discoveries/variable-stars/wfi09-2986/README.md) | Is the cycle 4.20 hours, or is this an 8.40-hour binary? |
| [WFI01-820](docs/discoveries/variable-stars/wfi01-820/README.md) | Can nearby stars explain the repeating signal near 1.60 hours? |
| [WFI09-184508](docs/discoveries/variable-stars/wfi09-184508/README.md) | Can a new observing epoch distinguish the 2.6241-hour audit result from the original two-period fit? |
| [WFI09-212287](docs/discoveries/variable-stars/wfi09-212287/README.md) | Does the 10.067-hour signal keep its phase across detectors? |
| [LMC-1272](docs/discoveries/variable-stars/lmc-1272/README.md) | Which star in a crowded field accounts for the changing light? |
| [WFI09-180283](docs/discoveries/variable-stars/wfi09-180283/README.md) | Can the earlier WFI08 observations independently confirm the roughly 1.68-hour cycle seen on WFI09? |

The dashboard also reports null results and rejected leads. For example, [B1-81101 failed its preregistered check](site/notes/b1-81101/gate_receipt.json) when a comparison star showed the same 3.794-hour signal.

## Reproduce a result

Start with a small integrity check. From the repository root, verify the archived WFI09-180283 receipt, cadence comparison and neighbor-leakage limits without downloading exposures.

```sh
(
  cd docs/discoveries/variable-stars/wfi09-180283/files &&
  shasum -a 256 -c SHA256SUMS
)
```

This checks that the files match the archived hashes. To evaluate the scientific conclusion, read the [detector-history analysis](docs/research/roman-lmc-classes/WFI09-180283/wing-followup/README.md) alongside the [receipt](docs/discoveries/variable-stars/wfi09-180283/files/gate_receipt.json).

For a full replay, follow the [Docker setup and data guide](docs/PROJECT_GUIDE.md). Science runs separate network acquisition from offline analysis, pin the image digest, run `--read-only --network none`, and log progress to SQLite. The large exposure archives and working databases stay outside Git. The [Integrity tests workflow](.github/workflows/integrity.yml) runs the verification unit tests and Docker-launcher checks on pushes and pull requests.

## Run the local research dashboard

This is the graphic local web server for **your** discovery files on disk: SQLite ledger, screening results, light curves, and stamps. **Downloaded sources** in the left sidebar opens the list of when each detector’s files were last saved. On that page, **Check for new files** asks MAST about Dataset M 1018 F146, Dataset Q 1006 F146, and later LMC listings such as program 1028. **Select files to download** lists those catalog files by detector and date, marks which ones are already on this computer, and downloads only the files you choose. Click a detector row to see a map of its files. A new scan still only searches photos already on this computer. It is separate from the [published GitHub Pages site](https://aeterna-data-ai-ml-research.github.io/aeterna-sky-monitor/site/).

**Need:** a local ledger at `tmp/roman-lmc-discovery/progress.sqlite3` and screening files under `tmp/roman-verification/`. The default `host` server uses a Python venv. Docker is required to actually run a new search (the finder still uses the science image) or to use the read-only `view` container.

From the repository root:

```sh
bash scripts/run_discovery_browser.sh
```

Then open [http://127.0.0.1:8080](http://127.0.0.1:8080) on this machine. Stop with Ctrl-C.

You should see the observatory layout: scored-star totals, a discovery-field map, a selected candidate, and **Start new scan**. That button opens the **New scan** tab, where you can launch every discovery search: the photo finder, variability ranking, pixel checks, long-series catalog ranking, few-visit search, moving objects, stamp checks, known-asteroid lookup, catalog roster, class search, non-periodic search, stellar search, transit search, and off-center search. Archive watch and the LMC release check stay on that page as catalog helpers. Each scan has its own settings, live progress, and saved results. While a scan runs the button switches to **Pause scan** and **Resume scan**. **Stop** ends the job.

While a scan is running, paused, or failed, the status chip (**Scan in progress**, **Scan paused**, **Scan stopped**, or **Scan failed**) is a button. Click it to open the live progress modal. For the photo search it shows this run’s pipeline steps, elapsed time, ETA, stars scored, alerts, a small sky of alerts, and the event feed. The modal keeps moving while the job runs. **Stop** on the chip ends the job and does not open the modal. **Dismiss** clears a stopped or failed chip. Pause, Resume, and Stop inside the modal use the same controls.

Published articles are under Observations. Search a star id in the header. Filters set the pipeline window to 24 hours, 7 days, 30 days, or all time.

Read-only Docker UI: `bash scripts/run_discovery_browser.sh view`.

If the launcher says the ledger is missing, run a discovery/screening pass first so `tmp/roman-lmc-discovery/progress.sqlite3` exists. On a macOS volume, use this script rather than `docker build .` in `web/discovery-browser/` (macOS `._*` files can fail `xattr`).

Full flags, mounts, and a manual `docker run` are in [web/discovery-browser/README.md](web/discovery-browser/README.md). To preview the static published site instead, see [docs/DASHBOARD.md](docs/DASHBOARD.md#serve-with-docker) (`http://127.0.0.1:8000/site/`).

## Search any public Roman field

The project is not tied to the Large Magellanic Cloud. These tools work on every public program at MAST:

| Step | Command |
| --- | --- |
| See what is new and which sky was photographed repeatedly | `bash scripts/watch_mast_archive.sh` ([guide](docs/ARCHIVE_WATCH.md)) |
| Freeze a list of exposures | `python3 scripts/watch_mast_archive.py freeze NAME ...` |
| Download the official source catalogs of that list | `python3 scripts/fetch_roman_products.py configs/datasets/NAME.json` |
| Rank stars in a long series | New scan, or `bash scripts/run_roman_catalog_search.sh rank NAME` |
| Search a field seen in a few visits | `bash scripts/run_roman_catalog_search.sh few-visit NAME ...` ([rules](docs/protocols/FEW_VISIT_TRACK.md)) |
| Search for moving objects | `bash scripts/run_roman_catalog_search.sh movers NAME` ([rules](docs/protocols/MOVING_OBJECT_TRACK.md)) |
| Check chosen stars or moving objects in the images | `bash scripts/run_roman_stamp_checks.sh RUN MAX_MB NAME ...` |
| Search the 25-catalog roster around ranked LMC stars | `bash scripts/run_roman_lmc_star_check_catalogs.sh [NAME ...]` |
| Match known asteroids to a frozen moving-object list | `python3 scripts/match_known_asteroids.py configs/tracks-1083-f106-wfi09-a.json` ([rules](docs/protocols/MOVING_OBJECT_TRACK.md)) |

Read the [first results](docs/research/ROMAN_CATALOG_SEARCHES_2027_01.md). They are exploratory.

## Check MAST for new LMC listings

Catalog-only. Does not download ASDF science pixels.

```sh
bash scripts/check_mast_lmc_releases.sh
```

The checker uses the same Roman search API and CAOM TAP queries as the dashboard and `scripts/known_objects_phase_a.py`. It compares those catalogs with the official visit CSVs, local manifests, and the last-known visit counts. Exit 2 means new catalog listings; exit 1 means the query was incomplete. Only sky images count as new, so darks, grism and prism frames are listed but never raise exit 2. Listings stay new until you record them in `configs/mast_lmc_inventory.json`:

```sh
bash scripts/check_mast_lmc_releases.sh --accept
```

The checker never writes under `outputs/roman-verification/`.

- [Review the blind search and injection-recovery benchmarks](docs/research/roman-lmc-classes/SPRINT_B.md)
- [Rank every measured star by how strongly it varies](docs/research/roman-lmc-classes/VARIABILITY_RANKING.md) (exploratory)
- [Pixel and catalog checks of four ranked stars](docs/research/roman-lmc-classes/STAR_CHECKS.md) (exploratory)
- [Compare the finder with known variables and quiet controls](docs/research/roman-lmc-classes/KNOWN_OBJECTS_PHASE_B.md)
- [Explore the separate Roman transit-recovery experiments](docs/ROMAN_REPEATED_TRANSIT_SEARCH.md)

The project code is licensed under [Apache 2.0](LICENSE).
