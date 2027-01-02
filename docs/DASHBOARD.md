# Pipeline data explorer

The [Aeterna Sky Monitor homepage](https://aeterna-data-ai-ml-research.github.io/aeterna-sky-monitor/site/) presents six variable-star candidates followed by the 33-visit research dashboard. The dashboard opens on Overview. Select **Notes** in the header or **Research notes** in the dashboard to see the three notes and audits. `#dashboard` jumps to the dashboard and `#discoveries` jumps to the article summaries. Source explorer links such as `#field?source=1272&visit=16` restore the source, exposure, light curve, and available image stamp. The overview links to the later blend follow-up and transit studies. Visit diagnostics and Pipeline logs show the underlying archived measurements and run history.

The project entry point forwards visitors to `site/` and preserves the selected view, source, and visit. The Pages workflow and the Docker image use the same staging script to publish the dashboard, articles, and their data files.

The Pages workflow uploads the staged site in the build job before the separate deploy job starts. The build output identifies the upload by its attempt-specific name. A full rerun uploads under a new name, and a deploy-only rerun uses the preceding build's artifact.

Open [Discoveries](https://aeterna-data-ai-ml-research.github.io/aeterna-sky-monitor/site/#discoveries) to find the articles for WFI09-2986, WFI01-820, WFI09-184508, WFI09-212287, LMC-1272 and WFI09-180283. Each summary links to its full article, where readers can open the original figure and download the source measurements. The [Research notes tab](https://aeterna-data-ai-ml-research.github.io/aeterna-sky-monitor/site/#research-notes) covers an exploratory dimming, a null search and a preregistered rejection. The LMC-1272 article includes the complete manuscript draft.

The homepage and discovery articles share the theme and navigation styles in `site/roman-theme.css`. The article layout is in `site/article.css`, with the figures beside the summaries on desktop and below them on mobile.

## Serve with Docker

```sh
docker build -f Dockerfile.dashboard -t roman-lmc-dashboard .
docker run --rm --cpus 1.5 --memory 2g --memory-swap 2g \
  -p 127.0.0.1:8000:80 roman-lmc-dashboard
```

Open `http://127.0.0.1:8000/site/`. The container serves the Roman exposure, full articles, figures, and measurement downloads. Links to supplementary references outside the dashboard require network access.

## Local research dashboard (graphic web server)

The live ledger UI is the graphic local web server for research on this machine. Until the overview data arrives, the main area stays on a loading screen with a progress bar. A later load shows the last saved overview, top discoveries, and other safe reads immediately, then refreshes them. It reads `tmp/roman-lmc-discovery` (SQLite, curves, stamps) and `tmp/roman-verification` (screening). It shows last-scan stats, waiting stars, pipeline activity, discovery-score charts, and top findings ranked by score (including WFI01-820). **Start new scan** opens the **New scan** tab. It starts every discovery search, including the finder, catalog ranking, few-visit search, moving objects, stamp checks, known-asteroid lookup, class search, non-periodic search, stellar search, and transit search, each with its own settings, and lists saved results. Archive watch and the LMC release check remain catalog helpers. A running scan can be paused, resumed or stopped. Click **Scan in progress** to open the live progress modal. For the finder it shows this run’s steps, elapsed time, ETA, stars scored, alerts, and the event feed, and for the other scans the elapsed time, settings and output. **Downloaded sources** in the left sidebar opens the saved-file list. On that page the header button is **Check for new files**, which compares this computer with MAST Dataset M 1018 F146, Dataset Q 1006 F146, and later LMC listings such as program 1028. **Select files to download** opens a paged list grouped by detector and date. Each row shows the visit, program, and detector, and marks **Already downloaded** or **Not on this computer**. The raw file name stays behind File name. Only chosen files that are not on disk are downloaded, and each transfer is digest-checked. A detector row keeps the list scrolling on the left and opens that detector’s map and counts on the right. The scan itself does not download.

From the repository root:

```sh
bash scripts/run_discovery_browser.sh
```

Open `http://127.0.0.1:8080`. Stop with Ctrl-C. Read-only Docker UI: `bash scripts/run_discovery_browser.sh view`.

Root README: [Run the local research dashboard](../README.md#run-the-local-research-dashboard). Dockerfile, mounts, and a manual `docker run`: [web/discovery-browser/README.md](../web/discovery-browser/README.md). The `view` launcher already uses a tar stream, so you do not need a manual `docker build` for port 8080.

On a macOS volume where Docker reports an `xattr` error while building the **static Pages** image (port 8000), build from a tar stream with the same dashboard files:

```sh
set -o pipefail
COPYFILE_DISABLE=1 tar --no-xattrs --exclude='._*' --exclude='.DS_Store' -cf - \
  Dockerfile.dashboard Dockerfile.dashboard.dockerignore index.html site \
  scripts/stage_roman_dashboard.sh scripts/render_dashboard_articles.py \
  docs/discoveries/variable-stars \
  | docker build --network none -f Dockerfile.dashboard -t roman-lmc-dashboard -
```

## Homepage exposure

The homepage shows four labeled candidates on the WFI09/F146 exposure from visit `0101802001001001001`. **Full sky map** opens a static figure that also locates WFI01-820. **Sky map** in the header and **Interactive map** below the image open the [interactive explorer](../site/sky-map/index.html) at `site/sky-map/`.

Regenerate the static homepage figure with `bash scripts/render_dashboard_map.sh`. It needs the discovery exposure, the graphics wheels under `tmp/roman-lmc-graphics/wheels/`, and writes `site/images/lmc-five-sources.png`.

## Interactive sky map

The overview uses [Aladin Lite 3.9.5](https://github.com/cds-astro/aladin-lite#embed-it-into-your-project) from CDS. Its linked viewer logo stays visible. The browser reads the [SAGE-LMC color survey](https://irsa.ipac.caltech.edu/data/hips/Spitzer/SAGE-LMC/properties) directly from NASA/IPAC IRSA. This is an infrared composite from Spitzer observations. Red maps to MIPS 24 µm, green to IRAC 8 µm and blue to IRAC 3.6 µm. Blank margins are outside survey coverage. The site does not redistribute survey tiles. The original Roman detector viewer remains available if the Aladin script or WebGL 2 cannot initialize.

**Spitzer SAGE-LMC** · Courtesy NASA/JPL-Caltech. Color tiles by Eric Bratton II, Caltech/IPAC-IRSA. The Spitzer Space Telescope was operated by the Jet Propulsion Laboratory, California Institute of Technology under a contract with NASA. See [Meixner et al. (2006)](https://ui.adsabs.harvard.edu/abs/2006AJ....132.2268M/abstract), [survey DOI 10.26131/IRSA404](https://doi.org/10.26131/IRSA404), [source files](https://irsa.ipac.caltech.edu/data/SPITZER/SAGE/images/), [IRSA data terms](https://irsa.ipac.caltech.edu/data_use_terms.html) and [IPAC image policy](https://www.ipac.caltech.edu/page/image-use-policy).

Drag to pan and scroll or pinch to zoom. **LMC** restores the survey view. Select a field label or detector button to see the grayscale F146 image inside its outline. Field counts expand into separate star markers as you zoom. Choose a star or its list entry for its article and **Save marker** action. **Mark position** lets you label any position. Marks stay in this browser. Export a CSV before clearing site data or switching devices. Rows contain the label, detector, approximate ICRS right ascension and declination in degrees, and exposure filename. Positions marked outside a displayed Roman image have blank detector and exposure fields. The exported coordinates alone do not establish survey coverage or identify a source.

The explorer serves two separate, checksum-verified Dataset M observations. WFI09 is a full 4,088 × 4,088 detector and WFI01 is a 137 × 137 cutout from visit `0101802001001001081`. The WebP images use an asinh display stretch. Masked pixels appear gray. Use the original calibrated data for photometry.

The [renderer](../scripts/render_sky_explorer.py) projects the six source positions through the original world coordinate systems. It records a 64 × 64 cell grid per image and checks the interpolated coordinates at all cell centers against the original transforms. The build fails if any midpoint differs by more than 0.01 arcseconds. This check measures interpolation error only. It does not quantify absolute astrometric accuracy.

The static assets are included in the Pages build. Regeneration requires the local WFI09 exposure, the WFI01 independent archive, and the cached Pillow 12.0.0 wheel for the pinned science image. From the repository root run

```sh
mkdir -p tmp/sky-explorer
docker run --rm --pull=never --network none --cpus 1.5 --memory 2g --memory-swap 2g \
  -e OMP_NUM_THREADS=1 -e OPENBLAS_NUM_THREADS=1 -e PYTHONPATH=/repo/src:/deps \
  -v "$PWD/src:/repo/src:ro" -v "$PWD/scripts:/repo/scripts:ro" \
  -v "$PWD/docs/discoveries:/repo/docs/discoveries:ro" \
  -v "$PWD/data/lmc-sample:/science/lmc-sample:ro" \
  -v "${ROMAN_17DET_STORAGE_ROOT:-/Volumes/RomanSweep}/archives/source-820-independent/20261212T030500Z:/independent:ro" \
  -v "$PWD/tmp/roman-lmc-graphics/wheels:/wheels:ro" \
  -v "$PWD/tmp/sky-explorer:/repo/site/sky-map" -w /repo --entrypoint sh \
  sha256:9665fba5e966ddf97c20b23ab5e60f09f3c680f648aabf1b05d49bc8ec462d0c \
  -ec 'python -m pip install --no-index --no-deps --target=/deps /wheels/pillow-12.0.0-*.whl
       python scripts/render_sky_explorer.py' &&
cp tmp/sky-explorer/WFI01.webp tmp/sky-explorer/WFI09.webp tmp/sky-explorer/fields.json site/sky-map/
```

## Update the articles

Edit the Markdown in [the discovery records](discoveries/README.md) and regenerate the HTML in Docker. Commit the Markdown and generated HTML together. The Pages workflow compares the generated articles with the checked-in pages before deployment.

```sh
docker build -f Dockerfile.dashboard --target dashboard-articles \
  --output type=local,dest=tmp/dashboard-articles/generated .
cp -R tmp/dashboard-articles/generated/. site/discoveries/
```

On a volume with the macOS metadata issue, use the tar stream above and replace the final Docker command with:

```sh
docker build -f Dockerfile.dashboard --target dashboard-articles \
  --output type=local,dest=tmp/dashboard-articles/generated -
```

## Update the data

The files in `site/data/` and `site/images/` are a snapshot. To refresh them from a local run folder (the one holding `data/` and `outputs/`):

```sh
# 1. File listing used by the "Files on disk" section
python3 - <<'PY'
import os, json
rows = []
for top in ["data", "outputs"]:
    for dp, dn, fn in os.walk(top):
        if dp.startswith("outputs/dashboard"): continue
        for f in fn:
            if f.startswith("._") or f == ".DS_Store": continue
            p = os.path.join(dp, f); s = os.stat(p); rows.append([p, s.st_size, int(s.st_mtime)])
os.makedirs("outputs/dashboard", exist_ok=True)
json.dump(rows, open("outputs/dashboard/inventory.json", "w"))
PY

# 2. Datasets (writes {rows, meta} JSON; the page accepts that form too)
python3 src/dashboard/extract.py "$PWD" site/data

# 3. Images (needs only numpy and Pillow; reads the lz4 ASDF blocks directly)
cp src/dashboard/render_images.py src/dashboard/asdfread.py outputs/dashboard/
python3 outputs/dashboard/render_images.py full
python3 outputs/dashboard/render_images.py patch
python3 outputs/dashboard/render_images.py stamps 0 33
python3 outputs/dashboard/render_images.py sprite
cp outputs/dashboard/images/*.png outputs/dashboard/images/*.jpg site/images/
cp outputs/dashboard/images/patch_meta.json site/data/image_patches.json
cp outputs/dashboard/images/stamps_meta.json site/data/stamps_1272.json
```

## Files

- `index.html` — the page (all charts are D3, drawn client-side)
- `dashboard.css` and `workspace.js` — appearance, navigation, and linked source/visit inspection
- `dash-shim.js` — a small loader that fetches `data/*.json` and redraws charts when data arrives or the window resizes
- `vendor/d3.v7.min.js` — D3 v7 (ISC licence, see `vendor/d3-LICENSE.txt`)
- `data/` — JSON datasets, `images/` — rendered images
