# Pipeline data explorer

The [Aeterna Sky Monitor homepage](https://aeterna-data-ai-ml-research.github.io/aeterna-sky-monitor/site/) presents five variable-star candidates followed by the 33-visit research dashboard. The dashboard opens on Overview. Select **Notes** in the header or **Research notes** in the dashboard to see the three notes and audits. `#dashboard` jumps to the dashboard and `#discoveries` jumps to the article summaries. Source explorer links such as `#field?source=1272&visit=16` restore the source, exposure, light curve, and available image stamp. The overview links to the later blend follow-up and transit studies. Visit diagnostics and Pipeline logs show the underlying archived measurements and run history.

The project entry point forwards visitors to `site/` and preserves the selected view, source, and visit. The Pages workflow and the Docker image use the same staging script to publish the dashboard, articles, and their data files.

The Pages workflow uploads the staged site in the build job before the separate deploy job starts. The build output identifies the upload by its attempt-specific name. A full rerun uploads under a new name, and a deploy-only rerun uses the preceding build's artifact.

Open [Discoveries](https://aeterna-data-ai-ml-research.github.io/aeterna-sky-monitor/site/#discoveries) to find the articles for WFI01-820, WFI09-184508, WFI09-212287, LMC-1272 and WFI09-180283. Each summary links to its full article, where readers can open the original figure and download the source measurements. The [Research notes tab](https://aeterna-data-ai-ml-research.github.io/aeterna-sky-monitor/site/#research-notes) covers an exploratory dimming, a null search and a preregistered rejection. The LMC-1272 article includes the complete manuscript draft.

The homepage and discovery articles share the theme and navigation styles in `site/roman-theme.css`. The article layout is in `site/article.css`, with the figures beside the summaries on desktop and below them on mobile.

## Serve with Docker

```sh
docker build -f Dockerfile.dashboard -t roman-lmc-dashboard .
docker run --rm --cpus 1.5 --memory 2g --memory-swap 2g \
  -p 127.0.0.1:8000:80 roman-lmc-dashboard
```

Open `http://127.0.0.1:8000/site/`. The container serves the Roman exposure, full articles, figures, and measurement downloads. Links to supplementary references outside the dashboard require network access.

On a macOS volume where Docker reports an `xattr` error, build from a tar stream with the same dashboard files:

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

## Interactive sky map

Drag to pan, scroll or pinch to zoom, and use the reset button to return to the starting view. Select a candidate in the list to switch to its field and center the view. **Save marker** bookmarks that position. **Mark position** lets you select and label any point in the image. Marks stay in the current browser's local storage. Export a CSV before clearing site data or switching devices. Each row contains a label, detector, approximate ICRS right ascension and declination in degrees, and the exposure filename.

The explorer serves two separate, checksum-verified Dataset M observations. WFI09 is a full 4,088 × 4,088 detector and WFI01 is a 137 × 137 cutout from visit `0101802001001001081`. The WebP images use an asinh display stretch. Masked pixels appear gray. Use the original calibrated data for photometry.

The [renderer](../scripts/render_sky_explorer.py) projects the five source positions through the original world coordinate systems. It records a 64 × 64 cell grid per image and checks the interpolated coordinates at all cell centers against the original transforms. The build fails if any midpoint differs by more than 0.01 arcseconds. This check measures interpolation error only. It does not quantify absolute astrometric accuracy.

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
