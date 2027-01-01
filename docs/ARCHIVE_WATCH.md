# Whole-archive watcher

The watcher asks two questions of every public Roman program at MAST: what is new since the last run, and where has the same sky been photographed more than once. It reads the catalog only and never downloads an image.

It replaces the habit of judging new data by place and filter, which hid two 48-hour series in program 1098 ([why](ROMAN_DISCOVERY_ARCHITECTURE_REVIEW.md#3-why-the-new-releases-were-missed)). The older LMC check stays for its own job: confirming that the official Dataset M and Q lists have not changed.

## Run it

```bash
bash scripts/watch_mast_archive.sh
```

The first run takes about 2 minutes and reads every image footprint. Later runs re-read only the program and filter groups whose file count or first or last exposure time changed, and take about 35 seconds. The dashboard has the same check under **New scan**.

| Exit code | Meaning |
| --- | --- |
| 0 | Nothing new |
| 2 | New files, or the first run on this computer |
| 1 | The archive did not answer fully. Nothing is recorded, so the next run still reports the news. |

Every run writes a full report to `outputs/roman-archive-watch/` as `.json` and `.txt`. The local catalog copy is `tmp/roman-archive-watch/watch.sqlite3`. Deleting it is safe: the next run rebuilds it and starts from a new baseline.

## How repeats are counted

1. Each detector footprint is laid on a sky grid with 0.05° spacing.
2. For every grid cell the watcher lists the exposures whose footprint covers it, by filter. Counting footprints, not pointing centres, is what makes shifted mosaic exposures count as repeats.
3. Exposures more than 30 minutes apart count as separate epochs.
4. Each cell gets a kind, and touching cells of one program and kind form a region.

| Kind | Rule |
| --- | --- |
| Dense time series | At least 40 exposures in one filter over at least 3 hours |
| Few visits | At least 5 epochs across all filters, or 3 in one filter |
| One pass | Anything less |

A region reports the typical values over its better-covered half, the largest exposure count, the ecliptic latitude, other programs that saw the same sky, and the surveys that already watch the field ([list](../configs/monitored_fields.json)). Regions smaller than 4 cells are dropped as ragged mosaic edges.

The order of the list is a convenience: repeats first, then epochs, filters and how little others watch the field. It is not a measured chance of discovery.

## Freeze a list of exposures for a study

```bash
python3 scripts/watch_mast_archive.py freeze 1098-f129-wfi09-a --program 1098 --filter F129 --detector WFI09 --near 135.9 -69.8 --radius 0.15
```

With `--detector any`, the list holds every detector image that covers the position. Use it for mosaics, where each visit puts the same sky on another detector.

This writes `configs/datasets/<name>.json` with the exposure names, times and a checksum. A frozen list is never overwritten, and a study refuses a list that was edited afterwards.

## Use a frozen list

```bash
python3 scripts/fetch_roman_products.py configs/datasets/1098-f129-wfi09-a.json --pick 5
```

This downloads the official source catalogs of the list to `data/roman-datasets/`, with a checksum for every file. It stops at 100 MB unless `--max-total-mb` allows more. A second run rechecks each local file against the MAST digest and fetches anything missing or stale. The searches that use them are described in the [first results](research/ROMAN_CATALOG_SEARCHES_2027_01.md#7-reproduce).

## Limits

- Star density, bright-star risk and download size are not estimated.
- Footprints within 1° of a celestial pole are skipped. Roman has no images there so far.
- Darks, grism and prism files are counted but not mapped.
- Nothing runs on a schedule yet. Run it by hand or from the dashboard.
