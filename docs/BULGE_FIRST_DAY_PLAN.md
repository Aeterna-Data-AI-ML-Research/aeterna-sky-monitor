# First-day plan for the Galactic Bulge survey (program 1420)

**Written 1 January 2027.** The Bulge season is expected to start on 12 February 2027. No file of program 1420 was public when this was written.

## What the project should and should not do there

Funded teams will search the Bulge for planets, microlensing and transits with better resources. The project should not compete on those. It can contribute where no team is assigned or where its strict checks add value:

1. **Short-period variables and flares in the first days.** They show within one or two days of data, before yearly products exist.
2. **Objects that move across the field.** The Bulge lies near the plane of the Solar System. The moving-object search already works on a fixed field.
3. **Independent checks** of candidates that alert streams publish.

## Before the season

| When | Do |
| --- | --- |
| January | Run the archive watcher weekly: `bash scripts/watch_mast_archive.sh`. It reports any program, so 1420 needs no setup. |
| January | Practise on the early Bulge fields of program 1054. They are as crowded as the real survey. Measure how steady the official catalogs are there, as was done for program 1098. |
| By 5 February | Decide which detector to follow: a field with few stars brighter than magnitude 13 and with older variable-star lists to check against. |
| By 10 February | Freeze the search settings and the pass marks in a commit. |

## The first day

1. Run the watcher. Confirm the program, filters, exposure time and spacing it reports.
2. Freeze a list for one detector with `watch_mast_archive.py freeze`. Commit it.
3. Download five catalogs (`--pick 5`). Check size, number of stars and steadiness. **Stop if stars of magnitude 19 to 21 scatter by more than 2%.** The Bulge is far more crowded than any field tested so far.
4. Estimate the total size before fetching more, and keep to one detector.
5. With at least 24 hours of data, run the ranking and the moving-object search.
6. Record the number of stars searched and the expected number of false finds, also when nothing is found.

## Rules for this field

- **Keep a later part unread.** The search may use the first two days. Anything found must show again in later days before it gets any grade above candidate.
- **The pixel check is required.** In a crowded field most catalog artefacts come from blends, as the [first catalog searches](research/ROMAN_CATALOG_SEARCHES_2027_01.md) showed.
- **The moving-object rules need a still telescope.** If the survey shifts its pointing between exposures, add the afterimage check first.
- **Computer limits stay** at 1.5 processors and 2 GB per run. A day of data on one detector may hold a hundred or more catalogs of crowded sky, so check memory on the five-catalog sample.

## Not decided

Whether to publish candidates from this field at all. Official alert streams will cover it, and a wrong claim there would cost more than elsewhere.
