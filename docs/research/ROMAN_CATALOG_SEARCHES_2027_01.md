# First searches of official catalogs: programs 1098, 1400 and 1083

**Date:** 1 January 2027 · **Status:** exploratory. Nothing here is a discovery or a tier under the [verification protocol](../protocols/VERIFICATION_PROTOCOL.md).

These are the first searches outside the Large Magellanic Cloud that start from MAST's official source catalogs and open images only for a few chosen stars. They follow steps 5 to 9 of the [discovery engine review](../ROMAN_DISCOVERY_ARCHITECTURE_REVIEW.md#7-next-steps).

The numbers below come from repeated runs. An independent code review, and a closer look at one star, found faults after the first ones; [section 5](#5-what-the-review-corrected) lists what changed.

## Results in short

| Search | Data | Scored | Found | Expected by chance | What it means |
| --- | --- | ---: | ---: | ---: | --- |
| Long series, program 1098 | 254 catalogs, 48 h, F129 | 3,707 sources | 12 on the review list | 0.64 | After the pixel check, 4 changes sit on their star, 1 is too weak to place, 6 are rejected and 1 could not be checked |
| Few visits, program 1400 deep field | 47 catalogs, 5 filters, 5 days | 2,472 sources | 0 | 0.05 | Says little: the search recovers only 1 in 44 large planted changes here |
| Moving objects, program 1083 | 48 catalogs, 4 h, F106 | 1 field | 6 tracks | 0.0 | 5 were seen again in data the search had not read, and 1 failed that test. 2 of the 5 are known asteroids, found without being told. 3 match no known object, and all 3 pass the image check. |

## 1. Are the official catalogs good enough?

Yes, for stars between about magnitude 19 and 25. The step's pass mark was a steadiness of 1–2%.

| Magnitude (AB) | 19–20 | 20–21 | 21–22 | 22–23 | 23–24 | 24–25 |
| --- | ---: | ---: | ---: | ---: | ---: | ---: |
| Typical scatter per exposure | 0.29% | 0.43% | 0.70% | 1.2% | 2.2% | 4.1% |

- Stars brighter than about 18.5 saturate in 285-second exposures.
- The brightness scale moves by only 0.085% from exposure to exposure. No trend shared by many stars passed the held-out check, so none was removed.
- The telescope drifted by about 0.01″ (a tenth of a pixel) in 48 hours. An earlier statement of 9 pixels was wrong.

## 2. Long series: program 1098, first spot

**Method.** Each star's light curve is scored for any time-ordered change with periods up to 24 hours. The chance level comes from shuffling time. The review list takes the top 1% by score. It keeps a star only if its score beats all 99 shuffles and it follows neither the whole field nor a stronger neighbour. The scores of the two halves are listed, but they are not a cut.

**What was scored.** The 3,707 entries are not all stars. The catalog marks 1,703 as extended, mostly galaxies. Another 65 are narrower than any star can be, and are very likely faulty pixels. The telescope held still, so a faulty pixel stays at one place in the sky and looks like a faint star.

**Sensitivity.** Planted signals above the review cut: 18% at 0.5–1% size, 34% at 1–2%, 54% at 2–5%, 84% above 5%.

**Control on known variables.** Three of the Gaia variables in this field are bright enough to be measured and were not lost to saturation. All three rank in the top 14 of 276 bright stars (positions 5, 11 and 14). This was a side check with a wide aperture, outside the recorded runs.

**Pixel check.** For each star, the 12 brightest and 12 faintest exposures were compared in small cutouts (2.2 GB in total). Three ordinary sources of similar brightness went through the same test for every star. None of those 36 comparisons shows a change. The check covers where the change sits. It does not include the afterimage test of stage F3.

| Star | Mag | Change in catalog / pixels | Strongest cycle | Result |
| --- | ---: | --- | --- | --- |
| J136.03483−69.81711 | 20.2 | 2.2% / 1.8% | 24 h or longer | On the star |
| J135.77576−69.85805 | 20.2 | 1.4% / 1.4% | 24 h or longer | On the star |
| J135.97190−69.82821 | 20.7 | 2.6% / 2.0% | 13.8 h | On the star, but a brighter star lies 0.7″ away and the two brightness columns disagree |
| J135.86298−69.86927 | 24.9 | 61% / 45% | One brightening lasting about an hour | On the star. Looks like a flare; seen once, in the second half only. |
| J135.91163−69.78494 | 20.2 | 1.7% / 1.4% | 5.4 h | Same size in the pixels, but too weak to place (4.2 sigma; the rule asks for 5) |
| J135.70455−69.79604 | 22.3 | 4.6% / 3.6% | 9.7 h | Rejected: the change is 0.45 pixel off the star |
| J135.87692−69.87245 | 20.6 | 3.2% / 0.3% | 6.2 h | Rejected: not in the pixels. The catalog splits this close pair differently from image to image. No longer on the review list. |
| J135.90106−69.84640 | 24.5 | 41% / 67% | — | Rejected: bad pixels under the star |
| J135.89606−69.83041 | 24.1 | 26% / 37% | — | Rejected: bad pixels under the star |
| J135.88689−69.85835 | 24.9 | 35% / 46% | — | Rejected: bad pixels under the star |
| J135.77512−69.78605 | 24.9 | 31% / 43% | — | Rejected: not a star. 96% of its light is in one pixel, where a real star has 14–42%. |
| J135.95719−69.84988 | 20.4 | 1.5% / 0.4% | — | Rejected: not in the pixels |
| J135.70976−69.84874 | 23.3 | Dips of 10–17% | 3.46 h, 14 cycles | Not checked: 12 pixels from the detector edge. Its dips look like an eclipsing binary. |

The three stars with bad pixels are also among the 65 entries that are too narrow to be stars.

None of these stars is in Gaia DR3 or the variable-star index within 1″. Most are fainter than Gaia's limit, so that absence is weak evidence of novelty.

**Next step for these stars.** The second brightness period of program 1098 is a different spot, so no second series exists yet. The watcher will report new exposures here.

## 3. Few visits: a test with a known answer, then the real deep field

**Test on program 1098.** Small sets of 26 to 34 exposures were drawn to copy the deep field's timing, and searched with the [frozen few-visit rules](../protocols/FEW_VISIT_TRACK.md).

- Planted changes were recovered in 0.4% of cases below 1% size, 3% at 1–2%, 10% at 2–4%, 18% at 4–8% and 39% above 8%. Each is counted as if it were the only one in the field.
- At the same number of false alarms, the method catches 37% of the larger planted changes. Comparing scatter with the catalog's quoted errors catches 16%. Brightness, crowding and detector position alone catch almost none.
- Of the stars that the rest of the series shows to vary, it found 14 in 84 chances.
- Each draw had on average 3.2 finds with no explanation, against 0.04 expected from shuffling. Of the 38 such finds, 22 come from two objects: a pair of stars 0.2″ apart, and a faint star with a neighbour at 0.9″. Another 5 come from one faulty pixel. **Shuffling does not warn about blends or faulty pixels, so a few-visit candidate needs the pixel check before it counts for anything.**

**Deep field of program 1400.** The position with the most exposures (34.8913°, −4.675°; 47 exposures in 22 epochs) was fixed before its data was read.

- No candidate among 2,472 sources.
- Planted changes show why. Of changes above 8%, 1 of 44 passed every cut. Of 400 smaller ones, none did. A search of 2,500 sources needs about p < 0.00002 for a single changing star, and ten or so usable epochs rarely reach that.
- 12 of the 47 exposures had too few reference stars (23 to 27, where the code asks for 30) and were not used. A test before the correction showed no gain from using them.
- The fix is more epochs. The survey plans further passes, and the watcher reports them.

## 4. Moving objects: program 1083

The field lies on the plane of the Solar System. The [moving-object rules](../protocols/MOVING_OBJECT_TRACK.md) were frozen before the first catalog was searched. The telescope held still for all 48 exposures, so stars, hot pixels and afterimages stay in place and drop out.

**Search.** 346,400 detections, of which 5,292 did not stay in place. Six straight tracks were found. Twenty shuffled versions gave none. Planted objects were linked again in 198 of 199 cases.

**Prediction test.** The same field was observed in F146 five hours earlier and in F158 six hours later. Those catalogs had not been downloaded. The [six tracks and the pass mark](../../configs/tracks-1083-f106-wfi09-a.json) were committed first (`dc04147`).

| Object | F106 mag | Speed (″/h) | Detections in F106 | F146, 5 h before | F158, 6 h after | Identity |
| --- | ---: | ---: | ---: | --- | --- | --- |
| M303.44989−19.82058 | 22.7 | 12.1 | 37 of 44 | Outside the field | Seen, 0.59″ from the prediction | **2005 QA180** (0.4″ away) |
| M303.54386−19.87469 | 24.5 | 6.4 | 41 of 48 | Seen, 0.45″ | Seen, 0.60″ | **2004 DN69** (2.9″ away) |
| M303.51828−19.89178 | 25.5 | 11.6 | 37 of 48 | Seen, 0.45″ | Seen, 0.73″ | No match |
| M303.56687−19.81465 | 25.8 | 12.8 | 37 of 47 | Seen, 0.54″ | Outside the field | No match |
| M303.51418−19.86254 | 26.1 | 13.3 | 24 of 48 | Seen, 0.25″ | Seen, 0.79″ | No match |
| M303.44003−19.84750 | 25.9 | 9.7 | 11 of 11 | Outside the field | **Not seen** | No match |

Speeds agreed within 3.2%. The same speeds placed at 200 random positions each never matched. Five objects were therefore seen in two separate series. **The sixth failed the frozen test.** It had been followed for one hour, which makes its prediction less certain, but by only about 0.3–0.4″ against a limit of 2″. It is not counted as an object here.

**A doubt about two of the unmatched objects, now settled.** In the catalogs, M303.56687 and M303.51418 look only 0.48 and 0.40 times as long as the trail their speed predicts. The rules ask for this to be noted as a disagreement. M303.51418 also passes two cuts at their limit: 24 detections in 48 exposures, and a scatter of 0.149″ against 0.15″. The image check below measured both trails at their full length, so the short catalog sizes come from the catalog.

**Image check (stage M3).** The limits were [written down](../../configs/moving_object_pixels_v1.json) before any image of an object was opened. Each predicted place was read with the object there, and again at least an hour earlier or later. The difference removes everything that stays in place.

| Object | Exposures used | Signal, all | Signal, only exposures the catalog missed | Trail length, measured / expected | Angle off | Result |
| --- | ---: | ---: | ---: | --- | ---: | --- |
| M303.51828−19.89178 | 21 | 28.8 sigma | 21.3 sigma (11 exposures) | 9.8 ± 0.6 / 8.7 px | 0° ± 2° | **Pass** |
| M303.56687−19.81465 | 18 | 21.8 sigma | 12.6 sigma (8) | 9.8 ± 0.7 / 10.0 px | 3° ± 4° | **Pass** |
| M303.51418−19.86254 | 22 | 27.8 sigma | 18.9 sigma (12) | 9.2 ± 0.4 / 10.2 px | 1° ± 1° | **Pass** |
| 2004 DN69 (control) | 13 | 49.8 sigma | 28.1 sigma (4) | 3.9 ± 0.4 / 4.8 px | 25° ± 10° | Unclear: the rule asks for 5 missed exposures, and only 4 were usable |

![Trails of the three unmatched objects and the control asteroid](figures/roman_movers_1083_trails.png)

- The fourth column matters most. Those exposures played no part in finding the objects.
- Sixteen places of empty sky, tested in the same way, gave between −1.0 and 1.9 sigma.
- The control asteroid is clearly there and meets every limit that could be measured. The catalog listed it in nearly every exposure, which left too few for the independent part.
- M303.51418 lies 1.0 pixel from its predicted place. That is inside the limit of 1.5, but more than its error of 0.2.

The three objects reach the grade `MOVING_VETTED`.

**Known objects, and a control.** JPL's service was asked what stood in the field as seen from Roman's own position. It lists 18 known asteroids in and around the field. Two of them crossed this detector, 2005 QA180 and 2004 DN69. The search had found both, with speeds within 0.1% of JPL's. It missed no known asteroid that JPL places on the detector. The other four tracks are more than 100″ from any known object.

**A mistake that was caught.** The first lookup gave the telescope's position in the wrong input field, and its answer was that none of the tracks was known. A known asteroid that should have been on the detector and was not there exposed the error. The tool now repeats one object through a second JPL service and refuses the answer if the two differ.

**What can be claimed.** Three moving objects that match no object in JPL's database, with speeds typical of main-belt asteroids, followed for 8 to 14 hours on one night. That is not yet a discovery:

- Asteroids this faint are mostly uncatalogued, so new ones are expected.
- An asteroid with a poorly known orbit can be far from its listed place, so one of the three may be a lost known object.
- A designation needs positions from other nights and is given only by the Minor Planet Center. The observing team may have reported them already.
- **Roman has no second night.** On 1 January 2027, every public Roman image within 3° of the objects came from the same 14 hours, 30 September to 1 October 2026.

**Their brightness is uncertain.** JPL predicts visual magnitude 20.9 for 2005 QA180 and 24.0 for 2004 DN69. The catalog gives 22.7 and 24.5 in F106. The likely reason is that a moving object crosses each pixel in a fraction of the exposure, and the standard processing treats that as a cosmic-ray hit and removes part of its light. The images support the first half of this: 10–79% of the pixels on the trails are flagged as cosmic-ray hits, against at most 1.5% of the same pixels without the object. How much light is lost was not measured. Treat the magnitudes in the table as faint limits.

## 5. What the review corrected

An independent review of the code came after the first results. It changed no frozen rule or threshold. The faults were fixed without regard to which stars they would add or remove, but the data had been read by then.

| Fault | Effect | Now |
| --- | --- | --- |
| A faint star's position scatters by more than the match radius, so one star could become two entries | 416 such pairs in program 1098. "4,106 stars" was too many. | 3,707 entries, no such pairs left. Nine of the first ten review stars stay. One leaves, which the pixels had already rejected. Three join, the flare star among them. |
| The pixel check did not ask whether the source looks like a star | It passed a flickering pixel, J135.77512, as the strongest change of all at 18.8 sigma. The review did not find this. It was found because the result looked too good. | A source with more than 75% of its light in one pixel is rejected. All other results kept their verdict. |
| Same fault in program 1400 | Split sources had too few points to be scored | 2,472 sources instead of 1,901. Still no candidate. |
| Many planted changes were judged together, which loosens the cut for all of them | Few-visit recovery looked better than it is: 44% at 4–8% and 55% above 8% | 18% and 39% |
| The review list was described as needing a change in both halves | It never did | Text corrected |
| The sixth moving object was called a weak candidate | It had failed its frozen test | Stated above |
| A moved telescope or a missing catalog could go unnoticed | None here: every list was still and complete | The search now stops |

The moving-object search and its prediction test gave identical results when repeated.

## 6. Limits

- All numbers come from one detector per field.
- A flickering pixel underneath a real star would still pass the pixel check unless the image flags it.
- Planted signals were added to catalogs, not to images. They test the search, not the catalog, so real sensitivity is lower.
- The review list was ranked before the pixel check, and the pixel check used the same exposures. It rules out artefacts and does not confirm variability independently.
- The image check of the moving objects used the F106 exposures only. 2005 QA180 and the failed sixth track were not checked.

## 7. Reproduce

```sh
python3 scripts/fetch_roman_products.py configs/datasets/1098-f129-wfi09-a.json --max-total-mb 1500
bash scripts/run_roman_catalog_search.sh rank 1098-f129-wfi09-a
bash scripts/run_roman_catalog_search.sh few-visit 1400-f087-deep-a 1400-f106-deep-a 1400-f129-deep-a 1400-f146-deep-a 1400-f213-deep-a
bash scripts/run_roman_catalog_search.sh movers 1083-f106-wfi09-a
TRACKS=configs/tracks-1083-f106-wfi09-a.json bash scripts/run_roman_catalog_search.sh movers-again 1083-f158-wfi09-a 1083-f146-wfi09-a
python3 scripts/match_known_asteroids.py configs/tracks-1083-f106-wfi09-a.json
bash scripts/run_roman_stamp_checks.sh 20270101T100222Z 550 M303.51828-19.89178 M303.56687-19.81465 M303.51418-19.86254 M303.54386-19.87469
```

Each run writes a folder with checksums under `outputs/`, which stays out of Git.

Runs made after this report also save the commit and the checksums of their source files in `summary.json`, and stop when the code, rules or lists differ from the last commit. To try out uncommitted code, set `ALLOW_UNCOMMITTED=1`; the result then says so.

| Run | Folder |
| --- | --- |
| Ranking and few-visit test, 1098 | `outputs/roman-catalog-search/20270101T102518Z` (first run: `20270101T094657Z`) |
| Pixel check, 1098 | `outputs/roman-stamp-checks/20270101T103645Z` (first ten stars), `20270101T103706Z` (two added stars); earlier runs of the same cutouts: `20270101T101342Z`, `20270101T103057Z`, `20270101T103430Z` |
| Deep field, 1400 | `outputs/roman-catalog-search/20270101T102451Z` (first runs: `20270101T095630Z` blind, `20270101T095752Z` with planted signals) |
| Moving objects, 1083 | `outputs/roman-catalog-search/20270101T100222Z` (repeated: `20270101T102913Z`) |
| Prediction test, 1083 | `outputs/roman-catalog-search/20270101T100804Z` (repeated: `20270101T103050Z`) |
| Image check, 1083 | `outputs/roman-stamp-checks/20270101T110306Z` |
| Known asteroids, 1083 | `outputs/roman-known-asteroids/tracks-1083-f106-wfi09-a-20270101T101439Z.json` |
