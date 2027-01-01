# First searches of official catalogs: programs 1098, 1400 and 1083

**Date:** 1 January 2027 · **Status:** exploratory. Nothing here is a discovery or a tier under the [verification protocol](../protocols/VERIFICATION_PROTOCOL.md).

These are the first searches outside the Large Magellanic Cloud that start from MAST's official source catalogs and open images only for a few chosen stars. They follow steps 5 to 9 of the [discovery engine review](../ROMAN_DISCOVERY_ARCHITECTURE_REVIEW.md#7-next-steps).

## Results in short

| Search | Data | Scored | Found | Expected by chance | What it means |
| --- | --- | ---: | ---: | ---: | --- |
| Long series, program 1098 | 254 catalogs, 48 h, F129 | 4,106 stars | 10 on the review list | 0.85 | After the pixel check, 4 changes sit on their star and 1 more is too weak to place |
| Few visits, program 1400 deep field | 47 catalogs, 5 filters, 5 days | 1,901 sources | 0 | 0.05 | Says little: the search recovers only about 5% of large planted changes here |
| Moving objects, program 1083 | 48 catalogs, 4 h, F106 | 1 field | 6 tracks | 0.0 | 5 were seen again in data the search had not read. 2 of those are known asteroids, found without being told. 3 match no known object. |

## 1. Are the official catalogs good enough?

Yes, for stars between about magnitude 19 and 25. The step's pass mark was a steadiness of 1–2%.

| Magnitude (AB) | 19–20 | 20–21 | 21–22 | 22–23 | 23–24 | 24–25 |
| --- | ---: | ---: | ---: | ---: | ---: | ---: |
| Typical scatter per exposure | 0.28% | 0.43% | 0.71% | 1.2% | 2.2% | 4.1% |

- Stars brighter than about 18.5 saturate in 285-second exposures.
- The brightness scale moves by only 0.085% from exposure to exposure. One small shared trend was removed after it passed the held-out check (0.483% to 0.474%).
- The telescope drifted by about 0.01″ (a tenth of a pixel) in 48 hours. An earlier statement of 9 pixels was wrong.

## 2. Long series: program 1098, first spot

**Method.** Each star's light curve is scored for any time-ordered change with periods up to 24 hours. The chance level comes from shuffling time. The review list holds stars whose score beats all 99 shuffles and holds in both halves of the series.

**Sensitivity.** Planted signals above the review cut: 16% at 0.5–1% size, 31% at 1–2%, 51% at 2–5%, 84% above 5%.

**Control on known variables.** Three of the Gaia variables in this field are bright enough to be measured and were not lost to saturation. All three rank in the top 14 of 276 bright stars (positions 5, 11 and 14). This was a side check with a wide aperture, outside the recorded runs.

**Pixel check.** For each star, the 12 brightest and 12 faintest exposures were compared in small cutouts (1.8 GB in total). Three ordinary stars of similar brightness went through the same test for every star. None of those 30 comparisons shows a change.

| Star | Mag | Change in catalog / pixels | Strongest cycle | Result |
| --- | ---: | --- | --- | --- |
| J136.03483−69.81711 | 20.2 | 2.2% / 1.8% | 24 h or longer | On the star |
| J135.77576−69.85805 | 20.2 | 1.4% / 1.4% | 24 h or longer | On the star |
| J135.97190−69.82821 | 20.7 | 2.6% / 2.0% | 13.8 h | On the star, but a brighter star lies 0.7″ away and the two brightness columns disagree |
| J135.86298−69.86927 | 24.9 | 61% / 45% | One brightening lasting about an hour | On the star. Looks like a flare; seen once. It was not on the review list because it changes in only one half. |
| J135.91163−69.78494 | 20.2 | 1.7% / 1.4% | 5.4 h | Same size in the pixels, but too weak to place (4.2 sigma; the rule asks for 5) |
| J135.70455−69.79604 | 22.3 | 4.6% / 3.6% | 9.7 h | Rejected: the change is 0.45 pixel off the star |
| J135.87692−69.87245 | 20.6 | 3.2% / 0.3% | 6.2 h | Rejected: not in the pixels. The catalog splits this close pair differently from image to image. |
| J135.90106−69.84640 | 24.5 | 41% / 67% | — | Rejected: bad pixels under the star |
| J135.89606−69.83041 | 24.1 | 26% / 37% | — | Rejected: bad pixels under the star |
| J135.88689−69.85835 | 24.9 | 35% / 46% | — | Rejected: bad pixels under the star |
| J135.70976−69.84874 | 23.3 | Dips of 10–17% | 3.46 h, 14 cycles | Not checked: 12 pixels from the detector edge. Its dips look like an eclipsing binary. |

None of these stars is in Gaia DR3 or the variable-star index within 1″. Most are fainter than Gaia's limit, so that absence is weak evidence of novelty.

**Next step for these stars.** The second brightness period of program 1098 is a different spot, so no second series exists yet. The watcher will report new exposures here.

## 3. Few visits: a test with a known answer, then the real deep field

**Test on program 1098.** Small sets of 26 to 34 exposures were drawn to copy the deep field's timing, and searched with the [frozen few-visit rules](../protocols/FEW_VISIT_TRACK.md).

- Planted changes were recovered in 1% of cases below 1% size, 12% at 1–2%, 23% at 2–4%, 44% at 4–8% and 55% above 8%.
- At the same number of false alarms, the method catches 43% of the larger planted changes. Comparing scatter with the catalog's quoted errors catches 17%. Brightness, crowding and detector position alone catch none.
- Each draw had on average 2.8 finds with no explanation, against 0.05 expected from shuffling. Of the 34 such finds, 20 come from two objects: a pair of stars 0.2″ apart, and a faint star with a neighbour at 0.9″. **Shuffling does not warn about blends, so a few-visit candidate needs the pixel check before it counts for anything.**

**Deep field of program 1400.** The position with the most exposures (34.8913°, −4.675°; 47 exposures in 22 epochs) was fixed before its data was read.

- No candidate among 1,901 sources.
- Planted changes show why. Of changes above 8%, 2 of 38 passed every cut. Of changes of 4–8%, 1 of 56 did. Of 248 smaller ones, none did. More than half of the large ones do reach p < 0.01, but a search of 1,900 sources needs about p < 0.00003, and ten or so usable epochs cannot reach that.
- 12 of the 47 exposures had too few reference stars (23 to 27, where the code asks for 30) and were not used. Using them does not change the conclusion in a planted-signal test.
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

Speeds agreed within 3.2%. The same speeds placed at 200 random positions each never matched. Five objects are therefore real. The sixth stays a weak candidate: it was followed for one hour, so its prediction was also the least certain.

**Known objects, and a control.** JPL's service was asked what stood in the field as seen from Roman's own position. It lists 18 known asteroids in and around the field. Two of them crossed this detector, 2005 QA180 and 2004 DN69. The search had found both, with speeds within 0.1% of JPL's. It missed no known asteroid that JPL places on the detector. The other four tracks are more than 100″ from any known object.

**A mistake that was caught.** The first lookup gave the telescope's position in the wrong input field, and its answer was that none of the tracks was known. A known asteroid that should have been on the detector and was not there exposed the error. The tool now repeats one object through a second JPL service and refuses the answer if the two differ.

**What can be claimed.** Three moving objects that match no object in JPL's database, with speeds typical of main-belt asteroids, followed for 8 to 14 hours on one night. That is not yet a discovery:

- Asteroids this faint are mostly uncatalogued, so new ones are expected.
- An asteroid with a poorly known orbit can be far from its listed place, so one of the three may be a lost known object.
- A designation needs positions from other nights and is given only by the Minor Planet Center. The observing team may have reported them already.

**Their brightness is uncertain.** JPL predicts visual magnitude 20.9 for 2005 QA180 and 24.0 for 2004 DN69. The catalog gives 22.7 and 24.5 in F106. The likely reason is that a moving object crosses each pixel in a fraction of the exposure, and the standard processing treats that as a cosmic-ray hit and removes part of its light. This was not tested. Treat the magnitudes in the table as faint limits.

## 5. Limits

- All numbers come from one detector per field.
- Planted signals were added to catalogs, not to images. They test the search, not the catalog, so real sensitivity is lower.
- The review list was ranked before the pixel check, and the pixel check used the same exposures. It rules out artefacts and does not confirm variability independently.
- The image check for the moving objects (stage M3) has not been run.

## 6. Reproduce

```sh
python3 scripts/fetch_roman_products.py configs/datasets/1098-f129-wfi09-a.json --max-total-mb 1500
bash scripts/run_roman_catalog_search.sh rank 1098-f129-wfi09-a
bash scripts/run_roman_catalog_search.sh few-visit 1400-f087-deep-a 1400-f106-deep-a 1400-f129-deep-a 1400-f146-deep-a 1400-f213-deep-a
bash scripts/run_roman_catalog_search.sh movers 1083-f106-wfi09-a
TRACKS=configs/tracks-1083-f106-wfi09-a.json bash scripts/run_roman_catalog_search.sh movers-again 1083-f158-wfi09-a 1083-f146-wfi09-a
python3 scripts/match_known_asteroids.py configs/tracks-1083-f106-wfi09-a.json
```

Each run writes a folder with checksums under `outputs/`, which stays out of Git.

| Run | Folder |
| --- | --- |
| Ranking and few-visit test, 1098 | `outputs/roman-catalog-search/20270101T094657Z` |
| Pixel check, 1098 | `outputs/roman-stamp-checks/20270101T101342Z` |
| Deep field, 1400 | `outputs/roman-catalog-search/20270101T095630Z` (blind), `20270101T095752Z` (same search plus planted signals) |
| Moving objects, 1083 | `outputs/roman-catalog-search/20270101T100222Z` |
| Prediction test, 1083 | `outputs/roman-catalog-search/20270101T100804Z` |
| Known asteroids, 1083 | `outputs/roman-known-asteroids/tracks-1083-f106-wfi09-a-20270101T101439Z.json` |
