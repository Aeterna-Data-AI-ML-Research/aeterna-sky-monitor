# Moving-object track (v1.0)

**Frozen 1 January 2027, before any catalog of a moving-object field was searched.** Machine-readable rules: [moving_object_v1.json](../../configs/moving_object_v1.json).

An asteroid is at a new place in every exposure, so the star protocols cannot grade it. This track does. It changes nothing in the main [verification protocol](VERIFICATION_PROTOCOL.md) and never writes its tiers.

## What is being claimed

Only that a set of detections moves in a straight line at a steady speed across the sky. An orbit, a distance or "new to science" needs more nights.

## Grades

| Grade | Meaning | Needs |
| --- | --- | --- |
| `MOVING_CANDIDATE` | Detections in many exposures fall on one straight track, more than chance allows | M0, M1, M2 pass |
| `MOVING_VETTED` | The images show a source of the right trail length and angle along the track | M3 passes |
| `MOVING_KNOWN` | A catalogued object was at that place, with that motion | M4 finds a match |
| `MOVING_CONFIRMED` | Positions from a second night fit the same orbit | M5 passes |
| `REJECTED` | A hard check failed | Any `FAIL` |

Only an object that reaches `MOVING_CONFIRMED` and has no match in M4 may be called a discovery, and a designation is given only by the Minor Planet Center.

## Stages

**M0. Provenance.** The exposure list is frozen with a checksum, and every catalog matches its recorded checksum.

**M1. Leftovers.** Detections below a signal-to-noise of 5 or on a rejected flag are dropped. A detection is a leftover when at most three exposures, its own included, show a source within 0.3″ of it. Stars, galaxies, hot pixels and afterimages stay in place while the telescope holds still, so they are removed here. This step needs a series without pointing shifts. For a shifted series, an afterimage check must be added first.

**M2. Linking.**
- *Seeds:* two leftovers up to three exposures apart, with a speed of 3 to 120″ per hour.
- *Track:* leftovers within 0.3″ of the predicted place, at most one per exposure, refitted as a straight line.
- *Cut:* at least 8 detections over at least one hour, in at least half of the exposures between the first and the last, with a scatter of at most 0.15″.
- *Chance level:* the exposure times are shuffled 20 times and the same search is repeated. The mean number of tracks is the expected number of false ones. If it is above 0.5, the field is `UNDERPOWERED` and no candidate is graded.
- *Trail check:* above 0.5″ of motion per exposure, the median catalog size and angle must agree with the trail that the speed predicts. Disagreement is noted on the candidate.

**M3. Pixels.** Cutouts along the track show the source at each predicted place, and nothing there before or after. Limits: [moving_object_pixels_v1.json](../../configs/moving_object_pixels_v1.json).
- *Difference:* each place is read when the object should be there, and again at least an hour earlier or later. Subtracting the two removes everything that stays in place.
- *Independent exposures:* the signal must reach 5 sigma in all chosen exposures together. It must also reach 3 sigma in at least five exposures where the catalog did not list the object, because those played no part in finding it.
- *Shape:* the fitted trail must lie within 1.5 pixels of the predicted place, have 0.5 to 2 times the expected length, and point within 30° of the motion.
- *Controls:* the same test runs on four places of empty sky beside each object, and on a known asteroid. A signal above 4 sigma on empty sky makes the result `UNCLEAR`.

**M4. Known objects.** Predicted places of known objects are computed for Roman's own position. From the ground they would be off by up to a few tenths of a degree. The track is frozen before the lookup. A match needs the same place within 5″ and the same motion within 10%. The lookup counts only if one listed object, computed a second time directly from Roman, agrees within 2″.

**M5. Second night.** The predicted place is frozen in a commit before new data is opened.

## Limits

- Objects slower than 3″ per hour stay in place too long and are removed in M1. Distant objects beyond Neptune are mostly that slow.
- Fast objects leave trails that the official catalog may split or miss.
- Signals planted in the catalogs test the linking only. They say nothing about how faint an object the catalog itself detects.

## Changes after the freeze

- 1 January 2027, after the first search: the match limits of M4 and its cross-check were written down here. The first lookup had placed the telescope at the Earth's centre by mistake, and was discarded. The search rules did not change.
- 1 January 2027, after an independent code review: a series is now refused when its recorded pointings differ by more than 0.1″. The code had looked for a shift in a way that let ordinary dithers through. A missing catalog now stops the search. The three series searched so far were still and complete.
- 1 January 2027: the limits of stage M3 were written down before any image of a tracked object was opened.

## Trial count

One field and filter searched is one trial set, recorded with its expected number of false tracks. Another filter of the same night keeps its own count, and an object found in both counts once.
