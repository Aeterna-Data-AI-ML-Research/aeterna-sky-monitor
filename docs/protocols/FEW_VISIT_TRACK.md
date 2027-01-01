# Few-visit verification track (v1.0)

**Frozen 1 January 2027, before any star was scored with it.** Machine-readable rules: [few_visit_v1.json](../../configs/few_visit_v1.json). Receipt schema: [few_visit_schema.json](few_visit_schema.json).

The main [verification protocol](VERIFICATION_PROTOCOL.md) (v2026.4) needs a period and at least eight occupied time blocks. A star photographed in 5 to 30 epochs usually has neither, so it could never receive a grade there. This track gives such stars their own grades. It changes nothing in the main protocol, its receipts or its tiers, and its grades are never written as `TIER_1` to `TIER_4`.

## What is being claimed

Only that a star's brightness changed by more than its measurement noise. The track does not claim a period, a type or a cause.

## Grades

| Grade | Meaning | Needs |
| --- | --- | --- |
| `FEW_VISIT_CANDIDATE` | The change is statistically significant and survives the catalog checks | F0, F1, F2 pass |
| `FEW_VISIT_VETTED` | The change also comes from this star in the pixels | F3 passes |
| `FEW_VISIT_CONFIRMED` | New data that played no part in finding it shows the change again | F4 passes |
| `REJECTED` | A hard check failed | Any `FAIL` |

A candidate is a reason to look again. Only `FEW_VISIT_CONFIRMED` may be called a discovery. A star that gathers enough visits moves to the main protocol.

## Stages

**F0. Provenance.** The exposure list is frozen with a checksum. Every catalog matches its recorded checksum. No exposure appears twice. The rules file and the container image are recorded by digest.

**F1. Measurement hygiene.** Measurements with a rejected flag are dropped, not repaired. One brightness offset per exposure and detector comes from ordinary stars. A spatial term is added only if it lowers the scatter of stars that were not used to fit it. Error bars are rescaled by magnitude, using a random half of the stars. In the other half, the share with p below 0.05 must lie between 2% and 10%.

**F2. Significance.** The statistic divides the scatter of the star's epoch averages, about its own average in each filter, by the scatter of exposures inside epochs. Exposures inside one epoch must therefore agree with each other, which single bad images do not. The inside scatter is steadied with the expected noise, counted as ten extra measurements.
- *Chance level:* exposures are shuffled between epochs, within each filter, in the same order for every star. The pooled result for the stars nearest in magnitude, at least 400 per group, gives the p-value. Fewer could not resolve the p-values a search of several thousand stars needs.
- *Cut:* Benjamini-Hochberg at a 5% false discovery rate. The expected number of false candidates is written in the receipt.
- *Second brightness column:* the change must also appear in the fixed aperture at p < 0.01.
- *Leave one out:* the change must stay at p < 0.01 after removing any single exposure.
- *Shared exposure veto:* when at least five candidates exist and one exposure supplies the largest deviation for more than 20% of them, that exposure is removed and the search is repeated.

**F3. Location in the pixels.** Cutouts of the brightest and faintest epochs must show the change centred on the star, no stronger change on a neighbour, and no bright star on the same pixels in the previous 30 minutes. The thresholds of Stage 3 of the main protocol apply.

**F4. Confirmation.** Before new data is opened, the star, its average, and the expected size of the change are frozen in a commit. The new epochs alone must show a change at p < 0.01 with the same statistic. An outside catalog that lists the star as variable, and that was not consulted during the search, also counts.

## Limits

- Shuffling cannot be done when every epoch has a single exposure. Such a star is recorded as `UNDERPOWERED`.
- The shuffle keeps any effect shared by a whole epoch and a group of stars. The offsets, the shared exposure veto and F3 address it. None of them proves it is absent.
- With about 12 epochs in five filters, seven independent comparisons remain. A star must change by about 1.5 times its per-epoch noise to reach p = 0.001.
- Signals planted in catalogs test the statistic only. They give an upper limit on sensitivity.

## Changes after the freeze

1 January 2027, after the first searches and an independent code review. The rules file is unchanged. The code did not follow it in these points, and every affected search was repeated.

- **Split sources.** Faint detections scatter by more than the match radius, and one source could become two. Entries within 0.15″ that never appear in the same exposure are now one source.
- **Veto limit.** If single exposures still supply the candidates after three have been removed, the field is `UNDERPOWERED` and nothing is graded.
- **Large fields.** When there are so many sources that one changing star could not pass the cut, the result is `UNDERPOWERED`, not `NO_CANDIDATES`. With 200 shuffles this starts at about 4,000 sources. Larger fields need more shuffles, and so a new rules version.
- **Missing catalogs.** F0 now fails when any listed exposure is missing.
- **Faulty pixels.** The pixel check of F3 now rejects a source with more than 75% of its light in one pixel.
- **Planted changes** are judged one at a time. Planted together, they made the cut easier for each other.

## Trial count

Every star scored counts as one trial. Different datasets keep separate counts. A star found twice from the same measurements counts once.
