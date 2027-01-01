# Exploratory variability ranking

22 December 2026 · Dataset M · F146 · Run `20261222T105129Z`

**69 unlisted stars vary in a time-ordered way, against about 5 expected by chance. 30 of them have no scanner record.** None is a discovery. Correlated detector effects, persistence and blends can also pass this test. The ranking itself inspected no pixels; [three of its stars were checked afterwards](STAR_CHECKS.md).

**Correction, 22 December 2026:** the first version called those 30 stars "never vetted". It only meant that they are missing from the scanner's vetting file. WFI09-243430, WFI09-244831 and WFI03-80941 had earlier follow-up, listed in [the star checks](STAR_CHECKS.md#earlier-follow-up).

The [production gate](SPRINT_B.md) looks for short periods and paired dips. This ranking runs beside it and orders stars by how strongly they vary, whatever the shape. It changes no threshold, tier, receipt or holdout, and its counts must not be pooled with other searches.

## Method

- Inputs are the sealed light curves of `20261213T174013Z`. 19,854 stars have at least 40 points and enough adjacent frames.
- Each epoch's level is removed and flux is divided by adjacent-frame noise. The score is the S/N of the best sinusoid between 0.45 and 12 h, fitted separately in each epoch.
- The shuffle test reorders half-hour blocks 99 times and asks how often the score is matched. Stars with fewer than six blocks are marked untested.
- The review list takes the top 1% by score, drops published variables, reviewed stars and stars that follow a stronger neighbor within 2″, and keeps shuffle p = 0.01, the lowest possible. It also drops stars whose light curve correlates at 0.5 or more with the field median.
- `search_peak_h` is where the search peaked. It is not a measured period, above all when fewer than two cycles are covered.

## Results

| Cut | Stars | OGLE variables found | Injections under 3% | Injections of 3% or more |
|---|---:|---:|---:|---:|
| Top 0.5% | 100 | 13/15 | 6% | 53% |
| Top 1.0% | 199 | 13/15 | 15% | 70% |
| Top 2.0% | 398 | 13/15 | 20% | 75% |

The production gate passes 0 of the same 15 OGLE variables. An earlier version of this score was compared with other statistics on these 15 stars before it was chosen, so 13/15 is not an independent recovery rate. Injections were added to extracted light curves, not to pixels.

**Score alone is a weak filter.** At the 1% cut 184 unlisted stars pass, and 162 still pass on average after shuffling. Use the review list, not the raw ranking.

| Top 1% by score | Stars |
|---|---:|
| Published variable | 15 |
| Already reviewed by this project | 21 |
| Follows a stronger neighbor | 4 |
| Unlisted | 159 |
| … too few blocks to test, mostly `wfi09-fresh` | 16 |
| … time-ordered (review list) | 69 |

The groups can overlap. In the review list, the earlier scanner had rejected 7 as artifacts and left 32 with an unresolved position.

## Possible shared effect

In the two WFI09 patches, many review stars rise and fall together, or in mirror image. The comparison uses 15-minute medians.

| Patch | Review stars | Review pairs with \|r\| above 0.7 | Ordinary pairs with \|r\| above 0.7 |
|---|---:|---:|---:|
| wfi09-development | 30 | 25% | 1% |
| wfi09-holdout | 23 | 25% | 1% |
| wfi01-cadence | 11 | 4% | 1% |

Slow changes seen for only a few hours correlate partly by chance, so this does not prove a detector effect. It does mean the 53 WFI09 patch stars should not be counted as independent. Test them against pointing drift and pixel phase before following any of them up.

## No scanner record

These stars are not in the scanner's vetting file. Search the rest of the project for each name before calling it new. Next step for each: difference images with both PSFs, and a check for persistence. The two scores are for the discovery and holdout halves.

| Rank | Star | RA (deg) | Dec (deg) | Points | Score | Halves | Cycles covered |
|---:|---|---:|---:|---:|---:|---:|---:|
| 54 | wfi09-holdout-1427 | 80.09494 | -69.18796 | 116 | 15.8 | 11.3 / 10.0 | 1.0 |
| 75 | wfi09-development-7837 | 80.27335 | -69.22456 | 48 | 12.0 | 7.5 / 3.9 | 1.0 |
| 80 | wfi09-development-2274 | 80.21640 | -69.23167 | 78 | 10.8 | 7.8 / 5.2 | 0.3 |
| 82 | wfi09-development-3946 | 80.24279 | -69.21903 | 78 | 10.3 | 6.3 / 4.4 | 1.0 |
| 85 | WFI09-244831 | 80.38907 | -69.16166 | 323 | 10.1 | 7.2 / 7.2 | 4.7 |
| 88 | wfi09-development-5466 | 80.25489 | -69.22060 | 46 | 10.0 | 2.4 / 8.0 | 1.2 |
| 89 | WFI09-243430 | 80.38956 | -69.14594 | 398 | 10.0 | 9.4 / 7.5 | 11.8 |
| 92 | wfi09-development-747 | 80.19770 | -69.23771 | 79 | 9.9 | 7.0 / 6.8 | 0.6 |
| 93 | wfi09-holdout-2544 | 80.09850 | -69.19423 | 115 | 9.8 | 2.4 / 7.5 | 1.2 |
| 100 | wfi09-development-3493 | 80.22786 | -69.23104 | 81 | 9.3 | 2.8 / 2.2 | 0.6 |
| 104 | wfi09-holdout-8756 | 80.14616 | -69.20147 | 99 | 8.9 | 3.8 / 3.0 | 0.6 |
| 107 | wfi09-development-3833 | 80.22631 | -69.23628 | 70 | 8.5 | 1.8 / 3.3 | 0.8 |
| 109 | wfi09-holdout-6859 | 80.14800 | -69.18134 | 91 | 8.2 | 4.9 / 1.8 | 0.3 |
| 115 | WFI03-80941 | 79.75843 | -69.42771 | 321 | 7.7 | 6.6 / 5.3 | 8.2 |
| 118 | wfi09-holdout-3859 | 80.11866 | -69.18548 | 115 | 7.4 | 4.5 / 1.1 | 0.6 |
| 119 | wfi09-development-9010 | 80.26893 | -69.24191 | 77 | 7.4 | 1.9 / 3.2 | 0.6 |
| 120 | wfi09-holdout-1388 | 80.10675 | -69.17450 | 111 | 7.3 | 2.5 / 3.5 | 0.8 |
| 124 | wfi09-development-7411 | 80.25251 | -69.24326 | 60 | 7.0 | 1.8 / 2.1 | 0.6 |
| 126 | wfi09-development-3903 | 80.22701 | -69.23629 | 79 | 6.9 | 1.8 / 2.7 | 0.3 |
| 127 | wfi09-development-2854 | 80.21312 | -69.24118 | 78 | 6.9 | 4.2 / 3.2 | 0.8 |
| 128 | WFI05-74682 | 80.27100 | -69.37730 | 323 | 6.9 | 4.5 / 4.8 | 2.5 |
| 130 | wfi09-development-556 | 80.21028 | -69.22148 | 74 | 6.9 | 4.7 / 4.6 | 1.2 |
| 131 | wfi01-cadence-1033 | 80.37874 | -69.53086 | 159 | 6.8 | 6.7 / 1.7 | 2.5 |
| 137 | wfi01-cadence-1206 | 80.38361 | -69.52110 | 305 | 6.6 | 6.3 / 2.2 | 2.3 |
| 139 | WFI09-205451 | 80.28198 | -69.15928 | 376 | 6.5 | 5.9 / 3.3 | 5.8 |
| 142 | wfi09-development-3781 | 80.22348 | -69.23902 | 78 | 6.5 | 4.9 / 4.0 | 1.7 |
| 144 | wfi01-cadence-695 | 80.37388 | -69.52109 | 160 | 6.4 | 1.4 / 1.7 | 0.6 |
| 173 | wfi01-cadence-2338 | 80.40213 | -69.53264 | 260 | 5.7 | 5.7 / 2.6 | 2.8 |
| 179 | wfi01-cadence-2333 | 80.40337 | -69.52611 | 176 | 5.6 | 5.5 / 1.9 | 1.7 |
| 189 | wfi09-development-2248 | 80.21585 | -69.23195 | 44 | 5.5 | 3.5 / 1.6 | 0.3 |

Catalog labels cover OGLE-IV and the OGLE-III long-period table everywhere. The Gaia, MACHO and EROS-2 tables cover only the four `wfi01-cadence` and `wfi09-*` patches, so stars named `WFI01` to `WFI10` need those searches before any novelty claim.

## Reproduce

```bash
bash scripts/run_roman_lmc_variability_ranking.sh
```

The run is offline in the pinned image with 1.5 CPUs and 2 GiB. It took 36 s and 368 MiB. `ranking.csv`, `review.csv` and the input digests are in `outputs/roman-lmc-variability-ranking/20261222T105129Z/`. Code: [roman_lmc_variability_ranking.py](../../../src/roman_lmc_variability_ranking.py).
