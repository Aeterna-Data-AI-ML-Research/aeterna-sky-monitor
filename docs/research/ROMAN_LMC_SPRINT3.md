# Sprint 3 · Why the WFI09 periods failed

Batch `20261218T100145Z-sprint3` reproduced the original three-patch scanner.
The code matched the source hash in `m_discovery_search.json`. Of 24,253 eligible
stars, 24,218 could be scored. All archived scores, alert decisions, and the
order of all 136 queue entries agreed within the replay checks. There were
145 alerts before the 50-per-patch cap. No science thresholds or tiers changed.

## What the verification failures mean

All 14 were general variability alerts. A periodogram maximum was recorded for
each, even when too weak to support a periodic claim. Six peaks had power below
0.12, six more failed the split test, and two passed it (631 and 8649).
Only 3142 exceeded the separate calibrated periodic threshold. None passed both.
These are diagnostic comparisons, not a new selection rule.

| WFI09 patch and sources | Period (h) | Rejection evidence |
|---|---:|---|
| Development 3359, 9235, 3142, 1377, 7751 | 2.04917 | Same rounded peak as 190 stars including these five. This is half the 4.09834 h window, the longest period the scanner could return. |
| Development 6804, 1041, 6496 | 1.20539 | Same rounded peak as 111 stars including these three, seven grid steps above the minimum frequency. |
| Development 4732 | 1.86287 | 399 independent points, signed scale below zero, p = 0.92353 |
| Holdout 4447 | 1.36611 | 20 points, signed scale below zero, p = 0.80525 |
| Holdout 4796 | 1.70763 | 21 points, signed scale below zero, p = 0.93561 |
| Holdout 631 | 0.39551 | 20 points, p = 0.03723. Prior bright-footprint warning remains. |
| Fresh 8649 | 0.81538 | 23 points, p = 0.08093. Window boundary and poor scene fit. |
| Fresh 2986 | 0.78332 | 415 points, p = 0.30302. The fixed model increased RMS. |

Sprint 1 rejected eight on shared patch periods rounded to 0.001 h.
The 13 within-group correlations range from −0.796 to +0.961. Common
trends are plausible, but neither a shared grid peak nor correlation identifies
the instrumental cause. These eight did not receive the Sprint 2 prediction test.
[The other six](ROMAN_LMC_SPRINT2.md) all missed the one-sided p < 0.01
criterion on disjoint visits. The receipts reject the proposed periodic claims.
A different waveform or aperiodic variation remains possible.

## Scanner benchmark

| Group | Any alert | Alert plus split support | Period threshold plus split support |
|---|---:|---:|---:|
| OGLE matches | 11/14 | 5/14 | 1/14 |
| OGLE outside threshold calibration | 7/9 | 5/9 | 1/9 |
| OGLE with close quiet comparisons | 6/8 | 4/8 | 1/8 |
| Matched quiet comparisons | 0/95 | 0/95 | 0/95 |
| Broader catalog-screened comparisons | 3/279 | 1/279 | 1/279 |
| Rejected hypotheses | 14/14 | 2/14 | 0/14 |
| Comparisons matched to rejected hypotheses | 1/140 | 0/140 | 0/140 |

Groups overlap. Counts above use scored objects. One of the 280 broader controls
had inadequate data and is retained in the roster. The 14 reciprocal OGLE matches
within 0.30 arcsec comprise three delta Scuti stars (3 alerts), eight RR Lyrae
(7 alerts), and three eclipsing binaries (1 alert). Only one of nine available
catalog periods fell inside its search window. OGLE-LMC-DSCT-08557 gave
1.6941 h against 1.6804 h. Five objects lacked period truth in the local tables
used here. No inference about novelty follows from this benchmark.

Controls were matched in the same patch on brightness, crowding, qualification
S/N and coverage, excluding known variable positions within 5 arcsec using the
cached tables. The previous 330-control study prefiltered alerts, so its roster
could not give an unbiased estimate here. The quiet screen used 21 checksum-verified
late WFI09 F146 frames outside all discovery visit lists, separate ensemble stars
and at least 12 usable aperture measurements consistent with constant flux
(p ≥ 0.05 using the reported errors). Matching with a distance limit of 3 retained
60 development, 31 holdout and 4 fresh comparisons for eight OGLE stars.
Median absolute brightness and coverage differences were 20.5% and 2.5 percentage
points. These controls can still contain variables. Under independent Bernoulli
sampling the one-sided 95% upper bound from zero in 95 is 3.10%. Shared
visits and uneven patch representation limit generalization.

## Window dependence

The separate sealed validation archive contains 12 OGLE targets, one with no data
(OGLE-LMC-ECL-31768). We compared the first 4.098336 h of each longest block with
all available visits. The same scanner still fits its periodogram on the longest
contiguous segment. This is a peak agreement diagnostic, without transferring
WFI09 alert thresholds to other fields.

| Within 10% of catalog P, allowing half or double for binaries | Short | Full |
|---|---:|---:|
| Delta Scuti | 3/5 | 5/5 |
| Eclipsing binaries | 0/4 | 4/4 at half-period |
| RR Lyrae | 0/2 | 1/2 |
| Total | 3/11 | 10/11 |

Only two truths were in range in the short run. DSCT-01398 also counted
because its 2.094 h period lay just outside the 2.048 h boundary but within
tolerance. Full coverage yielded six direct matches and four half-periods.
The four separate quiet references had no split-supported peaks in either run.

**Next experiment.** Separate variability triage from period validation.
Use longer existing blocks for period proposals and validate predictions on
untouched visits. Preserve a separate channel for irregular variability.
Compare shared-peak rejection against known positives before adopting a new cut.

## Reproduction

Run `bash scripts/run_roman_lmc_sprint3.sh` from the repository with the local
archives mounted. The offline Docker stages use 1.5 CPUs, 2 GiB including swap
and single-threaded numerical libraries. The original peak process RSS was
539.3 MiB. The staged input archive and the results stay inside the workspace.

Under `outputs/roman-verification/20261218T100145Z-sprint3/`, see `cases.csv`,
`shared_pairs.csv`, `benchmark.csv`, `window_test.csv`, `report.md` and
`progress.sqlite3`. The 18-file manifest and SQLite integrity and foreign-key
checks passed. SHA-256 of SHA256SUMS is
`ce39618ae19b26ff6aa47773ecf54a2eafa0237416690fd1496fb74121d8745f`.
