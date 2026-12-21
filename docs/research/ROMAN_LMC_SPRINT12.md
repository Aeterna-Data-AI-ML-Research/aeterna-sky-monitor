# Sprint 12 · WFI09-2986

Run `20261218T161927Z-sprint12` · previous tier `TIER_3_EXPLORATORY` · follow-up only

The 110 remaining visits yielded 93 usable measurements. The test of frozen predictions uses 35 new measurements. The three-harmonic 4.2 h waveform predicts the new measurements better than the frozen 8.4 h contact model. Neither trough has new coverage to establish a class.

Plan SHA-256 `b056cbd8b5165952b270177f3755fba52c22544d830dbb9c82b6e2c0a9864116`. The plan was sealed locally before pixel extraction. All 110 calibrated WFI09 headers matched their expected digests. Target and seven reference stamps fit on silicon. Reused 70 checksum-verified local files. Public S3 range requests for the rest totaled 721,555,216 bytes. Only the headers, ranges and extracts were verified for remote files. The full parent images were not downloaded.

## Selection

| Cohort | Attempted | Used |
|---|---:|---:|
| Sprint 8 | 438 | 402 |
| Sprint 11 | 31 | 27 |
| Sprint 12 previously measured | 70 | 58 |
| Sprint 12 new | 40 | 35 |
| Total | 579 | 522 |

Earlier selection masks are retained, including the 13-visit buffer. The new selection requires finite target measurements and errors, five valid references and a clean 1.5 px target core. No flux clipping. The primary aperture rates are neighbor-subtracted, with ensemble gain correction tested separately. All amplitudes are percentage points of the training median.

## Alternating minima

A is the trough of the training waveform. B follows 4.2 hours later. Negative A minus B means A is fainter. The joint fit uses a six-harmonic 8.4 h model on BJD TDB and generalized least squares. The covariance uses the Sprint 10 Matérn 3/2 scales of 1 pp correlated amplitude, 0.5 h timescale and 2.5 pp white noise. The comparison removes all odd harmonics for the 4.2 h model. Positive ΔBIC favors that simpler repeat.

| Reduction | A minus B (pp) | GP SE | 30 min SE | 60 min SE | ΔBIC | Leave-one-trough-out range |
|---|---:|---:|---:|---:|---:|---:|
| raw | -1.074 | 1.015 | 0.802 | 0.439 | +35.03 | -1.341 to -1.019 |
| gain | -1.190 | 1.015 | 0.861 | 0.421 | +34.33 | -1.555 to -1.142 |

| Trough | Elapsed hours | Central visits | Mean drop (pp) |
|---|---:|---:|---:|
| A | 0.984 | 8 | 24.20 |
| B | 5.184 | 7 | 23.31 |
| A | 9.384 | 8 | 24.98 |
| B | 13.584 | 7 | 23.08 |
| A | 17.784 | 6 | 25.00 |

Drops are measured within nine minutes of the frozen centers. They are descriptive averages. The joint odd-harmonic test gives Δχ² = 2.51 for six extra terms (conditional p = 0.867). The data do not establish alternating minima. All 17 lost extractions had zero usable reference measurements.

The reported errors are conditional on the chosen fold and noise model. Deletion removes observations within ±0.504 h of one predicted trough. Equal-depth binaries can have little odd-harmonic power.

## Frozen waveform predictions

Use the original Sprint 9 contact template and three-harmonic 4.2 h waveform at elapsed UTC, with no post-training adjustment. Integrate Matérn 3/2 and white noise over 80 grid points with equal prior mass. Log predictive density is the joint log marginal likelihood minus the training log marginal likelihood. Positive differences favor the Fourier waveform. Scores compare fixed templates, not the probabilities of stellar classes.

| Cohort | Reduction | n | Contact RMS | Waveform RMS | Δ log predictive density | Fixed-noise Δ |
|---|---|---:|---:|---:|---:|---:|
| new | raw | 35 | 2.709 | 1.851 | +7.872 | +3.967 |
| new | gain | 35 | 2.953 | 2.203 | +6.476 | +3.474 |
| legacy | raw | 58 | 2.499 | 2.272 | +4.446 | +2.065 |
| legacy | gain | 58 | 2.605 | 2.425 | +3.391 | +1.709 |
| sprint12 | raw | 93 | 2.580 | 2.123 | +10.683 | +6.501 |
| sprint12 | gain | 93 | 2.741 | 2.344 | +8.110 | +5.344 |
| all_nontraining | raw | 314 | 3.040 | 2.211 | +19.017 | +21.018 |
| all_nontraining | gain | 314 | 3.187 | 2.479 | +13.992 | +19.076 |

The primary sample covers 4 occupied 30-minute blocks. Within ±0.504 h of A and B it contributes 0 and 0 visits respectively. The decision rule needs coverage of both troughs, at least eight independent blocks, and a consistent log-score advantage above five in both reductions. Broader cohorts reuse prior measurements. A Fourier curve can describe binary modulation as well as pulsation.

Evidence in `outputs/roman-verification/20261218T161927Z-sprint12/` includes the plan, per-visit CSVs, minimum counts, comparison.json, alternation.svg, SQLite ledger, source snapshots, range receipts and checksums. Replay offline using `bash scripts/run_roman_lmc_sprint12.sh`. Acquisition alone used networking. The Docker image was pinned with 1.5 CPUs, 2 GiB memory and swap combined, and one numerical thread.
