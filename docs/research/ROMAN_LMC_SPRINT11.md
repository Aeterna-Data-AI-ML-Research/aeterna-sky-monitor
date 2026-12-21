# Sprint 11 · WFI09-2986 · INCONCLUSIVE

The 4.2-hour waveform predicts the brightness level better. The 8.4-hour contact model fits the local shape slightly better after removing a mean offset. One trough cannot determine the physical class.

Local preregistration commit `a45a603d693b950b48dbb8cc4ef50f0599942fae`  
SHA-256 `d1785e9ac341998aba1bf1a2d77acb20bb517f59974b9616b99e024ada799f6d`  
Run `20261218T152906Z-sprint11` · prior v2026.2.3 tier `TIER_3_EXPLORATORY`. No regrading.

## Data and exclusions

All 31 WFI09 F146 range extracts matched the planned ASDF headers (559,011,819 requested bytes). Each contains eight 51 × 51 stamps for 2986 and its seven references. Hashes cover the extracts and requested ranges only. Visit 1173 appeared in an older confirmation file and enters the sensitivity analysis only. 4 visits had insufficient reference registration and were excluded (1145, 1157, 1164, 1172). The primary test uses 26 measurements, including 7 within nine minutes of the predicted trough.

## Predictive errors

All figures are in percentage points of the training median. Depth is the drop from the training mean in the central window. Scores use fixed Sprint 9 predictions. No amplitude, phase or zero point was fitted to the new data. The shape diagnostic removes the average residual and is secondary.

Observed central depth **23.31 pp**, or 22.88 pp after gain correction.

| Frozen model | Depth | Primary RMS | Shape RMS | Gain RMS | All usable RMS |
|---|---:|---:|---:|---:|---:|
| 8.4 h contact | 18.61 | 5.08 | 2.14 | 5.11 | 5.02 |
| 4.2 h three harmonics | 25.66 | 2.48 | 2.40 | 2.85 | 2.44 |
| 4.2 h two harmonics (secondary) | 24.76 | 2.33 | 2.31 | 2.68 | 2.30 |

Mean observed minus predicted flux is -4.61 pp for contact and +0.61 pp for three harmonics. The exact two-sided paired squared-loss sign test has 2 half-hour blocks, p = 0.500 and a best attainable p = 0.500. The preregistered p < 0.01 threshold was unreachable. At least eight independent nonzero blocks are necessary. New windows at both eclipse phases would help distinguish alternating depths. A Fourier waveform can also describe binary modulation.

## Reproduction

Run `bash scripts/run_roman_lmc_sprint11.sh` from the repository with the sealed local inputs. See `outputs/roman-verification/20261218T152906Z-sprint11/` for the per-visit CSV, test JSON, minimum.svg, acquisition receipts, source snapshots and SQLite ledger. The pinned image used 1.5 CPUs, 2 GiB memory and swap combined and one numerical thread. Only acquisition had network access.
