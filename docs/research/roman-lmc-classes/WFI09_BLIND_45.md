# WFI09 blind search across 45 F146 exposures

14 December 2026 · Roman Dataset M · PID 1018 · Exploratory search

**No source cleared the full follow-up checklist.** The strongest lead is B2-13468. All identifiers here are local to this search. B1 and B2 identify the early and late detection images, respectively. The suffix is the zero-based row of that image's detection list. Use ICRS coordinates for cross-identification.

| Lead | RA, Dec (deg) | Trial period (h) | Discovery + held out | Held-out S/N | Early / late semiamplitude | Main uncertainty |
|---|---|---:|---:|---:|---:|---|
| B2-13468 | 80.07778428, −69.19200240 | 4.424 | 28 + 11 | 12.60 | 13.75% / 14.09% | Both PSF pairs localize it. Static registration is sensitive to which stars train the PSF. |
| B1-81101 | 80.11133926, −69.17090443 | 3.794 | 31 + 12 | 10.32 | 18.28% / 17.64% | Revised PSFs give 0.060 and 0.043 px offsets. One static fit has 0.273 px scatter in X. |
| B2-58644 | 80.17327457, −69.17532345 | 3.602 | 32 + 12 | 11.84 | 14.36% / 14.96% | Both discovery blocks independently pick this grid point. Initial PSFs disagreed and the adjusted shuffle test is weak. |
| B2-75511 | 80.18652133, −69.24361267 | 2.693 | 33 + 12 | 10.72 | 23.11% / 28.80% | Strong timing but aperture-dependent contrast and a similar waveform elsewhere. |

B2-13468's model reduced squared prediction error relative to a discovery-fitted straight line by 93% and 84% on the early and late withheld points. Removing any single held-out observation left S/N at least 9.64. Subtracting the median of 50 nearby comparisons left S/N 12.62. The high-to-low contrast was 28.0%, 27.2% and 26.8% at 2.5, 3 and 3.5 px. The revised phased PSFs gave offsets of 0.154 and 0.220 px. Static X scatter of 0.213 and 0.226 px exceeded the 0.200 px registration criterion. The early usable baseline covers only 1.19 trial cycles. Another signal at this grid point, B1-100050, correlated at r = 0.90 late and −0.29 early. Independent cadence and a stable local centroid are needed.

B2-75511 and B2-22885 share the 2.693 h grid point with correlations of 0.69 and 0.63 in the two windows. Their contrasts vary from 53–76% and 51–84% across apertures. B2-22885 also missed the 0.450 px localization cut with one revised PSF. A common period alone cannot distinguish intrinsic variability, crowding and shared instrumental structure.

## Search design and limits

- The 33 original sample visits supplied detections, waveform fits and comparison-star selection. The 12 previously designated holdout visits supplied the predictions test, six per block. The holdout is interleaved in time, so it cannot establish a third-epoch repeat. Pixel localization subsequently used both sets.
- The two first sample images produced 147,329 late and 110,312 early detections with the repository's 5σ DAO finder. Positive-flux detections had at least 5 px nearest-neighbor separation on their reference, with edges excluded. A 0.25 arcsec sky match removed earlier positions, including class-search provenance, discovery patches, original variability results, off-center and fresh stars, and the 19-object panel. The legacy two-patch area was masked on the late reference grid. Shared positions were assigned once, late reference first. Roster exclusions cannot prove historical novelty.
- Native three-pixel apertures used the archived WCS, ERR and DQ arrays. Of 138,485 positions, 104,119 qualified with ≥10 usable discovery and ≥4 held-out measurements and median discovery S/N >10 in at least one block. Only 13,684 qualified in both. Early-only and late-only totals were 43,344 and 47,091. There were 2,959,709 finite aperture measurements before qualification.
- The dense Sprint B screen needs points within five minutes. The early block has none. A sparse-cadence adapter used existing source detection, aperture, differential calibration, sine-matrix, multiple-testing, catalog and pixel routines. The production thresholds and scripts were unchanged. Calibration used opposite-parity stars and added a 2% floor in quadrature. Discovery fits scanned 460 frequencies from 1/14 to 1/0.45 per hour with separate phases, amplitudes and means in each block. The field-center barycentric approximation bounded relative timing differences at 0.251 s. Trial periods have unresolved aliases.
- Of 1,901 discovery fits with nominal S/N ≥6, 250 passed held-out S/N ≥4.5 and prediction improvement above 10 in summed chi-square, positive in each contributing block. One seeded within-block shuffle passed 82. This is a warning about contamination, not a calibrated false-discovery rate. The separate scatter screen yielded 2,998 discovery flags at Benjamini–Hochberg q ≤0.01 with two 3σ excursions. Of these, 1,293 repeated at nominal p <0.01 with a 3σ excursion. The combined list contained 1,309 positions, 167 with OGLE associations.
- Scores were saved before matching to seven local OGLE-IV classes and OGLE-III LPVs within 2 arcsec. None of the four listed leads matched. B2-13468 also had coverage in the cached Gaia DR3 variability, MACHO and EROS-2 queries without a variable match. A general Gaia source (4658274323304206592) lies 1.58 arcsec away. Other listed leads fall outside those cached cones. No new catalog requests were made.
- All 25 two-block timing triggers and the top five per single-block group by holdout S/N received detailed review. Exact within-block permutations of held-out measurements and their errors gave conditional p values. Multiplying by the 1,901 timing trials yielded 0.022 for B2-13468, 0.051 for B1-81101, 1 for B2-58644 and 0.0037 for B2-75511. Exchangeability can fail under time-correlated noise. These values do not measure discovery probability.
- The first reference selection gave two usable PSFs for 15/35. Replacing the brightest references with 64 nearby, isolated references selected for clean discovery support and S/N 25–200 enabled 35/35. The revised phased test supported 19/35 including 14/25 two-block signals. Both versions retain the 4σ target, 0.450 px offset and significant-neighbor veto. The two PSFs share target visits.
- The conservative post-search checklist requires both blocks with held-out S/N ≥4.5 each, lower prediction error than a line in each, S/N ≥4.5 after deleting any held-out point, a period below the upper grid boundary, no OGLE association or central saturation, positive aperture contrasts within a factor of 1.25, both static registrations and both phased and extrema localizations, and no contrary first-pair result. This exploratory ranking is separate from the formal verification protocol. No type, period, catalog novelty or discovery tier is confirmed.

## Local evidence

The six run directories are under `outputs/roman-wfi09-blind45/`. Every archive passed SHA-256 and SQLite integrity and foreign-key checks. Runs used the pinned science image offline, 1.5 CPUs, 2 GiB combined memory and swap, a single numerical thread, read-only inputs and SQLite stage logs. Peak process RSS was 743 MiB.

| Run UTC | Contents |
|---|---|
| 20261214T110711Z | Verified input manifest, reference lists and aperture measurements |
| 20261214T112050Z | Locked blind scores and subsequent catalog matches |
| 20261214T112146Z | Holdout permutations, nearby comparisons and cached-catalog coverage |
| 20261214T112222Z | Initial pixel fits and training support |
| 20261214T112926Z | Revised dual-PSF review, native masks, light curves and registration |
| 20261214T113309Z | Review CSV, phase plots, correlations, summary and exact adapter scripts |

For replay from the repository root, use the archived script copies under `tmp/wfi09-blind45/`. Substitute the new UTC run IDs for each argument in chronological order.

```bash
bash tmp/wfi09-blind45/run.sh extract
bash tmp/wfi09-blind45/run.sh blind 20261214T110711Z
bash tmp/wfi09-blind45/run.sh checks45 20261214T110711Z 20261214T112050Z
bash tmp/wfi09-blind45/run.sh pixel45 20261214T110711Z 20261214T112050Z
bash tmp/wfi09-blind45/run.sh ref45 20261214T110711Z 20261214T112050Z
bash tmp/wfi09-blind45/run.sh follow45 20261214T110711Z 20261214T112050Z 20261214T112146Z 20261214T112222Z 20261214T112926Z
```
