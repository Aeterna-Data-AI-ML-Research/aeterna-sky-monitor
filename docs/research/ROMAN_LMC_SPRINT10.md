# Sprint 10 · WFI09-2986

Run `20261218T150938Z-sprint10` · v2026.2.3 · **TIER_3_EXPLORATORY**

The changing light repeats near 4.2 hours. The data leave its cause open. No new exposures were requested.

Receipt SHA-256 `db32a9dcb2ca90a4a5dc8ec5e1bc762b1d27c4e9e0510adc1ffaf900985166f3`. See `outputs/roman-verification/20261218T150938Z-sprint10/verified/gate_receipt.json`.

| Gate | Status | Evidence |
|---|---|---|
| stage_0_provenance | WARN | Retrospective. The 4.2 h and 8.4 h hypotheses and split were previously inspected. No prior candidate-specific Git and file freeze. |
| stage_1_hygiene | WARN | 4900/5193 fixed-coordinate predecessor checks verified. 110 clean test visits. Amplitude 21.135 to 21.091 pp, maximum weight change 0.451 pp. Raw RMS 2.2640 pp, trial gain RMS 2.5254 pp. Selected raw. 0 shared comparison peaks. BJD midpoint states {'DEFINITIVE': 216, 'PREDICTED': 186}. Predecessor coverage, prior saturation or clean-history retention needs review. |
| stage_2_persistence | WARN | 4.2 h fixed, signed holdout scale 0.9980, adjusted p 0.000244126, 0/7 references pass. Previously inspected arms, no fresh positive control replay. |
| stage_3_localization | WARN | 4.2 h WFI09 offset 0.0040 px. Max individual bound 0.1665 pp vs 2.1040 pp. Incomplete radius and cross-detector centroid tests. |
| stage_4_timing_gp | WARN | Conditional 11 bins, 21 frequencies each with tied jitter scales, 503.06 h span. No continuous phase posterior or unique cycle count. 2P symmetry from Sprint 9. |
| stage_5_multiband_physics | WARN | 8 finite-aperture bands. Synthetic I0 21.723 vs LMC fundamental 19.203 mag. Radial PSF check with fixed geometry, incomplete joint dither fit. ESA HST/JWST footprint rows 0. |
| stage_6_catalog_novelty | PASS | Reused sealed Sprint 7 cones. 0 flagged variables in 5 arcsec, 0 period matches. No catalog association does not prove novelty. |

## Timing and localization

Formal WFI09 fit on 402 visits gives 4.19841 ± 0.00319 h and 21.05 ± 0.16% first-harmonic semiamplitude. The fit errors assume independent residuals. The half-hour signed block test uses the earlier 208 visits to predict 194 later visits. Adding the harmonic lowers withheld RMS from 3.99 to 2.30 percentage points. The two-trial adjustment covers the specified timing hypotheses only. The earlier search involved more trials.

The localization uses the existing native-pixel PSF and moment operators with the frame gain undone. The leakage estimates cover linear transfers on the registered apertures. The observed time variation could still be diluted.

The 4.2 h bin carries 99.992% conditional weight across 11 cycle counts. The required bin centers in hours are [4.2]. The weights condition on a common two-harmonic model fitted to Dataset M and 46 Q F146 visits. The grid integrates 21 equal frequency steps per bin and 80 Matérn noise combinations, sharing noise scales across independent detector processes. The formal period error alone propagates to 0.09 cycles across the baseline. The earlier test of alternating minima at 8.4 h gave -0.77 ± 0.40 percentage points. Even a unique brightness period would permit nearly equal eclipses.

## LMC period–luminosity test

Synthetic OGLE-system magnitudes from Roman F062, F106, F158 and F213 use CALSPEC spectra, CCM extinction with a 0–1.6 mag V-scale grid, three extinction laws (R_V 2.5, 3.1 and 3.7) and uniform color-excess weighting. The intervals contain the middle 68% of conditional draws. Uncertainty includes a 0.16 mag phase floor, the archived calibration and formal ERR terms, a PSF floor and a conditional neighbor covariance penalty from fitting the same local positions with a 0.25 px radial profile. Other bands remain in the eight-band slope and scene checks. No blended catalog colors enter the fit.

| Quantity | Inferred | Fundamental | First overtone |
|---|---:|---:|---:|
| I0 | 21.72 (21.44–21.96) | 19.20 | 18.83 |
| V0 | 21.86 (21.38–22.19) | 19.65 | 19.21 |
| W_I | 21.50 (21.26–21.74) | 18.60 | 18.17 |

At an illustrative LMC distance modulus of 18.49, the central absolute I magnitude is 3.23. Synthetic I0 medians span 21.17–21.72 across the raw, phase-corrected and scene fits with CALSPEC and blackbody spectra. These reductions share data. The object is fainter than both [OGLE LMC δ Scuti relations](https://acta.astrouw.edu.pl/Vol73/n2/pdf/pap_73_2_1.pdf#page=16) at 0.175 days. The 0.35-day alternative lies outside that classification range. Membership and binarity remain unproven.

## Coverage before acquisition

The late M sequence spans 21.21 h, but gaps longer than five minutes break it into runs of at most 5.97 h. The 141 visits outside the 438 Sprint 8 stamps reach 4.10 h continuously. The early M pointings miss the target. The prior Q data provide a separated timing check. Counts below use 24 phase bins in each of two consecutive 8.4 h intervals starting at the first science midpoint. They measure sampling before any new quality cuts.

| Sample | Visits | First interval | Second interval | Bins in both |
|---|---:|---:|---:|---:|
| Measured | 402 | 13/24 | 24/24 | 13/24 |
| Outside Sprint 8 | 141 | 17/24 | 8/24 | 7/24 |
| All on silicon | 579 | 24/24 | 24/24 | 24/24 |

| Predicted trough (hours from first midpoint) | Measured | Outside stamps | On silicon |
|---:|---:|---:|---:|
| 0.99 | 27 | 1 | 30 |
| 5.19 | 0 | 31 | 31 |
| 9.39 | 28 | 1 | 30 |
| 13.59 | 22 | 4 | 30 |
| 17.79 | 22 | 1 | 26 |

These ±0.504 h windows use the Sprint 9 contact template. The counts are predictions, not observed eclipses. The 31 visits at the missing trough offer a targeted follow-up after freezing the predicted depths. Do not treat that window as an independent pair of orbits.

The SQLite ledgers, source snapshots, phase coverage, likelihood grids, earlier data hashes and synthetic photometry accompany the receipt. All science ran offline with 1.5 CPUs, a 2 GiB memory and swap ceiling and one numerical thread. Only archive queries and calibration metadata or reference files used network access.
