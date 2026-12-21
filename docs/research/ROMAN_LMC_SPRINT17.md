# Sprint 17 · WFI09-2986

20261219T151058Z-sprint17 · v2026.4

## Can the light curve distinguish eclipses from pulsation?

TIER_2_VERIFIED · OPEN_DEGENERATE

An equal-depth eclipse model reproduces the symmetric waveform and its blue-band variation. The timing comparison cannot separate it from pulsation. The large temperature swings in the tested blackbody fits would produce too much variation in F062. Allowing mostly area changes gives a much closer blue-band prediction. No unique orbital signature was found.

Descriptive extension to 587 unique F146 visits at fixed period. Alternating trough difference -1.115 ± 1.008 pp. Odd harmonics p=0.8489, ΔBIC(2P minus P) +35.58. Power for 1 pp sinusoidal orbital contrast 4.6% at 1% size, 80% at 3.04 pp. Rise 49.83% of cycle, departure from mirror symmetry p=0.949.

Eight original aperture bands retained. In 45 paired F213 frames, widening the sky mask changes the PSF minus aperture gap from -0.442 to -0.180 AB mag. Median absolute leave-one-out residual for 10 comparison stars worsens from 0.120 to 0.131 mag. No reliable recalibration or secure subtype. The stellar colors remain compatible with both pulsation and binarity. 

Shape training 208 visits, comparison 194 visits. Equal eclipses versus 8000 K radial proxy RMS 2.200 versus 2.221 pp. Paired 95% interval for eclipse minus radial RMS [-0.127, +0.076] pp. Dataset Q 348 visits, short minus long wavelength amplitude scale -0.026 ± 0.278. F062 RMS 2.93 versus 9.37 pp. Constant-temperature area model 2.92 pp. Equal-depth eclipses remain plausible. Physical origin unresolved.

## Prediction errors

RMS in percentage points. Each model uses the same archived period. Only its shape is trained on M0. Each M comparison removes one mean. The two Q columns remove offsets for each detector and observing sequence. Smaller is better.

| Model | M1 raw | M1 gain | S14 raw | Q F062 | Q F087 |
|---|---:|---:|---:|---:|---:|
| Equal disks + tidal modulation | 2.200 | 2.460 | 2.328 | 2.932 | 2.810 |
| Roche contact geometry | 2.831 | 3.018 | 2.473 | 3.156 | 2.894 |
| Radial proxy 6500 K | 2.211 | 2.466 | 2.430 | 11.971 | 5.389 |
| Radial proxy 8000 K | 2.221 | 2.473 | 2.459 | 9.370 | 4.750 |
| Radial proxy 9500 K | 2.235 | 2.483 | 2.491 | 7.636 | 4.117 |
| Two radius harmonics | 2.265 | 2.515 | 2.537 | 5.009 | 4.498 |
| Constant temperature, varying area | 2.349 | 2.595 | 2.653 | 2.916 | 2.906 |
| Small thermal coefficients | 2.392 | 2.632 | 2.733 | 3.518 | 3.052 |
| Symmetric Fourier reference | 2.194 | 2.459 | 2.330 | 2.911 | 2.846 |

## Interpretation and limitations

The best-fitting repeat period and trial orbital period are distinct hypotheses. Equal consecutive eclipses can repeat at half the orbital period. A better BIC for P identifies a simpler waveform. It cannot exclude that geometry. The orbital power calculation assumes a sinusoidal depth contrast and the specified covariance.

The 522 prior and 65 supplemental F146 measurements use separate zero points. Three harmonics at P are compared with six at 2P. The reflection test fits the symmetry axis and compares cosine-only terms to independent sine and cosine coefficients. Conditional p-values assume a Matérn 3/2 process of 1 pp at 0.5 h and 2.5 pp white noise. The reported errors condition on the adopted ephemeris. The paired RMS interval resamples 16 half-hour blocks 10,000 times. It excludes model selection and training uncertainty. The M1, S14 and Q observations were inspected in earlier sprints.

The equal-disk approximation uses a circular orbit, uniform disks, free inclination and radius, sinusoidal tidal modulation and constant dilution. The contact model retains the earlier Roche geometry with refitted phase, brightness ratio and dilution. The radial proxies use a sinusoidal radius, two temperature harmonics and blackbody spectra integrated over cached Roman passbands. The temperature grid contains assumed model scales. Several fitted coefficients reach bounds. None of the proxy fits measures the actual radius, temperature or orbital inclination.

Band scaling fits within each sequence and detector using the M prediction. F062/F087/F106 versus F158/F184 is a descriptive contrast, with F213 reported separately because of its sky sensitivity. Errors use the larger of a formal residual-scaled estimate and a half-hour clustered estimate. Sparse sampling, shared flux calibration and normalization can bias these uncertainties. A constant-temperature model is a limiting case. The checks on alternate apertures, phase and lower thermal amplitudes are exploratory.

## Archive and next test

Retrospective shape comparison on the prior disjoint split. MAST returned 1456 records, 0 new IDs. Remaining off-epoch F146 coverage spans 15.63 min. HST and JWST overlap counts 0 and 0. ESO returned 328 products including VMC measurements on 26 MJD dates. Nearest VMC entry 1.740 arcsec away. No new science downloads.

A field footprint does not establish a distinct source measurement. Resolve the target from nearby VMC sources before using older photometry. The most direct new test would be phase-resolved spectra for two sets of lines moving in opposite directions on the proposed orbit. Simultaneous blue and near-infrared monitoring of both minima would test the thermal predictions.

Archive under outputs/roman-verification/20261219T151058Z-sprint17/. See shape.json, colors.json, expanded.json, external.json, screen.json, progress.sqlite3 and verified/gate_receipt.json. Offline Docker used 1.5 CPUs, 2 GiB including swap, one numerical thread and seed 20261213. Only the archive inventory used networking. Replay the grade with bash scripts/run_roman_lmc_sprint17.sh replay.

## Official verification

### WFI09-2986 · TIER_2_VERIFIED · Classification OPEN_DEGENERATE · binary, pulsator · SINGLE_EPOCH_VERIFIED

Refer the single-epoch verified discovery for human review before external release.

| Gate | Status | Finding |
| --- | --- | --- |
| stage_0_provenance | PASS_SINGLE_EPOCH | Retrospective shape comparison on the prior disjoint split. MAST returned 1456 records, 0 new IDs. Remaining off-epoch F146 coverage spans 15.63 min. HST and JWST overlap counts 0 and 0. ESO returned 328 products including VMC measurements on 26 MJD dates. Nearest VMC entry 1.740 arcsec away. No new science downloads. |
| stage_1_hygiene | PASS | 5928/5928 fixed-pixel checks clean for the original 402. All 194 held-out visits retained. Unchanged amplitude and alias weights. Raw aperture retained. No shared comparison peaks. Separately 950/950 clean in the supplemental test. Applies to prior samples only. Sparse follow-up assessed separately. |
| stage_2_persistence | PASS_SINGLE_EPOCH | Original 194-visit holdout has 16 blocks, adjusted p=0.0002441, 0/7 reference alerts. The separate Sprint 15 prediction remains UNDERPOWERED with 6 active dates and exact p=0.015625. No pooling or new timing test. |
| stage_3_localization | PASS | 522 WFI09 visits. PSF1 and PSF2 radii 0.0224, 0.0288 px. Combined leakage up to 1.140% of the target amplitude. Alias bounds and strict mask from original 402 visits. Relative amplitude ranges 3.13% and 2.43% over 2.5–3.5 px. On 28 WFI08 images, the old free-phase shift of 0.454 px falls to 0.060 px using the sampled waveform. Fitting four neighbors per frame yields 0.051 px displacement and 0.074 px cross-detector separation. Across three PSFs maximum deletion shift 0.059 px, injected central bias 0.094 px. Combined WFI08 leakage bound 0.382% with free neighbors versus up to 5.572% with a shared scene. Worst individual bound across both fits 3.062%. Displaced injections reversed direction in 0/144 full and 6/24336 deletion trials. These sensitivity tests reuse the frames. |
| stage_4_timing_gp | PASS_SINGLE_EPOCH | 402 M and 46 Q visits. Continuous frequency and per-detector Matérn noise give 4.19984 h (4.19938–4.20025 h central 68%). Earliest wrapped phase SD 0.0128 cycles conditional on a common waveform. Only the 4.2 h bin reaches 10% in any solution. Sparse noise scales depend on priors. S12 odd-term p=0.8669. Equal-depth binary remains possible. Primary conditional GP weight 0.9999915. No independent season phase lock. Sprint 17 descriptive extension to 587 unique F146 visits at fixed period. Alternating trough difference -1.115 ± 1.008 pp. Odd harmonics p=0.8489, ΔBIC(2P minus P) +35.58. Power for 1 pp sinusoidal orbital contrast 4.6% at 1% size, 80% at 3.04 pp. Rise 49.83% of cycle, departure from mirror symmetry p=0.949. |
| stage_5_multiband_physics | PASS_SINGLE_EPOCH | Eight original aperture bands retained. In 45 paired F213 frames, widening the sky mask changes the PSF minus aperture gap from -0.442 to -0.180 AB mag. Median absolute leave-one-out residual for 10 comparison stars worsens from 0.120 to 0.131 mag. No reliable recalibration or secure subtype. The stellar colors remain compatible with both pulsation and binarity. Shape training 208 visits, comparison 194 visits. Equal eclipses versus 8000 K radial proxy RMS 2.200 versus 2.221 pp. Paired 95% interval for eclipse minus radial RMS [-0.127, +0.076] pp. Dataset Q 348 visits, short minus long wavelength amplitude scale -0.026 ± 0.278. F062 RMS 2.93 versus 9.37 pp. Constant-temperature area model 2.92 pp. Equal-depth eclipses remain plausible. Physical origin unresolved. |
| stage_6_catalog_novelty | PASS | 25 sealed searches from 20261219T092152Z-2986-regrade. 0 variables within 5 arcsec. 0 matches at 4.2 h, 8.4 h or tested aliases. |

## Aliases with at least 10% conditional GP weight

- 4.20000000 h · primary 100.00%, strict mask 100.00%, sensitivity 100.00%, clean history 100.00%, subpixel corrected 100.00%

## Difference centroids

- WFI09 · r 0.0224 px · χ² 1.2319 · p 0.54014
  - 3009 · +0.02156 ± 0.02024 px · z 1.065
  - 2954 · +0.01301 ± 0.02128 px · z 0.6111
  - 2945 · +0.006383 ± 0.0209 px · z 0.3054
  - extra_peak · -0.01656 ± 0.01817 px · z -0.9114
- WFI08 · r 0.05141 px · χ² 9.2102 · p 0.010001
  - 3009 · +0.02981 ± 0.04795 px · z 0.6217
  - 2954 · -0.003295 ± 0.06209 px · z -0.05306
  - 2945 · -0.02028 ± 0.05953 px · z -0.3406
  - extra_peak · -0.05138 ± 0.01873 px · z -2.742
- WFI08 to WFI09 · r 0.07351 px · χ² 1.251 · p 0.535
  - 3009 · +0.07239 ± 0.05687 px · z 1.273
  - 2954 · +0.06444 ± 0.07266 px · z 0.887
  - 2945 · +0.04949 ± 0.07064 px · z 0.7006
  - extra_peak · -0.02742 ± 0.03053 px · z -0.8981

## Multiband photometry

STANDARD

F062 × 42, F087 × 46, F106 × 46, F129 × 43, F146 × 46, F158 × 38, F184 × 41, F213 × 46

