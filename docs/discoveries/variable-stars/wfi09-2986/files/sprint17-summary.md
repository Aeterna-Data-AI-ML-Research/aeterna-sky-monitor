# WFI09-2986 · TIER_2_VERIFIED · Classification OPEN_DEGENERATE · binary, pulsator · SINGLE_EPOCH_VERIFIED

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
