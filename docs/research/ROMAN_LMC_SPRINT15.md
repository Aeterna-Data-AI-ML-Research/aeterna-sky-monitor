# Sprint 15 · WFI09-2986

20261219T100943Z-sprint15 · v2026.2.3 · TIER_3_EXPLORATORY

| Gate | Result | Evidence |
|---|---|---|
| 0 · provenance | WARN | Original 208/194 timing split retrospective. Separate 31-exposure prediction frozen in 2bfbe7c before cutout reads. |
| 1 · hygiene | PASS | 5928/5928 fixed-pixel checks clean for the original 402. All 194 held-out visits retained. Unchanged amplitude and alias weights. Raw aperture retained. No shared comparison peaks. Separately 950/950 clean in the supplemental test. Applies to prior samples only. Sparse follow-up assessed separately. |
| 2 · persistence | WARN | Original 208/194 retrospective. Supplemental 65/69 usable in 32 half-hour blocks. 4.2 h sine and 8.4 h contact adjusted p 0.000122063 and 0.000122063. RMS in pp against zero 14.409, sine 7.040, contact 2.474, descriptive three-harmonic 4.2 h 2.415. 0/7 reference alerts. Same epoch. No independent full-cycle confirmation or matched positive-control replay. Independent sparse follow-up 12/31 usable, 6/6 dates agree in sign. RMS 20.101 to 4.768 pp. UNDERPOWERED with 6 active blocks, exact p=0.015625, minimum 0.015625. |
| 3 · localization | WARN | 522 WFI09 visits. PSF1 and PSF2 radii 0.0224, 0.0288 px. Combined leakage up to 1.140% of the target amplitude. Alias bounds and strict mask from original 402 visits. Relative amplitude ranges 3.13% and 2.43% over 2.5–3.5 px. WFI08 frozen waveform on 28 frames gives 0.050 px displacement and 0.074 px direct tie. Block deletion 0.454 to 0.066 px, alternate PSF injection bias up to 0.014 px. WFI08 leakage up to 1.398% of target for the fixed waveform. Free-phase block sensitivity up to 0.454 px. Stable only with the waveform fixed. Review free-phase sensitivity. Unresolved centroid bias or deletion sensitivity. |
| 4 · timing gp | PASS | 402 M and 46 Q visits. Continuous frequency and per-detector Matérn noise give 4.19984 h (4.19938–4.20025 h central 68%). Earliest wrapped phase SD 0.0128 cycles conditional on a common waveform. Only the 4.2 h bin reaches 10% in any solution. Sparse noise scales depend on priors. S12 odd-term p=0.8669. Equal-depth binary remains possible. |
| 5 · multiband physics | WARN | Eight original aperture bands retained. In 45 paired F213 frames, widening the sky mask changes the PSF minus aperture gap from -0.442 to -0.180 AB mag. Median absolute leave-one-out residual for 10 comparison stars worsens from 0.120 to 0.131 mag. No reliable recalibration or secure subtype. |
| 6 · catalog novelty | PASS | 25 sealed searches from 20261219T092152Z-2986-regrade. 0 variables within 5 arcsec. 0 matches at 4.2 h, 8.4 h or tested aliases. |

## Independent observations

MAST returned 1,456 detector records. Screened 43 previously unused off-epoch F146 products by header and WCS before downloading pixels. Twelve October 24 exposures used EME2000 state vectors outside the supported time conversion. Only the remaining 31 received 81 × 81 cutouts (394,681,965 range bytes excluding metadata). The archive retains header retries, including failed offline attempts.

Local commit 2bfbe7c1c9b9add71f92c78629badde02e3a8e16 froze one 4.19984361 h prediction. October WFI07 and December WFI09 sample separate dates outside the November fits. 19 images lacked three registration stars and showed jump flags near the predicted core. Usable dates were 2026-10-06, 2026-10-10, 2026-10-11, 2026-10-14, 2026-10-18, 2026-12-08.

The daily predicted and observed deviations have a descriptive scale of 1.081. No rescaling entered the test. The protocol requires at least seven independent active blocks for a single prediction. 0/18 comparison stars passed, with none sufficiently powered to measure specificity. Future confirmation needs a fresh preregistered sample. These points cannot become a new blind test.

## Measurement sensitivity

With the waveform imposed, the largest shift over all deletions and three PSFs was 0.066 px. Varying the imposed period across the central interval and 4.2 h gave block shifts up to 0.066 px. With phase free the three maxima were 0.454, 0.382, 0.378 px. Registration used 9 stars. Frozen-template leakage uses the sum of absolute transfer bounds for four neighbors with five-block uncertainty estimates. The bound is conditional on the PSF models and waveform.

The paired F213 aperture changes from 23.935 to 23.667 AB mag on the same frames. This diagnostic and the original all-band fit have different support. Retain the original photometry until independent calibration succeeds.

## Reproduction

Use outputs/roman-verification/20261219T100943Z-sprint15/ for the sealed archive. See plan.json, quality.json, sparse.json, stability.json, free.json, stress.json, transfer.json, fixed.json and verified/gate_receipt.json. Each step has a script snapshot and events in progress.sqlite3. The receipt reuses Sprint 14 timing, hygiene and catalog evidence. Only the new sparse temporal prediction was preregistered for Sprint 15.

Offline science used pinned read-only Docker, 1.5 CPUs, 2 GiB including swap, one numerical thread and seed 20261213. Run bash scripts/run_roman_lmc_sprint15.sh for an offline replay of the grade.
