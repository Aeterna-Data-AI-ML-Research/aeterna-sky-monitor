# Sprint 14 · WFI09-2986

20261219T092757Z-sprint14 · v2026.2.3 · TIER_3_EXPLORATORY

| Gate | Result | Evidence |
|---|---|---|
| 0 · provenance | WARN | Original 208/194 timing split was retrospective. Local commit 438c44b froze 69 supplemental visits before pixel access. These visits are interleaved in the same epoch. |
| 1 · hygiene | PASS | 5928/5928 fixed-pixel checks clean for the original 402. All 194 held-out visits retained. Unchanged amplitude and alias weights. Raw aperture retained. No shared comparison peaks. Separately 950/950 clean in the supplemental test. |
| 2 · persistence | WARN | Original 208/194 retrospective. Supplemental 65/69 usable in 32 half-hour blocks. 4.2 h sine and 8.4 h contact adjusted p 0.000122063 and 0.000122063. RMS in pp against zero 14.409, sine 7.040, contact 2.474, descriptive three-harmonic 4.2 h 2.415. 0/7 reference alerts. Same epoch. No independent full-cycle confirmation or matched positive-control replay. |
| 3 · localization | WARN | 522 WFI09 visits. PSF1 and PSF2 radii 0.0224, 0.0288 px. Combined leakage up to 1.140% of the target amplitude. Alias bounds and strict mask from original 402 visits. Relative amplitude ranges 3.13% and 2.43% over 2.5–3.5 px. Approximate tie from 9 references gives 0.071 px. WFI08 block deletion moves the variable centroid by up to 0.454 px. Independent bias calibration still open. Unresolved centroid bias or deletion sensitivity. |
| 4 · timing gp | PASS | 402 M and 46 Q visits. Continuous frequency and per-detector Matérn noise give 4.19984 h (4.19938–4.20025 h central 68%). Earliest wrapped phase SD 0.0128 cycles conditional on a common waveform. Only the 4.2 h bin reaches 10% in any solution. Sparse noise scales depend on priors. S12 odd-term p=0.8669. Equal-depth binary remains possible. |
| 5 · multiband physics | WARN | Eight aperture bands retained. Joint field-PSF check across 347 dithers with fixed WFI09 geometry, shared neighbors and individual target fluxes differs by -0.454 mag in F213. Calibration and crowding sensitivity unresolved. No secure subtype. |
| 6 · catalog novelty | PASS | 25 sealed searches from 20261219T092152Z-2986-regrade. 0 variables within 5 arcsec. 0 matches at 4.2 h, 8.4 h or tested aliases. |

## Coverage and reproducibility

The archive query returned 1,456 detector records. The 69 extra PID 1018 visits were outside the original Dataset M list. They span the same November 29–30 epoch. No fresh single F146 campaign with adequate contiguous coverage was identified. Supplemental range requests totaled 1,244,142,756 bytes excluding the separate header screen.

The follow-up used commit 438c44bed88df0c0557f9fe25c50e56f7988e67b and two frozen predictions. The half-hour block test used 16,384 sign draws with two trials. Its conditional significance does not establish independence across observing epochs. Only the follow-up had this freeze. The original split retains its historical provenance.

Use outputs/roman-verification/20261219T092757Z-sprint14/ for the sealed archive. See verified/gate_receipt.json, followup.csv, supplement.json, history.json, supplement_history.json, registration_check.json, joint.json and refined.json. The latter gives 16th, 50th and 84th percentiles and per-detector noise intervals. The ±35 s clock stress test is a sensitivity check. The joint filter fit is diagnostic and uses the original geometry, not an independent calibration.

Science ran offline in pinned read-only Docker, 1.5 CPUs, 2 GiB including swap, one numerical thread, seed 20261213. Only metadata and bounded acquisitions had network access. Each step has a code snapshot and events in progress.sqlite3. Replay the grade with `bash scripts/run_roman_lmc_sprint14.sh`.
