# Sprint 6 · WFI09 variability and asymmetric RR Lyrae templates

This is a retrospective diagnostic with the Sprint 4 splits and Sprint 5 contrast visits. No production thresholds, verification receipts or discovery tiers changed. Both candidates show variability in disjoint windows on WFI09. Neither has a confirmed period or a new independent epoch.

## Timing and detector checks

Use the archived visit IDs and at least 30 minutes between windows. The Sprint 4 broad variability screen requires a ratio of robust scatter to adjacent-point noise of at least 1.5, at least ten adjacent pairs of 10-minute bins and positive serial correlation with permutation p < 0.01. The minimum p with 4,095 shuffles is 1/4,096. These are screening statistics after selection, not discovery probabilities.

| Source | Discovery / confirmation visits | Raw ratios | With shared detector signal and pointing removed | Remaining issue |
|---|---:|---:|---:|---|
| 2986 | 208 / 194 | 4.79 / 3.64 | 5.20 / 3.34 | Only 13 additional clean samples in the 48-visit short series, with six adjacent bin pairs |
| 171961 | 252 / 197 | 1.57 / 3.79 | 1.86 / 3.60 on 215 / 197 visits | 37 discovery visits outside the 438-header set. The full discovery window is sensitive to the detector correction. |

The detector model uses a per-visit median from 180 WFI09 controls, projected detector x and y and a sine and cosine of each subpixel coordinate. Fit coefficients on discovery visits only. Both corrected windows of each star reached p = 1/4,096. The two stars have residual correlations of 0.195 and 0.232 over 205 and 190 shared visits. The test cannot exclude all common systematics, persistence or unresolved blends.

### Comparison-star sensitivity

2986 clears the screen with all 180 comparison stars and either disjoint 90-star subset. Its worst gain-only discovery / holdout ratios are 4.11 / 3.09. Prioritize 2986 for an independent epoch and the remaining catalog checks.

For 171961, fitting gain alone on the 215 discovery visits with WCS and applying it to all 252 gives 1.416, below the 1.5 threshold. Refitting gain on the full discovery window gives 1.518. The even and odd comparison subsets give 1.344 and 1.544 respectively, with one fewer usable discovery visit for the odd subset. All holdout ratios exceed 3.4. The development flux archive shares 425 of 462 canonical IDs including buffer visits. The 37 additional IDs are outside the checked header set. Trace their upstream photometry before interpreting the borderline discovery result. Keep this candidate open.

### Neighbor leakage

Use 12 high and 12 low native exposures per arm, ERR-weighted PSF fits and DQ masking. Add peaks from the discovery stack only, at least 2.5 px and at most 11 px from the target, above five robust sky deviations. Hold the resulting scene fixed on the confirmation set. Project the alternate PSF of each neighbor through the fitted operator to estimate linear transfer. Sum the maximum transfer times absolute contrast plus 1.96 standard errors for each neighbor, plus estimated static transfer drift. Divide by the absolute target contrast.

| Star | Modeled neighbors | Holdout contrast S/N, PSF1 / PSF2 | Largest modeled fraction across arms and PSFs |
|---|---:|---:|---:|
| 2986 | 4 | 27.42 / 32.60 | 1.58% |
| 171961 | 4 | 13.01 / 6.08 | 0.99% |

These are stress estimates conditional on the fitted scenes. High and low visits were selected from the photometry, so the contrast S/N cannot establish independent detection significance. A faint unresolved companion, a nonlinear contaminant or a source beyond the search radius could evade this check. There is no period-specific verification pass.

## Catalog coverage

Both 2″ circles fit within the verified local cones. There are no variable associations in the cached OGLE lists, Gaia DR3 variability, EROS-2 periodic, MACHO variable or MACHO eclipsing data. The nearest OGLE entries are RRLYR-12103 at 30.27″ from 2986 and DSCT-08649 at 8.40″ from 171961. Gaia DR3 source 4658280233182610944 lies 1.873″ from 2986 after the proper-motion adjustment. It is a general source entry, with no established identification here. The earlier 2986 receipts also record a VMC hit and no SIMBAD or VSX hits. Full 25-catalog novelty remains open for both.

## RR Lyrae benchmark

Use the same nine unique OGLE stars and 300 quiet controls. The archived RRc table supplies 8.698692 h for 11717 and 9.1938984 h for 11497, filling the two blanks in Sprint 5 without changing that archive. Count a period match within 10% of any listed mode. Recovery also requires the independent timing pass.

| Search | Period matches | Held-out recovery | Quiet alerts |
|---|---:|---:|---:|
| Sprint 5, 6 h cap | 0/9 | 0/9 | 1/300 |
| Sprint 5, 16 h cap, 1.25 cycles | 3/9 | 2/9 | 1/300 |
| Sprint 5, 16 h cap, 0.75 cycles | 4/9 | 1/9 | 1/300 |
| Sprint 6, sine | 6/9 | 3/9 | 1/300 |
| Sprint 6, asymmetric | 7/9 | 3/9 | 1/300 |

The matched Sprint 6 comparison uses 4–16 h, at least 0.75 discovery cycles, 16 frequency steps per inverse time span and 48 trial phases. The asymmetric bank contains a six-harmonic fit to the separate OGLE I-band RRab 12010 light curve converted to relative flux and a mildly skewed analytic waveform. Select shape, frequency and phase on discovery visits. Allow phase refitting only across gaps over 24 h, with a 30-minute block sign null that repeats the phase scan. Require train and test S/N of at least 5 and 4.5 with both trend ΔBIC values above 10, and p < 0.01 for free phase.

Both Sprint 6 methods recovered 11717 and 12360. The sine fit also recovered 11285 and the asymmetric fit recovered 12498. The narrower search and denser grid changed together relative to Sprint 5. Only the within-Sprint 6 comparison isolates waveform choice. Neither method recovered a period for either new lead. All quiet alerts refer to the same prior lead, WFI04-58529. Its physical status remains unresolved, so 1/300 measures the alert fraction.

## Reproduction and integrity

Run `bash scripts/run_roman_lmc_sprint6.sh` with the existing Sprint 3–5 caches and local inputs. Both stages use network-disabled, read-only Docker with image `sha256:9665fba5e966ddf97c20b23ab5e60f09f3c680f648aabf1b05d49bc8ec462d0c`, 1.5 CPUs, 2 GiB including swap, single-threaded numerical libraries and seed 20261213. Staging stays in project tmp.

The final archive is `outputs/roman-verification/20261218T111021Z-sprint6/`. Use `variability.json`, `catalogs.json`, `leakage.json`, `timing.csv` and `rr.csv` for details. All 14 manifest entries verified. SQLite integrity returned ok, with no foreign key violations. Both runs succeeded and all nine events carry the final batch ID. The SHA-256 of SHA256SUMS is `e482043c13493c3b9ab6492305242841204ea960c2202aa6067725dd3b065d3c`.

The earlier exploratory run used both windows to identify additional peaks. Only the final discovery-only scene selection is reported here. An intervening replay stopped on an in-container input checksum mismatch. The disk original matched and the final replay verified both follow-up archives in Docker after separate staging.
