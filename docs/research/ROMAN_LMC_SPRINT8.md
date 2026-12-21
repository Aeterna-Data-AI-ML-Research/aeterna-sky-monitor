# Sprint 8 · WFI09-2986 across November 9–30

**The brightness cycle repeats at about 4.2 hours. The cause remains open.** A 4.20 h waveform and an 8.40 h binary with nearly equal dips make very similar predictions. The signal is much larger than the corresponding component in seven comparison stars. This is an exploratory timing analysis, without a new verification receipt or a claim of novelty.

Run `20261218T143046Z-sprint8` is under `outputs/roman-verification/`. The source and launcher are [roman_lmc_sprint8.py](../../src/roman_lmc_sprint8.py) and [run_roman_lmc_sprint8.sh](../../scripts/run_roman_lmc_sprint8.sh).

## Timing evidence

The 438 M visits yielded 208 discovery, 194 holdout and 13 buffer measurements. The remaining 23 were unusable. The 402 discovery and holdout measurements and 46 earlier Q F146 measurements form the joint fit. The seven other Q bands supplied 302 measurements over 23.53 hours. There is a long gap between Q on November 9–10 and M on November 29–30.

The original long-period search found an 8.402 h joint waveform dominated by its second harmonic (21.31 pp versus 0.81 pp at the fundamental). A post-hoc scan therefore tested 3–6 h waveforms and 6–12 h binaries. The following table reports residual RMS in percentage points of relative flux. The two prediction columns use different fits. M holdout uses discovery alone. The seven-filter prediction uses all eligible F146 windows. Neither prediction tunes the phase on the displayed test data.

| Model | Discovery period (h) | M holdout RMS | Joint F146 period (h) | Joint fit RMS | Other seven bands RMS |
|---|---:|---:|---:|---:|---:|
| Constant | — | 15.12 | — | — | 14.28 |
| Linear trend | — | 14.40 | — | — | — |
| Longer two-harmonic wave | 8.307 | 5.03 | 8.402 | 4.31 | 11.38 |
| Longer binary | 16.760 | 12.62 | 16.660 | 8.93 | 14.86 |
| Single sinusoid | 4.197 | 4.14 | 4.202 | 4.33 | 11.72 |
| Shorter two-harmonic wave | 4.206 | 2.62 | 4.200 | 2.74 | 10.59 |
| Shorter binary | 8.384 | 2.60 | 8.400 | 2.69 | 10.51 |

The two shorter templates improved all 16 occupied half-hour holdout blocks. Their discovery-only fits did **not** predict the early data consistently. On November 9 the two-harmonic and binary RMS were 9.49 and 21.62 pp against a constant 14.87 pp. On November 10 they were 11.59 and 3.64 pp against 6.47 pp. The late data alone do not establish a unique cycle count across the gap. Alternative joint waveform fits near 4.164 and 4.237 h had RMS of 3.00 and 3.02 pp, and their predictions on the other seven filters were close to the leading solution. The 4.2-hour scale is better supported than any precise ephemeris.

A separate 3–120 h waveform scan on the seven new filters alone, with a separate offset per band, found 4.223 h. Omitting each band in turn gave 4.189–4.223 h. Both leading F146 models improved the RMS in all seven filters. These checks reuse observations inspected during exploration. The leave-one-filter range describes sensitivity to the choice of filters. At the joint waveform frequency the M fundamental semiamplitude was 20.98 pp for 2986 and 0.07–0.42 pp in leave-one-out comparison stars. This argues against a shared gain fluctuation.

The joint binary depths were 43.74 and 44.45 pp of normalized flux. In the separate longer Fourier fit the signed contrast at consecutive minima of the dominant harmonic was +0.37 pp, with conditional cluster errors of 1.84 pp (30 min) and 2.23 pp (60 min). The cluster estimate holds frequency and phase fixed and does not account for model selection. There is no persuasive alternating-depth detection. An equal-depth binary remains possible. More observations at the phases where the alternatives diverge or radial velocities would help separate them.

## Eight-band measurements

All 343 new cutouts plus 49 cached F146 cutouts were available. Of 392 attempts, 348 passed measurement cuts. Each band had just two or three isolated growth standards, below the four-star minimum. All values below use the same **finite 3 px aperture**. No correction to total flux was applied. The visit column gives half the 16th–84th percentile range in magnitudes.

| Filter | Usable / 49 | Median AB mag | Approx. error (mag) | Visit spread (mag) |
|---|---:|---:|---:|---:|
| F062 | 42 | 22.49 | 0.11 | 0.12 |
| F087 | 46 | 22.36 | 0.11 | 0.06 |
| F106 | 46 | 22.36 | 0.11 | 0.06 |
| F129 | 43 | 22.94 | 0.11 | 0.09 |
| F146 | 46 | 22.99 | 0.11 | 0.17 |
| F158 | 38 | 22.77 | 0.11 | 0.08 |
| F184 | 41 | 23.18 | 0.11 | 0.19 |
| F213 | 46 | 23.94 | 0.14 | 0.26 |

| Color (AB mag) | All measurements | First sweep | Second sweep |
|---|---:|---:|---:|
| F062 − F087 | +0.13 ± 0.16 | +0.13 | +0.17 |
| F062 − F158 | −0.28 ± 0.15 | −0.26 | −0.23 |
| F062 − F184 | −0.69 ± 0.16 | −0.80 | −0.41 |
| F106 − F213 | −1.58 ± 0.18 | −1.61 | −1.46 |

Flux generally declines toward longer wavelengths. A sensitivity test dividing each flux by the predicted relative waveform, assuming the same fractional amplitude in every band, shifts F106 − F213 to about −1.24 mag with either model. That example shows how time sampling affects colors. The phase adjustments in `phase_sensitivity.csv` are conditional estimates only. F213 has particularly large scatter. Avoid interpreting these measurements as a simultaneous, extinction-corrected spectrum or a stellar subtype.

## What was tested

* **Source identity.** WFI09 fresh field, source 2986, ICRS (80.19952655394724°, −69.1455055942107°). WFI09 names the discovery field. The Q visits use the covering detectors listed in `photometry.csv`. [Sprint 7](ROMAN_LMC_SPRINT7.md) supplies the sealed F146 data and catalog context. No change to the verification tier or production gates.
* **Acquisition.** The Dataset Q visit list and nominal footprints yielded 51 positions per additional filter. The WCS check required at least 45 native pixels of margin before requesting an 81 × 81 cutout. Retained native science, ERR and DQ extracts and headers are hashed locally. ETags check range consistency. Whole remote files were never hashed. The new extracts are in `native_Q.tar`, with member digests in `headers.json` and the seven filter receipts.
* **Photometry.** Register to at least three field stars. Use fractional 3 px and 4 px apertures, a tilted sky plane with known neighbors masked in the sky annulus, clean cores and at most 10% lost aperture area. Divide by the median relative gain of comparison stars within each filter. Apply the header photometric conversion and pixel area to obtain µJy, then AB magnitudes using 3631 Jy. Growth corrections use per-star median ratios to a 6 px aperture for stars with nearest neighbor beyond 7.2 px and at least three accepted measurements. Four stars are required. The 6 px scale is finite and does not remove all contaminating light.
* **Errors.** The magnitude error budget combines approximate propagated formal noise for the median, header calibration uncertainty, the 3 versus 4 px difference and the existing 7% systematic floor in quadrature. Color errors assume independent filter errors. These are approximate measurement uncertainties. They exclude phase changes, remaining blends, extinction and correlated calibration errors. The 16th–84th percentile half-width in `bands.csv` separately describes visit variation. Each filter has two observing sequences separated by more than two hours. The first F087 sequence crosses midnight UTC. Pass-specific colors compare the two filter sweeps and are still non-simultaneous.
* **Timing.** Re-extract 438 cached Dataset M F146 stamps with the existing two empirical PSFs and local reference stars. Calibrate the ensemble using discovery visits only. Keep the original discovery and holdout visit IDs, leaving the buffer and excluded visits out. Compare with the previously segmented reduction to test sensitivity to brightness normalization. Times use visit UTC relative to the first M visit, without a barycentric correction.
* **Models.** Search 6–120 h for a fundamental plus second harmonic with fractional excursions bounded by ±1 on a 256-point phase grid. Test 12–240 h binary orbits with two half-cycle-separated Gaussian dips, independently bounded depths of 0–1, shared phase width σ of 0.02, 0.04, 0.08 or 0.12, and centers spaced by 1/128 in phase. The circular-orbit templates do not cover every binary geometry. Frequency spacing is at most 1/32 and 1/96 of inverse time span, respectively. Retain up to ten fits separated by at least one inverse time span. These grid periods have no implied precision or posterior probability.
* **Validation.** Rank by unweighted squared residuals. Remove a constant from both observed and predicted flux per window (per segment for the sensitivity reduction). The discovery fit holds phase, frequency, amplitude and shape fixed for prediction. The late fit uses both M arms to predict the earlier Q observations. The joint fit uses all eligible F146 windows and is descriptive only. A separate diagnostic compares the same fractional waveform with the other seven filters using one offset per filter. Intrinsic amplitudes may vary with wavelength. Compare each prediction against constant flux and inspect the 30-minute blocks. Correlated exposures and the long gap preclude interpreting small differences in RMS as significance. These are previously examined data, so the split tests assess repeatability rather than providing a new blind validation.

## Reproduction

Run `bash scripts/run_roman_lmc_sprint8.sh replay` from the repository root. This replays from the cached acquisition and writes a separate scratch archive without touching the original. The optional `acquire` mode repeats the coverage check and public range requests into a new batch. Both require the cached Sprint 6 headers and Sprint 7 source, scene and sealed result archives. Docker uses the pinned Roman image, 1.5 CPUs, a 2 GiB memory and memory-plus-swap ceiling, a single numerical thread and a read-only root. Network access is confined to header and pixel acquisition.

`models.csv` contains RMS values in percentage points. `timing.json` holds parameters, alternative frequencies, block counts and prediction diagnostics. `predictions.csv` contains centered fractional fluxes for the common-scale fits. `M_native.csv` retains all 438 attempts. Arm 0 is discovery, 1 is holdout, −1 is buffer and −2 is outside the prior usable selection. `photometry.csv` lists the eight-filter measurements with blank unavailable fields. Per-visit errors are formal only. `sequences.csv` reports changes from the first five to the last five visits within a sequence.

The follow-up products are `harmonic.json`, `short_aliases.csv`, `M_comparisons.csv`, `Q_only.csv` and `phase_sensitivity.csv`. The 14 SQLite stages succeeded with 388 logged events. Database integrity and foreign keys passed. All 42 SHA-256 entries verified. The manifest digest is `7bda33ac70ee7ab27f4088ca0807b8c7c9dfb679b22c853ac01321a616befdf5`.
