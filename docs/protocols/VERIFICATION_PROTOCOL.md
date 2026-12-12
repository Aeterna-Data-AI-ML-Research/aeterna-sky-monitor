# Roman Time-Domain Discovery Verification Protocol (v2026.1)

**Every verification run must write `gate_receipt.json` and validate the saved file against [gate_schema.json](gate_schema.json) before generating any summary, table or Markdown report.** Invalid or missing evidence blocks reporting. This applies to rejected candidates, partial runs and successful runs alike.

## Purpose and rules

Use stages 0–7 for candidate variables and transient or anomalous sources found in Roman Wide Field Instrument data by periodograms, other classical searches or machine learning. Record one receipt per candidate and run. The periodic gates below require an actual period. For an isolated event, document unavailable tests and retain an exploratory classification pending a preregistered event-specific protocol. Never invent a period, uncertainty, catalog non-match or detection to fill a field.

1. **Trace every measurement.** Derive reported numbers from SHA-256-verified artifacts linked to an append-only SQLite event history. Preserve failed attempts. Generate prose findings and tables deterministically from the validated receipt. Do not transcribe measurements into a report by hand or with an LLM.
2. **Freeze before inspection.** Lock selection rules, comparison stars, visit splits, trial counts, thresholds, key filters, SED model and any third-epoch predictions before examining withheld pixels. Preserve earlier commitments, including `941be4a`. This revision applies prospectively. Retrospective checks cannot rewrite an earlier gate or turn reused visits into a new holdout.
3. **Stop on a hard failure.** A failed preflight stops all pixel work. A hard failure in Stage 1, 2, 3 or 6 ends the scientific evaluation immediately. Preserve the cause and evidence, mark subsequent science stages `SKIPPED`, and issue a Tier 4 receipt. A failed archive or schema check is an execution error. Record it in SQLite, exit nonzero and generate no summary.
4. **Keep uncertainty visible.** `PASS` requires completed tests. Use `WARN` for unresolved results with measurements, `UNAVAILABLE` for absent evidence and `SKIPPED` only after a stop. Record the reason. Numerical nulls indicate missing information. Zero means measured zero. Separate detector pixels (px), milliarcseconds (mas), hours, fractional percent and percentage points (pp).
5. **Require review.** Local preregistration commits are permitted. A push, public release or external submission needs explicit human approval. The receipt records eligibility only. No tier triggers publication.

## Stage 0 — Provenance, integrity and freeze lock

Complete 0.1–0.4 before opening held-out science pixels. Repeat 0.5 when closing the run.

- [ ] **0.1 Archive identity.** Record each Level 2 `*_cal.asdf` product, exact URI, processing version, archive identity and available STScI ETag and checksum. Verify supplied checksums, calculate local SHA-256 and retain retrieval receipts. An ETag alone cannot attest SHA-256. For a partial read, record the exact byte ranges or pixel bounds and hash the extract. Never claim whole-file verification from an extract.
- [ ] **0.2 SQLite registration.** Freeze candidate ID, ICRS RA and declination in degrees, coordinate epoch in years, extraction settings, RNG seeds and comparison-star selection using only reference brightness, isolation and crowding. Record discovery and holdout exposure IDs. Freeze any future-epoch test and preserve its Git commit and file SHA-256.
- [ ] **0.3 Independence.** Require disjoint discovery and holdout lists and zero repeated exposure IDs within or across lists. Keep IDs as strings with leading zeros. Count interleaved follow-up visits in their actual epoch.
- [ ] **0.4 Reproducibility.** Pin Docker image and pipeline revisions. Keep acquisition separate from offline inference. Use read-only inputs, `--network none`, 1.5 CPUs, 2 GiB RAM including swap, one numerical thread and workspace staging under `tmp/`. Log limits, sampled peak memory and seeds.
- [ ] **0.5 Integrity.** Verify `SHA256SUMS` and require `PRAGMA integrity_check` to return `ok` and `PRAGMA foreign_key_check` to return no rows. Checkpoint SQLite before hashing its snapshot. Hash every delivered artifact except the manifest itself.

## Stage 1 — Clock precision and instrumental hygiene

- [ ] **1.1 Barycentric clock.** Compute BJD_TDB at the exposure midpoint using spacecraft ephemerides. Record observed versus predicted states and the converted and total counts. Require 100% coverage.
- [ ] **1.2 Pixel support.** Check detector boundaries, target and neighbor core sampling, saturation, cosmic-ray jumps and per-pixel DQ. Use a fixed valid-pixel rule.
- [ ] **1.3 Regression check.** Compare target and comparison-star residual scatter against the raw aperture on matched visits. Discard PSF, gain or detrending corrections that increase scatter. Do not advance with a degraded extraction.
- [ ] **1.4 Detector history.** Check prior saturation and persistence at the actual detector coordinates. Test residuals against fractional x and y position, dither step, roll and frame gain. Require zero significant shared peaks in blind-selected comparisons at P, 2P and cadence harmonics under the frozen significance rule.
- [ ] **1.5 Sampling aliases.** Compute the actual spectral window. Check pointing, slews, sampling and dither frequencies. A demonstrated instrumental origin is a hard failure. Missing history remains unresolved.

## Stage 2 — Out-of-sample persistence

- [ ] **2.1 Split windows.** Compare chronological halves of discovery and confirmation observations. Record amplitude and period agreement with uncertainties.
- [ ] **2.2 Holdout.** Test the frozen period and phase on disjoint exposures, using an independent detector when available. No retuning. Distinguish insufficient coverage from a measured failure to repeat.
- [ ] **2.3 Detector agreement.** Report usable exposures, period ± SE in hours, semiamplitude ± SE in percent, residual scatter and amplitude S/N per detector. Report differences divided by their combined errors, accounting for shared data when appropriate.
- [ ] **2.4 Empirical null.** Use at least 8,192 locked sign-flip or circular block-bootstrap realizations preserving the sampling and relevant correlations. Record draws, exceedances and trials. Use (exceedances + 1)/(draws + 1). For blind or ML searches correct for stars × independent frequencies, cap at one and retain the prespecified acceptance rule.
- [ ] **2.5 Complexity.** A second mode, additional harmonics or a time-dependent waveform must improve withheld RMS over the simpler model. Reject the extension on ties or degradation regardless of full-data BIC. Record each RMS in pp.

## Stage 3 — Spatial localization and blends

- [ ] **3.1 Apertures.** Compare amplitudes and centering over the frozen radius sweep, typically 2.5, 3.0 and 3.5 px.
- [ ] **3.2 Variable centroids.** Fit phased cosine and sine difference images per detector. Measure variable minus static centroid in native detector axes. Retain Δx, Δy, σx, σy, xy covariance, radius, radial SE, sky position angle and the bright-neighbor directions. Use the two tests below.
- [ ] **3.3 Bias and stability.** Inject known variations at the target, recover through the same masks and bound algorithmic centroid bias. Refit after deleting single visits, contiguous blocks, randomized 10% subsets, jump-flagged pixels or visits, repeated detector positions and extreme subpixel phases. Record sensitivity to roll, jitter and high DQ counts.
- [ ] **3.4 Cross-detector tie.** Tie variable centroids directly with isolated field stars. Exclude the target and bright neighbors from the affine fit. Express A mapped into B minus B in B's detector frame. Propagate both centroid covariances and registration uncertainty. Rotate the target-to-neighbor vectors into that same frame. Record held-out registration residuals, sensitivity to omitted references and any estimator disagreement. **Apply the same two tests** to the direct tie. Missing support or conflicting methods require review.
- [ ] **3.5 Blends and masks.** Compare target and neighbor waveform support against a constant. Inject a 10% variation into each bright neighbor. Record induced target semiamplitude in pp and compare with the frozen leakage tolerance relative to the observed signal. For a shift or S/N loss under the strict mask, check cycle-count aliases and run injection recovery under that exact mask. Record remaining ambiguities.

### Statistical rule for 3.2 and 3.4

**Radius is descriptive.** Neither a radius above 0.10 or 0.15 px nor its ratio to a radial error can reject a source by itself. This matters particularly for σr of 0.08–0.10 px. Missing or invalid uncertainties cannot count as a pass.

1. **Two-axis consistency with zero.** Compute $\chi^2_{2D}=(\Delta x/\sigma_x)^2+(\Delta y/\sigma_y)^2$ and $p=\exp(-\chi^2_{2D}/2)$ for two degrees of freedom. Flag only when **p < 0.0027**. This specified test uses diagonal Gaussian errors. Retain the full covariance and document substantial correlation or non-Gaussian tails as a limitation. An isolated flag requires review.
2. **Signed projection toward each bright neighbor.** Let $u$ be the unit vector from target to neighbor. Compute $\Delta r_\parallel=u^T\Delta$, $\sigma_\parallel=\sqrt{u^TCu}$ and $z=\Delta r_\parallel/\sigma_\parallel$. Use covariance $C$ in px², with zero off-diagonal only under an explicit independence assumption. A neighbor flag requires **both** $\Delta r_\parallel>0.15$ px **and** $z>2$. Equality and displacement away from the neighbor do not trigger this veto. Test every preselected neighbor individually.

Store both flags independently. A significant directed displacement or stronger waveform on a neighbor is a Stage 3 hard failure. A 2D flag alone is a warning. Clearing both flags establishes consistency at the available precision. It cannot establish identity without the bias, blend and stability checks. At zero offset, store a null radial SE if the linearized direction is undefined.


## Stage 4 — Correlated noise, aliases and waveform

- [ ] **4.1 Joint timing.** Fit a common periodic signal on BJD_TDB with detector-specific correlated noise, such as Matérn-3/2 or SHO plus white jitter. Preserve priors and the likelihood. White-noise BIC alone cannot establish the period.
- [ ] **4.2 GP degeneracy.** Record σ_GP and σ_white in pp and ρ_GP in hours by detector, with posterior intervals in the archived evidence. Flag concentration near P within a factor of two. Compare alias weights again while excluding that interval. Report a broad prior-sensitive timescale separately.
- [ ] **4.3 Alias comb.** Enumerate competing cycle counts at $\Delta f=k/\Delta T_{\rm eff}$ for both primary and strict masks. Normalize each set of weights separately. Label these conditional alias probabilities. They do not measure discovery probability.
- [ ] **4.4 Phase transfer.** Propagate $\sigma_\phi=N_{\rm cyc}\sigma_P/P$ in cycles together with phase and timing uncertainty. Account for covariance and phase wrapping. Agreement within wide errors alone cannot prove coherence.
- [ ] **4.5 Binary symmetry.** Compare P and 2P, odd-minus-even minima with uncertainty in pp, and odd-harmonic support. Equal-depth eclipses and ellipsoidal modulation remain possible unless excluded independently.

## Stage 5 — Multiband photometry and astrophysics

- [ ] **5.1 Forced positions and exposure ceiling.** Lock relative positions from the highest-S/N stack. Fit all scene fluxes jointly over native dithers within each filter using an oversampled STPSF or empirical effective PSF. Solve the global shift, rotation and sky per exposure. Record any fallback anchors. Apply the count rule below before spending compute on color refinement.
- [ ] **5.2 Error budget.** Separate photon and sky variance, neighbor covariance, PSF systematics and phase uncertainty. Include residual, calibration, registration and dither scatter when supported. Document covariance and distinguish a combined formal ERR estimate from pure photon noise.
- [ ] **5.3 Non-simultaneous colors.** Phase-correct measurements to a common ephemeris or include the phase error. A sinusoid with semiamplitude A in magnitudes and uniform unknown phase gives approximately $A/\sqrt{2}$ mag RMS. Convert flux amplitudes before applying this approximation.
- [ ] **5.4 Counterparts.** Exclude blended Gaia, VMC and ground-based magnitudes from the target SED. Record separations and reasons.
- [ ] **5.5 Physical bounds.** Evaluate absolute magnitude, distance modulus, extinction, filter transformations and applicable Wesenheit indices such as $W_I$. State assumptions about LMC membership and binary density. Record excluded and viable classes with evidence.
- [ ] **5.6 High-resolution overlap.** Archive footprint-query results for HST ACS/WFC3 and JWST at the candidate position. A failed query is unavailable evidence.

### Exposure-count ceiling and stopping rule

Freeze `key_color_filters` before measuring the target. Store `n_exposures_per_filter` as the number of distinct **usable target exposures** per attempted filter after masking. Keep zero counts and non-detections. Multiple reference stars, repeated reductions or pixels in one exposure do not create extra target exposures.

| Condition | Required behavior |
| --- | --- |
| Any key band has exactly one usable exposure | Set `exposure_count_ceiling=true` and `evaluation_mode=FULL_SED`. Waive the <0.10 mag single-pair expectation. Evaluate the complete detected SED once and stop color refinement. |
| Any key band has zero usable exposures | Record the coverage gap and warn. A singleton in another key band still triggers the SED rule. |
| All key bands have repeat coverage | Set `exposure_count_ceiling=false` and `evaluation_mode=STANDARD`. Apply the preregistered repeatability and color checks. A singleton in a non-key band alone does not trigger the ceiling. |

The automatic SED check uses one frozen model shape in AB magnitudes. Let $d_i=m_i-m_{i,\rm model}$ and $w_i=1/\sigma_i^2$ for **every detected filter**. Fit only a shared offset $a=\sum_i w_i d_i/\sum_i w_i$. Record $\chi^2=\sum_i w_i(d_i-a)^2$, degrees of freedom $N_{\rm det}-1$, filter list, offset and model ID. This diagonal-error calculation assumes independent total errors. Disclose shared calibration and phase terms. If material correlations invalidate this approximation, flag the result for a covariance-aware review. A good fit alone cannot confirm a subtype.

Use the frozen model's `max_chi2` for the available filter set. Missing model coverage, fewer than two detected bands or poor fit gives a warning and a clean stop to color work. Keep the fit null if unmeasurable. Never optimize a template on the holdout, silently discard a detected band or retry to hit a pairwise error threshold. Continue to the novelty audit unless an earlier hard veto applies.

## Stage 6 — Catalog novelty

- [ ] **6.1 Catalog coverage.** Check SIMBAD, VizieR, Gaia DR3 including variability and proper-motion propagation to the observing epoch, OGLE-III and IV, VMC, EROS-2, MACHO, ASAS-SN and AAVSO VSX. Record query version, footprint, completion and receipt hash. A cache boundary, failed query or incomplete footprint cannot establish a non-match.
- [ ] **6.2 Two cones.** Use an association radius ≤2.0 arcsec and a 5.0 arcsec context radius. Archive `catalogs.csv` with every catalog, response status, nearest source, native WFI pixels and angular separation. Keep astrometric counterparts separate from known variables.
- [ ] **6.3 Period check.** Compare context variables at P, 2P and plausible cadence aliases within the inverse-baseline frequency window. A confirmed known-variable association blocks a novelty claim. A context-only period coincidence requires review of localization and blending.

## Stage 7 — Decision and preregistration

| Tier | Criteria | Action |
| --- | --- | --- |
| 1 · Confirmed discovery | Stages 0–6 all pass, including both DIA tests, independent repeat, correlated-noise timing, physical consistency and a complete novelty audit. | Eligible for human review. Disclose alias and subtype uncertainty. Obtain approval before Zenodo, VizieR or journal release. |
| 2 · Priority hold | Provenance, hygiene, persistence and novelty pass. One or two issues remain unresolved in Stages 3–5 without a hard failure. | Freeze competing periods, BJD_TDB phases, thresholds and pass/fail rules in a checksummed local commit before another epoch. Supply both Git and file hashes. Defer publication. |
| 3 · Exploratory | Evidence or prerequisites remain incomplete, including a missing preregistration for a potential hold. | Retain internally. Resolve missing evidence before promotion. |
| 4 · Withheld or rejected | Hard failure in Stage 1, 2, 3 or 6. | Preserve the precise cause, evidence and skipped stages. Prevent rediscovery of the same rejected hypothesis without new evidence. |

## Run and validate

Use the [verification runner](../../scripts/run_roman_verification.sh) as the sole summary path for v2026.1. The [finalizer](../../src/roman_verification.py) consumes sealed science-stage results. It does not acquire data, perform the original search, query catalogs or certify historical reports. Science producers must implement the tests above and stop on a hard veto. Record unresolved scientific judgments in the input status. The finalizer independently applies the numeric safeguards and cannot promote a warning to a pass.

### Input contract

1. Prepare a sealed directory with `run.json`, a checkpointed `progress.sqlite3` using the [project event schema](../../src/progress.py), one JSON file per reached Stage 0–6 and `SHA256SUMS`. Use two spaces between each lowercase SHA-256 and relative filename. Include the plan, ledger and stage artifacts. Preserve the raw evidence and their source manifests with the science run.
2. In `run.json` put `candidate_id`, `icrs_coords` with `ra_deg`, `dec_deg`, `epoch_year`, and a frozen `key_color_filters` list. When applicable add `preregistration_commit_sha`, `preregistration_file_sha256` and `sed_template` containing `model_id`, an `ab_mag` map from filter to predicted AB magnitude, and `max_chi2`. Archive the template provenance with the frozen plan.
3. Name each file for its exact schema property, such as `stage_3_localization.json`. Supply the corresponding measured fields, `status` and integer `sqlite_run_id`. Add `reason` to every non-pass. The writer constructs `evidence`. The referenced SQLite run must have completed successfully and contain a successful event named for that stage with the artifact's SHA-256 in `details.sha256`. An executed test that rejects the science hypothesis still has a successful measurement event.
4. Stage 0 supplies `discovery_visit_ids` and `holdout_visit_ids` to derive disjointness and duplicates. Stage 1 derives `improved_or_equal`. Stage 2 exposure counts must match the frozen lists. For unavailable stages supply status, reason and run ID without dummy measurements. Do not supply later files after a hard stop.
5. In Stage 3 supply signed components, positive component SEs, optional xy covariance and `neighbor_projections` containing `neighbor_id` and target-to-neighbor `dx_px`, `dy_px` per neighbor. An empty array means no bright neighbor after complete screening. Additional fields include detector ID, bias and stability, or the two detector IDs and reference count for a direct tie. The writer derives radii, χ², p, projections, flags and vetoes. Never pass in a radial rejection. Document insufficient data as unavailable.
6. Stage 5 supplies counts and exactly one measurement per attempted filter, with total and component errors for every detection. The writer derives the key-filter list from the plan, the ceiling, mode and fit. Stage 7 and any skipped records are generated automatically. See the [synthetic tests](../../tests/test_roman_verification.py) for the full producer contract.

### Commands

Run from the repository root. Build once and rebuild after changing the validator or schema. Use a fresh run ID for each attempt.

```bash
bash scripts/run_roman_verification.sh build
bash scripts/run_roman_verification.sh test
bash scripts/run_roman_verification.sh "$SEALED_INPUT" "$NEW_RUN_ID"
```

The runner pins its local image by digest and mounts evidence read-only. It stages SQLite and the receipt in container memory, then exports to `tmp/roman-verification/<run-id>/`. The writer checks evidence, computes the decision, atomically writes `gate_receipt.json`, reopens the saved JSON and runs Draft 2020-12 validation. Only then may it generate `summary.md` from that object. The output ledger records input and schema hashes, validation and report order. Delivery requires a verified output manifest and a successful ledger entry. A rejected science candidate may have a valid receipt. A malformed receipt is diagnostic only and cannot produce a summary.
