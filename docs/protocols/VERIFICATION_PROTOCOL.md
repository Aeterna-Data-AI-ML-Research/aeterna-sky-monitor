# Roman Time-Domain and Crowded-Field Discovery Verification Protocol (v2026.2.2)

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
- [ ] **1.4 Detector history.** Check prior saturation and persistence at the actual detector coordinates. Count expected and verified fixed-pixel predecessor checks over 30 minutes, including at block starts. Require ≥95% coverage and zero observed saturation or persistence in predecessor checks and on the target. Rerun each held-out phase test with a verified immediate predecessor and a clean history. Under v2026.2.2 each clean holdout must pass the same block test, shift semiamplitude by at most 5% relative or less than one paired-difference standard error, and move every conditional GP alias weight by at most 2 percentage points. Report the visit counts, amplitude differences and normalized weights by cohort. Missing alias weights leave this sensitivity check open. Archived v2026.2.1 receipts retain the original 90% semiamplitude-retention rule.
- [ ] **1.5 Sampling aliases.** Compute the actual spectral window. Check pointing, slews, sampling and dither frequencies. A demonstrated instrumental origin is a hard failure. Below-floor predecessor coverage or inconclusive clean-history sensitivity requires review.
- [ ] **1.6 Out-of-window pointing and roll.** Train first-order fractional x and y pixel harmonics outside each chronological test window with a 30-minute buffer on both sides. Freeze the fit before application. Check amplitude stability and residual RMS, and record roll angles (`PA_V3`), dither steps and frame gain. Require zero significant shared peaks in blind-selected comparisons at P, 2P and cadence harmonics under the frozen significance rule.

## Stage 2 — Out-of-sample persistence

- [ ] **2.1 Split windows.** Compare chronological halves of discovery and confirmation observations. Record amplitude and period agreement with uncertainties.
- [ ] **2.2 Holdout.** Test the frozen period and phase on disjoint exposures, using an independent detector when available. No retuning. Distinguish insufficient coverage from a measured failure to repeat.
- [ ] **2.3 Detector agreement.** Report usable exposures, period ± SE in hours, semiamplitude ± SE in percent, residual scatter and amplitude S/N per detector. Report differences divided by their combined errors, accounting for shared data when appropriate.
- [ ] **2.4 Empirical null.** Freeze block width and holdout before extraction. Use a contiguous chronological control split, normally the first 60% and last 40%, or separate epochs. Record occupied and nonzero-contribution blocks. For up to 14 occupied blocks enumerate all sign patterns and use exceedances divided by the number of patterns. For longer series under v2026.2.2 use at least 16,384 seeded Monte Carlo draws and the plus-one correction. Apply the frozen trials correction and use a strict p-value cutoff. The best possible adjusted p-value at (B) active blocks is (min(1, M/2^B)) for (M) hypotheses. At a cutoff of 0.01, require at least seven active blocks for one mode or eight for two. An unattainable cutoff yields `UNDERPOWERED`. Keep the signed scale and RMS evidence, even when the null test is underpowered. Preserve dependence within blocks. If the fitted noise timescale supports a different width, freeze it on separate data and report it as a distinct analysis.
- [ ] **2.5 Complexity.** A second mode, additional harmonics or a time-dependent waveform must improve withheld RMS over the simpler model. Reject the extension on ties or degradation regardless of full-data BIC. Record each RMS in pp.
- [ ] **2.6 Controls.** Run known variables and 5–10 stable reference candidates through the same receipt path. Include references 2–3 arcseconds from cataloged bright giants where available. Choose controls using prior reference data and geometry. Report known-variable recovery, the novelty veto, raw timing alerts, Tier 1 promotions, and the number of controls with enough power. For a source with no repeatable phase, measure centroid response using injected variability. Report the injected template and the empirical scatter. A zero count in a small cohort leaves substantial uncertainty in the false-alert rate.

## Stage 3 — Spatial localization and blends

- [ ] **3.1 Apertures.** Compare amplitudes and centering over the frozen radius sweep, typically 2.5, 3.0 and 3.5 px.
- [ ] **3.2 Variable centroids.** Fit phased cosine and sine difference images per detector. Measure variable minus static centroid in native detector axes. Retain Δx, Δy, σx, σy, xy covariance, radius, radial SE, sky position angle and the bright-neighbor directions. Use the two tests below.
- [ ] **3.3 Bias and stability.** Inject known variations at the target, recover through the same masks and bound algorithmic centroid bias. Refit after deleting single visits, contiguous blocks, randomized 10% subsets, jump-flagged pixels or visits, repeated detector positions and extreme subpixel phases. Record sensitivity to roll, jitter and high DQ counts.
- [ ] **3.4 Cross-detector tie.** Tie variable centroids directly with isolated field stars. Exclude the target and bright neighbors from the affine fit. Express A mapped into B minus B in B's detector frame. Propagate both centroid covariances and registration uncertainty. Rotate the target-to-neighbor vectors into that same frame. Record held-out registration residuals, sensitivity to omitted references and any estimator disagreement. **Apply the same two tests** to the direct tie. Missing support or conflicting methods require review.
- [ ] **3.5 Blends and masks.** Compare target and neighbor waveform support against a constant. Measure the transfer coefficient using a native-pixel PSF perturbation through the target extraction. A 10% synthetic swing can serve as the transfer experiment. For each screened bright neighbor and retained alias, multiply the coefficient by the measured 95% upper limit on that neighbor's semiamplitude at the trial period. Require the resulting bound to be strictly below 10% of the target semiamplitude. Report all terms in the receipt. Use unflagged unsaturated wings and carry PSF-model sensitivity for saturated neighbors. Missing or unstable flux scales leave the bound unresolved. For a shift or S/N loss under the strict mask, check cycle-count aliases and run injection recovery under that exact mask.
- [ ] **3.6 Crowded-scene morphology and empirical errors.** If a point-source, blend, or extended model comparison informs the decision, apply the rules below.

### Statistical rule for 3.2 and 3.4

**Use two routes to establish localization.** A measured offset ≤0.15 px clears the radius check. Larger offsets can clear the 2D consistency check below. Both routes require measured uncertainties, zero significant directed shifts and the bias, blend and stability checks. Missing or invalid uncertainties cannot count as a pass.

1. **Two-axis consistency with zero.** Compute $\chi^2_{2D}=(\Delta x/\sigma_x)^2+(\Delta y/\sigma_y)^2$ and $p=\exp(-\chi^2_{2D}/2)$ for two degrees of freedom. Flag only when **p < 0.0027**. This specified test uses diagonal Gaussian errors. Retain the full covariance and document substantial correlation or non-Gaussian tails as a limitation. An isolated flag requires review.
2. **Signed projection toward each bright neighbor.** Let $u$ be the unit vector from target to neighbor. Compute $\Delta r_\parallel=u^T\Delta$, $\sigma_\parallel=\sqrt{u^TCu}$ and $z=\Delta r_\parallel/\sigma_\parallel$. Use covariance $C$ in px², with zero off-diagonal only under an explicit independence assumption. A neighbor flag requires **both** $\Delta r_\parallel>0.15$ px **and** $z>2$. Equality and displacement away from the neighbor do not trigger this veto. Test every preselected neighbor individually.

Store both flags independently. A significant directed displacement or stronger waveform on a neighbor is a Stage 3 hard failure. A 2D flag above the radius threshold requires review. At zero offset, store a null radial SE if the linearized direction is undefined.

### Crowded-scene scaling and matched controls

Freeze the single-point baseline (Model A), two-point blend (B), and extended model (C). Fit the same masked pixels and the same nuisance scene within each comparison. Record the single-point χ², residual degrees of freedom and effective sample size $N_{\rm eff}$ separately for the full stamp and the five-pixel core. Freeze and document the $N_{\rm eff}$ convention. If pixel correlations are unmeasured, valid-pixel count is a diagnostic approximation.

For each alternative and region, compute $\Delta\chi^2=\chi^2_{\rm alt}-\chi^2_A$ and $\Delta\chi^2_{\rm eff}=\Delta\chi^2/\max(1,\chi^2_{\nu,A})$. Use $\Delta{\rm BIC}_{\rm eff}=\Delta\chi^2_{\rm eff}+\Delta k\ln N_{\rm eff}$ so the complexity penalty retains its original scale. Archive the raw and scaled statistics. The scaled BIC is a fit diagnostic. Its interpretation depends on the scene and the frozen effective sample size.

For empirical tail testing, compare held-out core improvements after scaling each target and control by its own single-point predictive baseline. Use **at least 25** brightness- and crowding-matched controls with the same masks, folds and model rules. Count ties against the candidate and use the add-one tail $(1+k)/(1+N)$, where $k$ is the number of controls at least as favorable as the candidate. An interpolated sample percentile cannot clear the $p<0.05$ gate. A 25-control sample can reach 3.85% only when every control ranks below the target.

An alternative also needs scaled BIC improvement in both regions, resolved geometry, and repeatability in same-filter holdouts, both cross-filter directions and an alternate ePSF fit. Competing supported alternatives or an underpowered control sample yield `INCONCLUSIVE_PSF_LIMITED`. A required test with missing or unresolved evidence blocks Stage 3 clearance. A morphology result cannot substitute for phased DIA or a companion leakage bound. Proceed to component SED fitting only after a stable point-source or blend verdict. The label `EXTENDED_NONSTELLAR` records the supported profile family and leaves physical identification to separate evidence.

The archived LMC1272-field-58 comparison illustrates the change. Using its stored 7,621 valid stamp pixels as $N_{\rm eff}$, the blend's raw ΔBIC of −1,923.88 becomes −31.16 at the single-point reduced χ² of 12.45. Its 13 controls fall below the new floor, and the archived cross-filter and alternate-ePSF tests are still inconclusive. This calculation is retrospective and carries no new receipt or tier promotion. [Sealed native-pixel report](../../outputs/roman-lmc-source-58-shape/20261213T132521Z/README.md)


## Stage 4 — Correlated noise, aliases and waveform

- [ ] **4.1 Joint timing.** Fit a common periodic signal on BJD_TDB with detector-specific correlated noise, such as Matérn-3/2 or SHO plus white jitter. Preserve priors and the likelihood. White-noise BIC alone cannot establish the period.
- [ ] **4.2 GP degeneracy.** Record σ_GP and σ_white in pp and ρ_GP in hours by detector, with posterior intervals in the archived evidence. Flag concentration near P within a factor of two. Compare alias weights again while excluding that interval. Report a broad prior-sensitive timescale separately.
- [ ] **4.3 Alias comb.** Enumerate competing cycle counts at $\Delta f=k/\Delta T_{\rm eff}$ across primary, strict-mask, clean-history and subpixel-corrected fits where available. Normalize each set of weights separately. Automatically report every alias with at least 10% conditional GP weight in any supplied solution. These weights describe the tested alias family and models.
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

Record `sed_slope_ab_per_um` as a slope and standard error. Use synthetic photometry or stated effective wavelengths, and report the weighting. Positive slope means fainter toward redder bands and a blue observed tilt. Negative slope means a red tilt. Record `best_template_delta_chi2` as cool-template χ² minus hot-template χ² after fitting the same normalization and applying the same reddening assumptions. Positive values favor the hot template among the tested shapes. Preserve the individual χ² values, degrees of freedom, passband and template receipts and any uncertainty assumptions. Use null when coverage is inadequate. A two-template preference cannot identify a subtype when the preferred template still fits poorly.

## Stage 6 — Catalog novelty

- [ ] **6.1 Catalog coverage.** Check SIMBAD, VizieR, Gaia DR3 including variability and proper-motion propagation to the observing epoch, OGLE-III and IV, VMC, EROS-2, MACHO, ASAS-SN and AAVSO VSX. Record query version, footprint, completion and receipt hash. A cache boundary, failed query or incomplete footprint cannot establish a non-match.
- [ ] **6.2 Two cones.** Use an association radius ≤2.0 arcsec and a 5.0 arcsec context radius. Archive `catalogs.csv` with every catalog, response status, nearest source, native WFI pixels and angular separation. Keep astrometric counterparts separate from known variables.
- [ ] **6.3 Period check.** Compare context variables at P, 2P and plausible cadence aliases within the inverse-baseline frequency window. A confirmed known-variable association blocks a novelty claim. A context-only period coincidence requires review of localization and blending.

## Stage 7 — Decision and preregistration

| Tier | Criteria | Action |
| --- | --- | --- |
| `TIER_1A_CONFIRMED_VARIABLE` | Stages 0, 1, 2, 3, 4 and 6 pass. Stage 5 is unresolved or gives a provisional subtype. | Eligible for human review as a confirmed variable with subtype provisional. Disclose all retained aliases. |
| `TIER_1B_CLASSIFIED_DISCOVERY` | Tier 1A core requirements and Stage 5 pass. | Eligible for human review as a classified discovery. Obtain approval before Zenodo, VizieR or journal release. |
| 2 · Priority hold | Provenance, hygiene, persistence and novelty pass. One or two issues remain unresolved in Stages 3–5 without a hard failure. | Freeze competing periods, BJD_TDB phases, thresholds and pass/fail rules in a checksummed local commit before another epoch. Supply both Git and file hashes. Defer publication. |
| 3 · Exploratory | Evidence or prerequisites remain incomplete, including a missing preregistration for a potential hold. | Retain internally. Resolve missing evidence before promotion. |
| 4 · Withheld or rejected | Hard failure in Stage 1, 2, 3 or 6. | Preserve the precise cause, evidence and skipped stages. Prevent rediscovery of the same rejected hypothesis without new evidence. |

## Run and validate

Use the [verification runner](../../scripts/run_roman_verification.sh) as the summary path for v2026.2. The [finalizer](../../src/roman_verification.py) consumes sealed science-stage results. It also accepts historical v2026.1 receipts. The [Roman archive replay runner](../../scripts/run_roman_verification_followup.sh) produces and validates candidate, known-variable and reference-star receipts from the existing workspace. It is a retrospective analysis of the named cohorts. Science producers must stop on a hard veto and record unresolved scientific judgments. The finalizer applies the numerical safeguards and preserves warnings.

### Input contract

1. Prepare a sealed directory with `run.json`, a checkpointed `progress.sqlite3` using the [project event schema](../../src/progress.py), one JSON file per reached Stage 0–6 and `SHA256SUMS`. Use two spaces between each lowercase SHA-256 and relative filename. Include the plan, ledger and stage artifacts. Preserve the raw evidence and their source manifests with the science run.
2. In `run.json` put `candidate_id`, `icrs_coords` with `ra_deg`, `dec_deg`, `epoch_year`, and a frozen `key_color_filters` list. Set `schema_version` to `2026.2` and `policy_revision` to `2026.2.2` for new runs. Freeze `requires_morphology=true` when the crowded-scene comparison is needed to establish Stage 3. Historical plans keep their original decision rules and policy revisions. When applicable add `preregistration_commit_sha`, `preregistration_file_sha256` and `sed_template` containing `model_id`, an `ab_mag` map from filter to predicted AB magnitude, and `max_chi2`. Archive the template provenance with the frozen plan.
3. Name each file for its exact schema property, such as `stage_3_localization.json`. Supply the corresponding measured fields, `status` and integer `sqlite_run_id`. Add `reason` to every non-pass. The writer constructs `evidence`. The referenced SQLite run must have completed successfully and contain a successful event named for that stage with the artifact's SHA-256 in `details.sha256`. An executed test that rejects the science hypothesis still has a successful measurement event.
4. Stage 0 supplies `discovery_visit_ids` and `holdout_visit_ids` to derive disjointness and duplicates. Stage 1 derives `improved_or_equal`, predecessor coverage and clean-history status from the counts and tests in `persistence_history`. Stage 2 exposure counts must match the frozen lists. For unavailable stages supply status, reason and run ID without dummy measurements. Do not supply later files after a hard stop.
5. In Stage 3 supply signed components, positive component SEs, optional xy covariance and `neighbor_projections` containing `neighbor_id` and target-to-neighbor `dx_px`, `dy_px` per neighbor. An empty array means no bright neighbor after complete screening. Supply `required_neighbor_ids`, `target_semiamplitude_pp` and a `neighbor_constraints` row for every neighbor and reportable Stage 4 alias. Include any duplicate-coordinate mappings in `merged_neighbor_ids`. The writer derives radii, χ², p, projections, vetoes and `actual_induced_leakage_pp`. Missing limits remain null. It derives Stage 4's `alias_periods_to_report_hr` from the submitted weights and uses that list to validate Stage 3 coverage.
6. Stage 5 supplies counts and exactly one measurement per attempted filter, with total and component errors for every detection. The writer derives the key-filter list from the plan, the ceiling, mode and fit. Stage 7 and any skipped records are generated automatically. See the [synthetic tests](../../tests/test_roman_verification.py) for the full producer contract.
7. For a prospective crowded-scene audit, supply `stage_3_localization.morphology_scene_scaling` with the raw single-point baselines for `stamp` and `core`, raw Δχ² and parameter increments for each `alternatives` entry, the held-out core scores and stability flags, and one row per matched control. Preserve the common pixel support and underlying fold receipts. The finalizer derives the scaling, control power, empirical probabilities and verdict. For new clean-history checks, supply `alias_weights` with `period_hr`, `full_weight` and `clean_weight` plus an optional paired `amplitude_difference_se_pp`. Stage 4 can also supply separately normalized `clean_history_weight` and `subpixel_corrected_weight`. These fields carry measured evidence from a science producer.

### Commands

Run from the repository root. Build once and rebuild after changing the validator or schema. Use a fresh run ID for each attempt.

```bash
bash scripts/run_roman_verification.sh build
bash scripts/run_roman_verification.sh test
bash scripts/run_roman_verification.sh "$SEALED_INPUT" "$NEW_RUN_ID"
```

The runner pins its local image by digest and mounts evidence read-only. It stages SQLite and the receipt in container memory, then exports to `tmp/roman-verification/<run-id>/`. The writer checks evidence, computes the decision, atomically writes `gate_receipt.json`, reopens the saved JSON and runs Draft 2020-12 validation. Only then may it generate `summary.md` from that object. The output ledger records input and schema hashes, validation and report order. Delivery requires a verified output manifest and a successful ledger entry. A rejected science candidate may have a valid receipt. A malformed receipt is diagnostic only and cannot produce a summary.
