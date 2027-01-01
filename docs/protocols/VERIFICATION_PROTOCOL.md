# Roman Time-Domain and Crowded-Field Discovery Verification Protocol (v2026.4)

**Every verification run must write `gate_receipt.json` and validate the saved file against [gate_schema.json](gate_schema.json) before generating any summary, table or Markdown report.** Invalid or missing evidence blocks reporting. This applies to rejected candidates, partial runs and successful runs alike.

Archived v2026.2.1, v2026.2.2 and v2026.2.3 receipts keep the decision rules frozen in those revisions. This revision does not rewrite them. New runs use schema `2026.4` and policy `2026.4`.

## Purpose and rules

Use stages 0–7 for candidate variables and transient or anomalous sources found in Roman Wide Field Instrument data by periodograms, other classical searches or machine learning. Record one receipt per candidate and run. The periodic gates below require an actual period. For an isolated event, document unavailable tests and retain an exploratory classification pending a preregistered event-specific protocol. Never invent a period, uncertainty, catalog non-match or detection to fill a field.

Discovery tier and astrophysical class are orthogonal. Stage 7 records `classification_status` (`CLASSIFIED` | `OPEN_DEGENERATE` | `UNCLASSIFIED`) and `viable_physical_classes`. An open physical class must never downgrade a discovery tier.

Two passing gate states exist. `PASS_SINGLE_EPOCH` clears Single-Epoch Verified Discovery (`TIER_2_VERIFIED`). `PASS` clears Multi-Epoch Confirmed Discovery (`TIER_1_CONFIRMED`). `TIER_4_REJECTED` follows any hard `FAIL`. `UNVERIFIED` follows insufficient data, including skipped or underpowered core Stages 1–4, and is parked in SQLite.

1. **Trace every measurement.** Derive reported numbers from SHA-256-verified artifacts linked to an append-only SQLite event history. Preserve failed attempts. Generate prose findings and tables deterministically from the validated receipt. Do not transcribe measurements into a report by hand or with an LLM.
2. **Freeze before inspection.** Lock selection rules, comparison stars, visit splits, trial counts, thresholds, key filters, SED model and any third-epoch predictions before examining withheld pixels. Preserve earlier commitments, including `941be4a`. This revision applies prospectively. Retrospective checks cannot rewrite an earlier gate or turn reused visits into a new holdout.
3. **Stop on a hard failure.** A failed preflight stops all pixel work. A hard `FAIL` in Stage 0, 1, 2, 3 or 6 ends the scientific evaluation immediately. Preserve the cause and evidence, mark subsequent science stages `SKIPPED`, and issue a `TIER_4_REJECTED` receipt. Missing a pre-committed future-epoch freeze is not a hard stop: continue Stages 1–6 and award at most `PASS_SINGLE_EPOCH` on Stage 0. A failed archive or schema check is an execution error. Record it in SQLite, exit nonzero and generate no summary.
4. **Keep uncertainty visible.** `PASS` and `PASS_SINGLE_EPOCH` require completed tests that meet the bars below. Use `WARN` for unresolved results with measurements, `UNAVAILABLE` for absent evidence, `UNDERPOWERED` when a null test cannot reach the cutoff, and `SKIPPED` only after a stop. Record the reason. Numerical nulls indicate missing information. Zero means measured zero. Separate detector pixels (px), milliarcseconds (mas), hours, fractional percent and percentage points (pp).
5. **Require review.** Local preregistration commits are permitted. A push, public release or external submission needs explicit human approval. The receipt records eligibility only. No tier triggers publication.

## Stage 0 — Provenance, integrity and freeze lock

Complete 0.1–0.4 before opening held-out science pixels. Repeat 0.5 when closing the run.

- [ ] **0.1 Archive identity.** Record each Level 2 `*_cal.asdf` product, exact URI, processing version, archive identity and available STScI ETag and checksum. Verify supplied SHA-256 (or MD5 if no SHA-256 is published) against the local digest before publishing a cutout. An ETag alone cannot attest SHA-256 and is never used as one. Cap a full-file transfer at 300 MiB. On resume, a cached cutout or FITS product must have a locked `cutout_sha256` / `sha256`, and that digest must still match. For a partial read, record the exact byte ranges or pixel bounds and hash the extract. Never claim whole-file verification from an extract.
- [ ] **0.2 SQLite registration.** Freeze candidate ID, ICRS RA and declination in degrees, coordinate epoch in years, extraction settings, RNG seeds and comparison-star selection using only reference brightness, isolation and crowding. Record discovery and holdout exposure IDs. Freeze any future-epoch test and preserve its Git commit and file SHA-256.
- [ ] **0.3 Independence.** Require disjoint discovery and holdout lists and zero repeated exposure IDs within or across lists. Keep IDs as strings with leading zeros. Count interleaved follow-up visits in their actual epoch.
- [ ] **0.4 Reproducibility.** Pin the Docker image by digest, not a floating tag, and keep pipeline revisions frozen. Keep acquisition separate from offline inference. Offline science containers run `--read-only --network none` with `ROMAN_NETWORK_DISABLED=1`, 1.5 CPUs, 2 GiB RAM including swap, one numerical thread and workspace staging under `tmp/`. Do not `--restart` a failed science process against the same SQLite tree. Log limits, sampled peak memory and seeds.
- [ ] **0.5 Integrity.** Verify `SHA256SUMS` as `digest  relative-name` lines with a 64-hex digest, no GNU `*` binary marker, no absolute paths and no `..` components. The manifest must list every delivered artifact except itself, and must not list files the finalizer does not read. Reject leftover `progress.sqlite3-wal`, `-shm` or `-journal` sidecars before opening the ledger `immutable=1`. Live writers use `PRAGMA journal_mode=DELETE`. Require `PRAGMA integrity_check` to return `ok` and `PRAGMA foreign_key_check` to return no rows. Every succeeded ledger digest for a sealed stage file must equal that file’s SHA-256.

**v2026.4 passing grades.** Deterministic offline replay, verified `SHA256SUMS`, 0 duplicate exposures and a disjoint discovery/holdout split → `PASS_SINGLE_EPOCH`. A pre-committed freeze verified on fresh future exposures → `PASS`.

## Stage 1 — Clock precision and instrumental hygiene

- [ ] **1.1 Barycentric clock.** Compute BJD_TDB at the exposure midpoint using spacecraft ephemerides. Record observed versus predicted states and the converted and total counts. Require 100% coverage.
- [ ] **1.2 Pixel support.** Check detector boundaries, target and neighbor core sampling, saturation, cosmic-ray jumps and per-pixel DQ. Use a fixed valid-pixel rule.
- [ ] **1.3 Regression check.** Compare target and comparison-star residual scatter against the raw aperture on matched visits. Discard PSF, gain or detrending corrections that increase scatter. Do not advance with a degraded extraction.
- [ ] **1.4 Detector history.** Check prior saturation and persistence at the actual detector coordinates. Count expected and verified fixed-pixel predecessor checks over 30 minutes, including at block starts. Require zero observed saturation or persistence in predecessor checks and on the target. Rerun each held-out phase test with a verified immediate predecessor and a clean history. From v2026.4 each clean holdout must pass the same block test with amplitude shift ≤ 2.0 pp. Predecessor coverage ≥ 0.90 clears `PASS_SINGLE_EPOCH`; coverage ≥ 0.95 clears `PASS`. Report the visit counts, amplitude differences and normalized weights by cohort. Archived v2026.2.1 receipts retain the original 90% semiamplitude-retention rule. Archived v2026.2.2 and v2026.2.3 receipts retain the 5% relative / 2 percentage-point alias-weight rule and the 95% coverage floor for `PASS`.
- [ ] **1.5 Sampling aliases.** Compute the actual spectral window. Check pointing, slews, sampling and dither frequencies. A demonstrated instrumental origin is a hard failure. Below-floor predecessor coverage or inconclusive clean-history sensitivity requires review.
- [ ] **1.6 Out-of-window pointing and roll.** Train first-order fractional x and y pixel harmonics outside each chronological test window with a 30-minute buffer on both sides. Freeze the fit before application. Check amplitude stability and residual RMS, and record roll angles (`PA_V3`), dither steps and frame gain. Require zero significant shared peaks in blind-selected comparisons at P, 2P and cadence harmonics under the frozen significance rule.

**v2026.4 passing grades.** 0 shared comparison-star peaks, 0 current or prior persistence or saturation hits, predecessor coverage ≥ 0.90, clean-history holdout passing the block test with amplitude shift ≤ 2.0 pp, and no window alias → `PASS_SINGLE_EPOCH`. The same checks with coverage ≥ 0.95 → `PASS`.

## Stage 2 — Out-of-sample persistence

- [ ] **2.1 Split windows.** Compare chronological halves of discovery and confirmation observations. Record amplitude and period agreement with uncertainties.
- [ ] **2.2 Holdout.** Test the frozen period and phase on disjoint exposures, using an independent detector when available. No retuning. Distinguish insufficient coverage from a measured failure to repeat.
- [ ] **2.3 Detector agreement.** Report usable exposures, period ± SE in hours, semiamplitude ± SE in percent, residual scatter and amplitude S/N per detector. Report differences divided by their combined errors, accounting for shared data when appropriate.
- [ ] **2.4 Empirical null.** Freeze block width and holdout before extraction. Use a contiguous chronological control split, normally the first 60% and last 40%, or separate epochs. Record occupied and nonzero-contribution blocks. For up to 14 occupied blocks enumerate all sign patterns and use exceedances divided by the number of patterns. For longer series from v2026.2.2 use at least 16,384 seeded Monte Carlo draws and the plus-one correction. Apply the frozen trials correction and use a strict p-value cutoff. The best possible adjusted p-value at (B) active blocks is (min(1, M/2^B)) for (M) hypotheses. At a cutoff of 0.01, require at least seven active blocks for one mode or eight for two. An unattainable cutoff yields `UNDERPOWERED`. Keep the signed scale and RMS evidence, even when the null test is underpowered. Preserve dependence within blocks. If the fitted noise timescale supports a different width, freeze it on separate data and report it as a distinct analysis.
- [ ] **2.5 Complexity.** A second mode, additional harmonics or a time-dependent waveform must improve withheld RMS over the simpler model. Reject the extension on ties or degradation regardless of full-data BIC. Record each RMS in pp.
- [ ] **2.6 Controls.** Run known variables and 5–10 stable reference candidates through the same receipt path. Include references 2–3 arcseconds from cataloged bright giants where available. Choose controls using prior reference data and geometry. Report known-variable recovery, the novelty veto, raw timing alerts, Tier 1 promotions, and the number of controls with enough power. For a source with no repeatable phase, measure centroid response using injected variability. Report the injected template and the empirical scatter. A zero count in a small cohort leaves substantial uncertainty in the false-alert rate.

**v2026.4 passing grades.** A disjoint discovery/holdout split or a supplemental holdout block-bootstrap (adjusted p < 0.01, ≥ 8 occupied blocks, 0 reference stars passing) → `PASS_SINGLE_EPOCH`. Fresh preregistered off-epoch or multi-season reproduction (≥ 7 independent active blocks, adjusted p < 0.01) → `PASS`. An unattainable cutoff remains `UNDERPOWERED` and parks the candidate as `UNVERIFIED`.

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

The archived LMC1272-field-58 comparison illustrates the change. Using its stored 7,621 valid stamp pixels as $N_{\rm eff}$, the blend's raw ΔBIC of −1,923.88 becomes −31.16 at the single-point reduced χ² of 12.45. Its 13 controls fall below the new floor, and the archived cross-filter and alternate-ePSF tests are still inconclusive. This calculation is retrospective and carries no new receipt or tier promotion. Sealed native-pixel report (`outputs/roman-lmc-source-58-shape/20261213T132521Z/README.md`, not public)

**v2026.4 passing grades.** Primary dual-PSF native-pixel centroid consistent with the target (2D p > 0.01 or offset < 0.10 px), 0 neighbor flags, modeled neighbor leakage < 5% of the target semiamplitude, and, when a second detector exists, frozen-waveform cross-detector localization ≤ 0.10 px → `PASS_SINGLE_EPOCH`. Sparse free-phase deletion scatter is a logged diagnostic, not a Tier 2 blocker. Full multi-detector free-phase and bias tie → `PASS`. Archived v2026.2.* receipts retain the 0.15 px / p < 0.0027 localization flags and the 10% leakage budget.


## Stage 4 — Correlated noise, aliases and waveform

- [ ] **4.1 Joint timing.** Fit a common periodic signal on BJD_TDB with detector-specific correlated noise, such as Matérn-3/2 or SHO plus white jitter. Preserve priors and the likelihood. White-noise BIC alone cannot establish the period.
- [ ] **4.2 GP degeneracy.** Record σ_GP and σ_white in pp and ρ_GP in hours by detector, with posterior intervals in the archived evidence. Flag concentration near P within a factor of two. Compare alias weights again while excluding that interval. Report a broad prior-sensitive timescale separately.
- [ ] **4.3 Alias comb.** Enumerate competing cycle counts at $\Delta f=k/\Delta T_{\rm eff}$ across primary, strict-mask, clean-history and subpixel-corrected fits where available. Normalize each set of weights separately. Automatically report every alias with at least 10% conditional GP weight in any supplied solution. These weights describe the tested alias family and models.
- [ ] **4.4 Phase transfer.** Propagate $\sigma_\phi=N_{\rm cyc}\sigma_P/P$ in cycles together with phase and timing uncertainty. Account for covariance and phase wrapping. Agreement within wide errors alone cannot prove coherence.
- [ ] **4.5 Binary symmetry.** Compare P and 2P, odd-minus-even minima with uncertainty in pp, and odd-harmonic support. Equal-depth eclipses and ellipsoidal modulation remain possible unless excluded independently. Document P versus 2P transparently even when the primary period carries nearly all of the conditional weight.

**v2026.4 passing grades.** A conditional GP alias scan that concentrates ≥ 95% weight on the primary period, with P versus 2P documented → `PASS_SINGLE_EPOCH`. A multi-epoch phase posterior locked across separate seasons → `PASS`.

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

**v2026.4 passing grades.** Multi-filter photometry consistent with a real stellar source and no detector-only chromatic artifact → `PASS_SINGLE_EPOCH`. Faint-band sky-mask spread such as F213, or an open physical class, is logged without blocking Tier 2. Completed joint multi-dither forced astrometry with the same photometric consistency → `PASS`. Classification (`CLASSIFIED` / `OPEN_DEGENERATE` / `UNCLASSIFIED`) is recorded separately and must not change the discovery tier.

## Stage 6 — Catalog novelty

- [ ] **6.1 Catalog coverage.** Check SIMBAD, VizieR, Gaia DR3 including variability and proper-motion propagation to the observing epoch, OGLE-III and IV, VMC, EROS-2, MACHO, ASAS-SN and AAVSO VSX. Record query version, footprint, completion and receipt hash. A cache boundary, failed query or incomplete footprint cannot establish a non-match. Mark reused on-disk catalog files `cache_unverified` unless a frozen expected SHA-256 was checked.
- [ ] **6.2 Two cones.** Use an association radius ≤2.0 arcsec and a 5.0 arcsec context radius. Archive `catalogs.csv` with every catalog, response status, nearest source, native WFI pixels and angular separation. Keep astrometric counterparts separate from known variables.
- [ ] **6.3 Period check.** Compare context variables at P, 2P and plausible cadence aliases within the inverse-baseline frequency window. A confirmed known-variable association blocks a novelty claim. A context-only period coincidence requires review of localization and blending.

**v2026.4 passing grades.** Hard `PASS` is required for both Tier 1 and Tier 2: 0 variable matches in the association cone and the context cone across the full catalog suite. There is no `PASS_SINGLE_EPOCH` grade for Stage 6.

## Stage 7 — Decision and preregistration

Verdicts are assigned in this order. A skipped gate is not a tier. Archived v2026.2.1, v2026.2.2 and v2026.2.3 receipts keep the decision rules frozen in those revisions, including `TIER_1A_CONFIRMED_VARIABLE`, `TIER_1B_CLASSIFIED_DISCOVERY` and `TIER_2_PRIORITY_HOLD`.

| Verdict | Criteria | Action |
| --- | --- | --- |
| `TIER_4_REJECTED` | Any hard `FAIL`. `publication_ready` is false. | Preserve the precise cause, evidence and skipped stages. Prevent rediscovery of the same rejected hypothesis without new evidence. |
| `UNVERIFIED` | Core Stages 1–4 are `SKIPPED`, `UNDERPOWERED` or `UNAVAILABLE` (insufficient data) and there is no hard `FAIL`. `publication_ready` is false. Park the candidate in SQLite. | Do not assign `TIER_3_EXPLORATORY`. Collect the missing core measurements before grading. |
| `TIER_1_CONFIRMED` | Stages 0–6 all `PASS`. `publication_ready` is true. `publication_scope` is `MULTI_EPOCH_CONFIRMED`. | Eligible for human review as a multi-epoch confirmed discovery. Classification is recorded separately and must not change this tier. |
| `TIER_2_VERIFIED` | Zero `FAIL`, Stage 6 `PASS`, and Stages 0–5 all `PASS` or `PASS_SINGLE_EPOCH`. `publication_ready` is true. `publication_scope` is `SINGLE_EPOCH_VERIFIED`. | Eligible for human review as a single-epoch verified discovery. An `OPEN_DEGENERATE` class does not block this tier. |
| `TIER_3_EXPLORATORY` | Zero `FAIL`, executed science checks, and an unresolved scientific `WARN`. `publication_ready` is false. | Retain internally. Resolve the remaining scientific issues before promotion. |

Record `classification_status` and `viable_physical_classes` on every v2026.4 receipt. `CLASSIFIED` requires a unique viable class on a passing Stage 5. Multiple viable classes are `OPEN_DEGENERATE`. Missing or non-passing Stage 5 photometry is `UNCLASSIFIED`.

## Run and validate

Use the [verification runner](../../scripts/run_roman_verification.sh) as the summary path for v2026.4. The [finalizer](../../src/roman_verification.py) consumes sealed science-stage results. It also accepts historical v2026.1 and v2026.2.* receipts under their frozen rules. The [Roman archive replay runner](../../scripts/run_roman_verification_followup.sh) produces and validates candidate, known-variable and reference-star receipts from the existing workspace. It is a retrospective analysis of the named cohorts. After a sealed follow-up run, print the comparison with `PYTHONPATH=src python3 scripts/summarize_roman_verification_followup.py PATH` and the source-820 stage summary with `PYTHONPATH=src python3 scripts/summarize_roman_820_verification.py PATH`. Recalibrate the v2026.4 suite offline with `bash scripts/run_calibration.sh`. Science producers must stop on a hard veto and record unresolved scientific judgments. The finalizer applies the numerical safeguards and the v2026.4 passing grades.

### Input contract

1. Prepare a sealed directory with `run.json`, a checkpointed `progress.sqlite3` using the [project event schema](../../src/progress.py), one JSON file per reached Stage 0–6 and `SHA256SUMS`. Use two spaces between each lowercase SHA-256 and a single relative filename. Do not include extra files, extra manifest rows, path escapes or SQLite sidecars. Include the plan, ledger and stage artifacts. Preserve the raw evidence and their source manifests with the science run.
2. In `run.json` put `candidate_id`, `icrs_coords` with `ra_deg`, `dec_deg`, `epoch_year`, and a frozen `key_color_filters` list. Set `schema_version` to `2026.4` and `policy_revision` to `2026.4` for new runs. Freeze `requires_morphology=true` when the crowded-scene comparison is needed to establish Stage 3. Historical plans keep their original decision rules and policy revisions. When applicable add `preregistration_commit_sha`, `preregistration_file_sha256` and `sed_template` containing `model_id`, an `ab_mag` map from filter to predicted AB magnitude, and `max_chi2`. Archive the template provenance with the frozen plan.
3. Name each file for its exact schema property, such as `stage_3_localization.json`. Supply the corresponding measured fields, `status` and integer `sqlite_run_id`. Add `reason` to every non-pass. The writer constructs `evidence`. The referenced SQLite run must have completed successfully. Every succeeded event for that stage must carry the same artifact SHA-256 in `details.sha256`; a conflicting older hash fails the seal. An executed test that rejects the science hypothesis still has a successful measurement event.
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

GitHub Actions runs the same unit tests on changes to the finalizer, protocol, progress helpers and Docker launchers via [`.github/workflows/integrity.yml`](../../.github/workflows/integrity.yml). The Docker `test` entrypoint still copies only `tests/test_roman_verification.py` into the validator image.

### Retrospective LMC batch replay

Run from the repository root with the two pinned images already available locally.
Use a fresh batch ID for each replay. The following commands exercise the regression
tests and replay the 14-source roster from the December 16 screening.

```bash
bash scripts/run_roman_lmc_open_leads_verify.sh test
batch="$(date -u +%Y%m%dT%H%M%SZ)-replay"
bash scripts/run_roman_lmc_open_leads_verify.sh "$batch" tmp/roman-verification/20261216T175900Z-s17/leads.json
(cd "outputs/roman-verification/$batch" && shasum -a 256 --check --quiet SHA256SUMS)
sqlite3 -readonly tmp/roman-lmc-discovery/progress.sqlite3 'PRAGMA integrity_check; PRAGMA foreign_key_check;'
```

The launcher uses the sealed discovery snapshot under `outputs/roman-lmc-discovery/`.
It verifies the vetting record, each curve and stamp archive, sky coordinates and
visit membership. The input roster retains the original IDs in `roster.json`.
The replay assigns `<batch>-<candidate_id>` before creating any stage evidence.
This string identifies the plan, final JSON, validation event, batch index and
discovery index. The integer `sqlite_run_id` in each stage refers only to the
corresponding local evidence database. Historical plans without a batch run ID
remain readable.

Use `outputs/roman-verification/<batch>/report.md` for the results. Its links
point to `<candidate_id>/verification/gate_receipt.json`. Registration checks
the batch manifest, each input and output seal, validation events and SQLite
integrity before updating the discovery ledger in one transaction. Historical
pointers to input manifests are retained in `legacy_receipt_manifests`.
The `receipts` table indexes the final JSON and its SHA-256. Each new run
preserves earlier valid receipts.

In batch `20261218T092605Z-sprint1`, 14 receipts validated under policy
`2026.2.3`. Eight candidates failed the shared-period screen and six were
parked with 2–4 occupied 30-minute holdout blocks out of seven required.
The legacy parking columns `visits_available` and `visits_needed` count
blocks for this screen. All 14 retained a retrospective Stage 0 warning.
Receipt validation establishes provenance and format. Scientific eligibility
is recorded separately under `stage_7_decision`.
