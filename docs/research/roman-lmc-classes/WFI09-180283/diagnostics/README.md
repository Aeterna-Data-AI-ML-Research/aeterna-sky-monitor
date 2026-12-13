# WFI09-180283 · Localization, colors and correlated noise

12 December 2026 · ICRS 80.2430716874°, −69.2294878773° · Roman PID 1018 F146 and PID 1006

**Retain as a short-period variable candidate.** The signal recurs on two detectors. Direct registration of the variable light misses the 0.10 px target, and the color uncertainty is slightly larger than before. F062 is measurable under the new fit. The GP timescale test leaves the leading period substantially unchanged. The evidence still falls short of a secure identification, subtype or novelty claim.

[Decision record](gate.json) · [Previous review](../review/README.md) · [Frozen third-epoch predictions](../review/preregistration/WFI09-180283_20261212T142034Z.json) · [Numerical files and figure checksums](SHA256SUMS)

![The WFI08 displacement has a component toward the farther neighbor. PSF uncertainty dominates the color errors. The WFI09 noise timescale peaks well below one hour.](diagnostics.svg)

## 1. Does the WFI08 variable light coincide with WFI09?

We used the existing 129 WFI08 and 569 WFI09 visits. The 135 extra WFI09 visits are already in the 569. The test reuses the [1.6844813 h in-phase difference maps](../review/dia.json) and their aperture phases. It measures localization conditional on the wave. It contributes no new independent epoch.

### Offset within WFI08

Variable minus static is **(−0.0155 ± 0.0843, +0.1877 ± 0.0809) px**, or 0.1884 px. This is 94.72° counterclockwise from detector +x. The median local WCS Jacobian gives 19.89 mas at **PA 97.59°** east of north. Using 110 mas/px everywhere would give 20.7 mas. The approximate 16th–84th percentile PA interval is 70.6°–123.6°, from 20,000 Gaussian draws with the one-hour jackknife covariance, conditional on the reference and phase.

| Gaia neighbor | Offset (x, y) in WFI08 px | Separation | Sky PA | Angle from offset | Signed projection toward neighbor |
| --- | ---: | ---: | ---: | ---: | ---: |
| Nearer | −8.101, −2.950 | 8.62 px | 204.17° | 106.59° | −0.050 ± 0.081 px |
| Farther | −6.087, +9.169 | 11.01 px | 127.50° | 29.91° | +0.165 ± 0.086 px |

A simple static centroid pull toward an individual neighbor would move variable minus static **away** from that neighbor. The sign for the farther star goes the other way, and the projection is only about 1.9 SE. Direction alone cannot identify the contaminant or exclude an asymmetric PSF, saturation, unresolved light or masking. [Vectors and covariance](vectors.json)

### Direct comparison bypassing both static target centroids

1. We found 24 wider 161 × 161 WFI09 fields in the same visit ledger. Their central 33 × 33 science, ERR and DQ arrays and WCS target positions match the archived stamps within the code tolerances. The wider fields supply registration stars only. The WFI09 difference map still uses 569 visits. In the [field manifest](field_images.csv), `header_sha_from_manifest` carries the stored input product digest. We hashed the extracted science arrays separately and did not rehash whole wide-field products.
2. We selected detected stars 16–56 px from the center with at most 8% detected companion light within 5.5 px, clean 5 × 5 cores in at least 55% of frames, and median positional scatter at most 0.16 px. We matched 15 reciprocal pairs within 0.7 px of the WCS prediction. The target and both bright neighbors are excluded. A six-parameter affine fit to per-star median positions after removing the WCS fractional center gives a leave-one-star-out radial RMS of **0.0382 px**.
3. The difference coefficient weights visits unequally. We removed the effective fractional center using the linear phase estimator's response to the signal. The mapped WFI08 minus WFI09 variable position is **(+0.0085 ± 0.0904, +0.1766 ± 0.0860) WFI09 px**. Its length is **0.1768 ± 0.0855 px**. The uncertainty projects the two one-hour deletion covariances and the delete-one-reference covariance onto the measured radial direction. This linearized SE omits shared systematics. A positive length near the noise scale is biased upward.

The point estimate misses the **<0.10 px** criterion. The error overlaps it, so this is inconclusive about a physical displacement. Omitting individual reference stars gives 0.1731–0.1801 px. Using mean reference positions gives 0.1767 px and median fractional phases gives 0.1804 px. Comparing the static target positions after median phase correction gives 0.0029 px, a consistency check only.

**Why the stack-only comparison matters.** Fitting stars once on integer-centered median stacks gives **0.0932 px**. That would pass in isolation. The WFI09 reference subset has a different median fractional position from all 569 visits, and the stack method replaces individual positions with a single core fit to a nonlinear median. These choices change the estimated tie. We have no independent calibration establishing either estimator's exact bias. We retain the per-visit result and record the disagreement.

[Matched stars and held-out residuals](reference_stars.csv) · [Affine coefficients and alternatives](registration.json)

### Sensitivity to visits and pixels

We rebuilt the reference, kernel, phase and centroids at fixed period after each deletion. The full-sample reconstruction first had to match the old vector within 0.00001 px. These tests concern the **within-WFI08 0.15 px criterion**, separate from the cross-detector 0.10 px criterion.

| Omission | Fits | Minimum / median / maximum offset (px) | Below 0.15 px |
| --- | ---: | ---: | ---: |
| One visit at a time | 129 | 0.168 / 0.188 / 0.218 | 0 |
| One contiguous group of 12–13 | 10 | 0.161 / 0.185 / 0.262 | 0 |
| Random sets of 13, seed 180283 | 150 | 0.126 / 0.193 / 0.289 | 3 |
| Pointing, DQ and repeated detector locations | 15 | 0.161 / 0.187 / 0.215 | 0 |

Visit `0101801003001001149` has the largest single-visit effect, a 0.0303 px vector change. Deleting the six visits with jump flags within 6 px leaves 0.1872 px. Dropping the 13 with most flagged pixels leaves 0.1611 px. Dropping the lowest 13 fractional x positions shifts the vector by 0.0846 px and increases its length to 0.2153 px. The ten-block jackknife gives x and y SEs of 0.0904 and 0.0930 px. Sampling matters, but no single visit, flagged jump group or repeated detector location explains the shift. Unflagged defects remain possible. The overlapping random deletions are a sensitivity test, without a false-positive interpretation.

[Every exclusion and refit](deletions.csv) · [Deletion summary](deletion.json)


## 2. Joint Dataset Q forced photometry

**F062 returns at a nominal 3.98σ. The F106 − F213 uncertainty did not halve.** The earlier result from the [individual exposures](../review/colors.csv) was −0.7345 ± 0.3745 AB mag. The new color is **−0.6897 ± 0.4005 AB mag**. Treating the two band errors as independent gives 1.72σ in magnitudes. Directly comparing the two fluxes gives 1.43σ. The half-error target was 0.1872 mag. Neither test supports a secure blue classification.

### What was actually fitted

- We verified 19 local 241 × 241 cutouts, registered them on 269 distinct field-star groups and fitted a rigid shift and rotation per dither. The median per-axis reference residual is 0.043 px. A quarter-pixel inverse-variance stack in calibrated flux units was used only to anchor positions. Nine of the 17 positions, including the target, had supported local peaks within 0.45 nominal pixel. The remaining eight retained their recurring-peak or prior sky anchors. All 17 were then fixed across bands. The previous fit also fixed positions. It did not fit 17 free positions per filter.
- We reconstructed a fourfold oversampled [effective PSF](https://arxiv.org/abs/astro-ph/0006325) from local stars, pooling all dithers for the same detector and band. The custom estimator bins normalized samples, smooths and recenters the reference cores, then evaluates a spline at each native detector pixel. Different detectors get separate PSFs. F087, F106, F158, F184 and F213 each have **one exposure**. Their subpixel diversity comes from field stars, with no repeat dither of the target available in those bands.
- We solved one 17-flux vector per filter and a separate planar sky per exposure on native 33 × 33 stamps. We used finite positive ERR, finite science and DQ equal to zero. At least nine usable pixels within 2.4 px were required. One F146 frame lacked support. We repeated the fit on the previous all-good core subset, removing any exposure with a flag within 1.75 px of the original center. This retains 13 of 19 frames. Reference PSFs stay fixed in that comparison.
- Fluxes are in µJy using the archived pixel area and conversion. AB magnitudes use 23.9 − 2.5 log₁₀(flux in µJy). First-order magnitude errors use 2.5 σflux / (ln 10 × flux). These are approximate at low S/N. The finite PSF support and local aperture normalization can introduce band-dependent differences. The fluxes assume a common brightness within each band, with dither scatter included where measurable. No extinction, passband, source variability or LMC membership correction was applied.

### Error budget

All error columns below are in magnitudes. A dash means no target repeat was available. The table gives the total before rounding the components.

| Filter | Used / available | AB ± total | ERR + sky | Neighbor | PSF | Local residual | Positions | Repeats | Calibration |
| --- | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: |
| F062 | 4/4 | 21.075 ± 0.273 | 0.006 | <0.001 | 0.257 | 0.033 | 0.014 | 0.036 | 0.076 |
| F087 | 1/1 | 21.045 ± 0.288 | 0.013 | <0.001 | 0.260 | 0.094 | 0.014 | — | 0.076 |
| F106 | 1/1 | 21.117 ± 0.338 | 0.013 | <0.001 | 0.316 | 0.074 | 0.049 | — | 0.077 |
| F129 | 5/5 | 21.274 ± 0.323 | 0.007 | <0.001 | 0.306 | 0.048 | 0.023 | 0.039 | 0.079 |
| F146 | 4/5 | 21.386 ± 0.344 | 0.005 | <0.001 | 0.332 | 0.031 | 0.012 | 0.013 | 0.080 |
| F158 | 1/1 | 21.322 ± 0.330 | 0.015 | <0.001 | 0.316 | 0.049 | 0.010 | — | 0.079 |
| F184 | 1/1 | 21.635 ± 0.360 | 0.024 | 0.001 | 0.342 | 0.063 | 0.039 | — | 0.080 |
| F213 | 1/1 | 21.807 ± 0.215 | 0.034 | 0.002 | 0.185 | 0.068 | 0.005 | — | 0.079 |

The ERR term is the inverse weighted target norm after projecting out each sky plane. It includes the input detector uncertainty and sky fit. Pure photon noise cannot be separated from ERR alone. The neighbor term is the additional variance from freeing the other 16 fluxes, expressed as a standard deviation. The small formal covariance is conditional on fixed positions and PSFs. It does not bound bias from a missing component or mismodeled bright wings.

The PSF systematic uses the largest of half the two reference-split flux difference, changes with two smoothing choices, and the 68th percentile absolute held-out core-to-aperture discrepancy times target flux. A star stays in the same split across dithers. The latter discrepancy dominates F106 (29.1%) and F213 (17.0%). It includes reference noise and crowding. The local term is the excess leverage-weighted pixel residual. Other terms measure sensitivity to the original position solution, individual dither scatter and conversion uncertainty. We combine these terms in quadrature as a working budget. Some may covary. A stored zero repeat contribution for a singleton means unmeasured repeatability.

F062 gives **13.485 ± 3.389 µJy**. The three clean cores give **13.429 ± 3.383 µJy** (3.97σ). Individual estimates span 13.08–14.00 µJy. The reappearance depends on the new PSF and validation procedure. The old analysis included a different sampled-PSF alternative and a larger model-error envelope. The new F062 full-scene reduced χ² is 24.5 against formal ERR. Across filters it ranges from about 7.5 to 45.6. A stable positive flux across masks is encouraging, but these residuals preclude a precision-color claim. The most useful follow-up is calibration on matched-brightness, similarly crowded stars with repeated F106 and F213 target dithers.

[Fixed sky positions](positions.json) · [Dither transforms](q_frames.csv) · [All flux and magnitude terms](q_bands.csv) · [Individual exposures, PSF variants and strict cores](q_details.json) · [Color tests](q_color.json)


## 3. Does the GP absorb the 1.68 h signal?

We reproduced the primary [two-epoch model](../review/README.md) on the same BJD_TDB clock. Each detector has an independent Matérn-3/2 process with kernel σ²_GP (1 + √3 |Δt|/ρ) exp(−√3 |Δt|/ρ) and independent white noise. The coherent sine and cosine are common, with separate intercepts and cubic positional terms. We integrated their common coefficients with 4 pp Gaussian prior scales. Each of the six equal-prior cycle counts has 81 frequency nodes with trapezoidal weights. We retained the review's log-spaced noise grids of 49 white scales (0.32–6 pp) and seven GP-to-white ratios (0.03–3), including its 27 log-unit profile pruning. We repeated the calculation with 19 correlation-time nodes over the same 0.035–3 h range.

Entries are posterior medians [16th, 84th percentile] over both detectors' noise parameters and the frequency hypotheses. The amplitudes use percentage points of median flux. These are discrete-grid quantiles, so repeated endpoints express grid resolution.

| ρ nodes | Detector | σ_GP (pp) | ρ_GP (h) | σ_white (pp) | Mass in 1–2 h |
| ---: | --- | ---: | ---: | ---: | ---: |
| 7, original | WFI08 | 0.255 [0.105, 0.517] | 0.324 [0.073, 3.000] | 0.800 [0.752, 0.850] | 15.82% |
| 7, original | WFI09 | 0.584 [0.288, 0.584] | 0.154 [0.073, 0.154] | 0.904 [0.904, 0.961] | 0.00052% |
| 19, sensitivity | WFI08 | 0.255 [0.105, 0.486] | 0.415 [0.094, 1.830] | 0.800 [0.752, 0.850] | 17.33% |
| 19, sensitivity | WFI09 | 0.584 [0.288, 0.584] | 0.154 [0.094, 0.198] | 0.904 [0.904, 0.961] | 0.00054% |

The original grid places just one node inside 1–2 h. The finer one places three there. WFI08 has a broad timescale posterior sensitive to the prior range. WFI09 concentrates at shorter times. Neither piles up at the signal period. The finer grid's most probable joint noise cells per detector, after averaging over frequency and the other detector, have (σ_GP, ρ_GP, σ_white) of (0.486, 0.154, 0.752) on WFI08 and (0.584, 0.154, 0.904) on WFI09.

| Noise prior restricted on both detectors | 1.684481 h family | 1.675138 h family | ln B₀,₊₁ |
| --- | ---: | ---: | ---: |
| Original 7 nodes | 85.2145% | 14.1219% | 1.7974 |
| 19 nodes | 84.5813% | 14.6754% | 1.7515 |
| 19 nodes, neither ρ in 1–2 h | 84.5479% | 14.6937% | 1.7499 |
| 19 nodes, both ρ < 0.8 h | 84.4955% | 14.7208% | 1.7474 |

The maximum original weight discrepancy is 2.5 × 10⁻¹⁴ or less. With the finer grid, excluding the entire 1–2 h interval changes the leading weight by only 0.033 percentage points. These probabilities compare six period families **conditional on the primary extraction and coherent model**. They assess neither discovery probability nor absolute signal significance. The earlier mask-dependent alias and phase-transfer uncertainty remain.

The [expanded bayes.json](bayes.json) includes the earlier results verbatim as data plus `hyperparameters`. Each detector includes the marginal, cycle 0 and cycle +1 summaries, modal grid cell and timescale mass function. The original [review file](../review/bayes.json) and [prediction manifest](../review/preregistration/SHA256SUMS) remain unchanged.

## Decision and reproducibility

The [retrospective gate](gate.json) records the requested cutoffs. The 0.10 px direct match, 0.18724 mag half-error and >3σ color tests all miss. The F062 test passes under both masks. **Keep the source provisional.** No third-epoch pixels, new downloads or new phase predictions entered this evaluation. For new data, verify commit `941be4a` and follow its six frozen hypotheses, coverage, localization, controls and timing criteria exactly. A future independent epoch can test phase transfer. The present data do not resolve the subtype.

The [analysis](../../../../../src/roman_lmc_180283_diagnostics.py) uses the [runner](../../../../../scripts/run_roman_lmc_180283_diagnostics.sh) and [archive script](../../../../../scripts/archive_roman_lmc_180283_diagnostics.sh). Run from the project root with the local review archive, earlier ledgers, field products, cutouts and metadata listed in the runner. The container has no network, read-only input mounts, 1.5 CPUs, 2 GiB memory including swap and one numerical thread. The image ID is `sha256:9665fba5e966ddf97c20b23ab5e60f09f3c680f648aabf1b05d49bc8ec462d0c`. Live SQLite writes stay in a Docker volume. Export uses workspace `tmp/` and refuses an existing archive.

```bash
set -e
lock=docs/research/roman-lmc-classes/WFI09-180283/review/preregistration
git diff --exit-code 941be4a -- "$lock"
(cd "$lock" && shasum -a 256 --check SHA256SUMS)
run=$(date -u +%Y%m%dT%H%M%SZ)
for step in field astrometry deletion qprepare photometry gp report
do
  bash scripts/run_roman_lmc_180283_diagnostics.sh "$step" "$run"
done
bash scripts/archive_roman_lmc_180283_diagnostics.sh "$run"
cd "outputs/roman-lmc-180283-diagnostics/$run"
shasum -a 256 --check SHA256SUMS
sqlite3 -readonly progress.sqlite3 'PRAGMA integrity_check; PRAGMA foreign_key_check; SELECT id,job,status FROM runs ORDER BY id;'
```

The verified archive is `outputs/roman-lmc-180283-diagnostics/20261212T144400Z/` with 45 checksummed files. SHA-256 of its manifest is `7586d129d838de0be6a2ddaea142995e016d03ee8709bbdbffbc5d4262e4ccf2`. It includes the script snapshot, working arrays, resource samples and SQLite ledger. The peak sampled working set was about 515 MiB. Total cgroup memory including cache approached the 2 GiB ceiling during wide-field reads. All seven stages finished successfully. The ledger retains two failed attempts, a reference stamp crossing an image edge and a logging argument collision. We excluded incomplete PSF stamps, fixed the logger and reran the affected stages. A second successful photometry pass added the strict-core sensitivity check. The exported ledger passed integrity and foreign-key checks. All eight original prediction input hashes were verified. The numerical and figure files here are byte-matched copies of the corresponding archived results.

