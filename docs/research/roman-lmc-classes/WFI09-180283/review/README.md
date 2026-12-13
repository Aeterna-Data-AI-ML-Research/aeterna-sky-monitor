# WFI09-180283 • Two-detector review

**Follow-up** · The [direct variable-centroid comparison, joint color fits and GP diagnostics](../diagnostics/README.md) retain the candidate classification. The review below preserves the measurements used in the third-epoch prediction file.

12 December 2026 · ICRS 80.2430716874°, −69.2294878773° · Roman F146 · PID 1018 · Dataset Q colors from PID 1006

**Keep as a short-period variable candidate.** Both detectors support variability around 1.68 hours. Extrapolating from WFI09 alone gives a phase uncertainty as large as the observed discrepancy. The decisive limitations are localization on WFI08, extraction-dependent cycle counts and uncertain deblending in the color images. Defer confirmation, subtype and priority claims.

[Earlier joint analysis](../joint/README.md) · [Barycentric visit ledger](clock.csv) · [Catalog audit](catalogs.csv) · [Frozen predictions](preregistration/WFI09-180283_20261212T142034Z.json)

![The in-phase residual peaks near the target. The strict mask shifts weight from the leading cycle count to neighboring solutions.](map.svg)

## 1. Where does the variable light originate?

We required agreement between the variable and static centroids within 0.15 detector pixel on **each** detector. Using the same 569 WFI09 and 129 WFI08 visits, we constructed a per-detector sky-subtracted median in integer-centered native stamps. Outside 4.5 px and inside 15.5 px we fitted a reference kernel using the reference, its two gradients, a blur difference and a constant. We then fitted each pixel's response to these coefficients and cubic subpixel position terms simultaneously with sine and cosine at 1.6844813 h. That projects out the matched static scene before combining difference flux. This is a linearized kernel fit with shared image coefficients, without a ZOGY noise model or a resampled sky grid.

We rotated both quadratures to the aperture phase of each detector. Those phases use the same light curves, so the maps test localization conditional on the detected wave. A common Gaussian-core procedure measures the in-phase and median centroids. Delete-one-hour jackknives estimate per-axis variation with the reference and phase held fixed.

| Detector | Δx ± SE (px) | Δy ± SE (px) | Separation | Centroid gate |
| --- | ---: | ---: | ---: | --- |
| WFI09 | −0.030 ± 0.035 | +0.012 ± 0.022 | **0.033 px** | Pass |
| WFI08 | −0.016 ± 0.084 | +0.188 ± 0.081 | **0.188 px** | Miss |

On WFI08 the uncertainty overlaps the threshold. The largest target derivative coefficient is 2.31 block SE, and the largest neighbor coefficient on either detector is 1.63. No component exceeds 3 SE. The WFI08 neighbors have only 3/9 and 4/9 core pixels supported across the map replicates. Absence of a significant residual cannot exclude contamination.

For a sampling check we modulated the estimated native target profile at 2.2% in 12 phases and propagated that perturbation through the fixed linear operator. The largest induced offsets were 0.015 px on WFI09 and 0.040 px on WFI08. Subtraction of the median response leaves respective separations of 0.026 and 0.187 px. Dropping all visits with any flag within 3 px gives 0.033 and 0.188 px. The bias simulation shares the measured scene and omits nonlinear detector effects. We did not relax the gate.

[Centroid fits and dipole diagnostics](dia.json) · [Sampling response and clean-visit test](bias.json)

## 2. What did simultaneous PSF fitting improve?

The F146 model fits a local empirical effective PSF at native detector coordinates, solving for all four components and a planar sky at once. The scene includes the target, both bright Gaia neighbors and an additional peak from the static stack within 15 px. Positions are fixed relative to WCS. The training samples come from other stars. Components closer than the selection radius of 1.65 px, faint sources below the peak threshold and unmodeled wings can remain. Aperture and PSF rows use identical visits, a fixed frequency and cubic position terms. Amplitudes are percent of median flux and errors use a one-hour deletion jackknife. Scatter is residual RMS in percentage points (pp).

| Detector | Aperture semiamplitude | PSF semiamplitude | Aperture RMS | PSF RMS | Median scene reduced χ² |
| --- | ---: | ---: | ---: | ---: | ---: |
| WFI09 | 2.189 ± 0.101% | 2.086 ± 0.093% | 1.018 | 0.953 | 82.8 |
| WFI08 | 2.319 ± 0.110% | 2.197 ± 1.049% | 0.807 | 5.869 | 183.0 |

The amplitude difference was already small relative to the errors. WFI08's poor [scene fit](scene.json) makes a reliable dilution correction impossible here. The original aperture remains the primary series. Median aperture position angle changed from 93.61° to 106.36°. Two orientations help test diffraction artifacts but cannot exclude them.

### Dataset Q

We checked all 19 archived 241 × 241 cutouts across eight bands. Forcing the two Gaia neighbors and requiring recurring field peaks in multiple cutouts gave a [17-component sky model](q_positions.json). Local reference stars define a smooth empirical PSF in each image. Signed fluxes and the sky are fitted simultaneously. The error budget includes the formal fit error scaled by target-core residuals, a model term and calibration uncertainty in quadrature. The model term uses the largest of split-reference disagreement, a withheld-star core/wing discrepancy and disagreement with a sampled PSF when available.

| Band | AB magnitude ± estimated error | Formal flux error (µJy) | Model term (µJy) |
| --- | ---: | ---: | ---: |
| F106 | 21.108 ± 0.256 | 0.153 | 2.891 |
| F146 | 21.333 ± 0.320 | 0.082 | 3.004 |
| F184 | 21.572 ± 0.330 | 0.185 | 2.483 |
| F213 | 21.843 ± 0.273 | 0.217 | 1.563 |

Four products exceed the working 3σ threshold, nine are weaker and six have masked cores. No band reaches 0.10 mag. The earlier F062 detection on visit ending 2040 becomes 14.07 ± 9.85 µJy. Its formal error is just 0.14 µJy but the two PSF descriptions disagree strongly. F213 changes status in the opposite direction. These extraction sensitivities prevent secure color classification. F106 − F184 is −0.464 ± 0.418 AB mag under independent errors. Non-simultaneous observations, extinction and covariance add further uncertainty. The formal fit errors are not independent estimates of a pure photon limit.

[All 19 extractions and error components](colors.csv)

### Conditional luminosity check

With the earlier F062 = 20.804 ± 0.241 AB mag, an [LMC distance modulus](https://arxiv.org/abs/1903.08096) of 18.477 mag and **assumed** F062 extinction of 0.2–0.5 mag, the central absolute magnitude would be +1.83 to +2.13 AB mag. The range excludes measurement error. Membership, extinction and the F062 identification remain uncertain. F062 AB cannot be substituted directly for V or I in a period–luminosity relation.

For a circular, equal-mass Roche-filling pair at 3.369 h, [Eggleton's lobe approximation](https://adsabs.harvard.edu/pdf/1983ApJ...268..368E) gives a lobe radius of 0.379 times the separation. Kepler's law then gives a required component mean density of 8.82 g/cm³. The combination of high density and the conditional luminosity strains an ordinary cool LMC contact-pair interpretation. [OGLE has observed several classes of ultrashort binaries](https://ogle.astrouw.edu.pl/cont/4_main/var/ogleiv/shortest_ecl/). A foreground system or compact component remains possible. Neither pulsation nor a particular mode is established by these calculations.

## 3. What changed on the barycentric clock?

The [clock](clock.csv) covers all 795 scheduled exposures once. WFI09 contributes 434 original and 135 additional usable visits. WFI08 contributes 129. The earlier prediction comparison withheld the 135 from fitting, but these visits interleave the same late epoch. No new epoch entered this analysis.

We verified 438 cached headers and retrieved only the first 131,072 bytes of 357 additional ASDFs, about 44.6 MiB of header-range traffic before retries. All 357 object ETags differed between mirrors. [An independent readback](mirror.json) checked the original stamp checksums, products, WCS target positions, pixel areas and conversion factors. All agreed, with zero recorded coordinate difference. The matching metadata do not prove byte equality of entire remote objects.

For every exposure, use the mean of the actual Level 2 start and end instants. Convert UTC to TDB with Astropy. Propagate the [Roman ICRS/BCRS ephemeris](https://rad.readthedocs.io/en/latest/generated/schemas/meta/ephemeris-2.1.0.html) from the recorded UTC MJD to the midpoint by position plus velocity times elapsed seconds (less than 60 s). Add the dot product of that barycentric position with the ICRS target unit vector, divided by c and 86,400, to JD TDB. This uses the spacecraft position directly. Adding Earth's light time again would double count it. We checked the projection by an independent angular calculation and tested continuity across adjacent visits.

There are 594 definitive and 201 predicted state vectors. The latter are all on WFI09 and remain marked in the ledger. Light-time ranges are −3.96 to −3.76 seconds on WFI08 and −12.95 to −12.35 seconds on WFI09. This is a geometric midpoint BJD_TDB reduction with first-order spacecraft propagation. Predicted orbits, flux-weighted exposure timing and sub-millisecond relativistic terms limit absolute accuracy. See [Eastman et al. on time standards](https://arxiv.org/abs/1005.4415).

**Phase transfer.** Refitting WFI09 alone gives 1.681396 ± 0.003132 h. The signed WFI08 phase difference at the early epoch mean is −0.327 cycles. Propagating the WFI09 fit gives 0.333 cycles of uncertainty. Combining with 0.012 cycles from WFI08 gives 0.334 cycles. Half-hour and two-hour deletion tests give 0.363 and 0.377 cycles. The old point prediction missed. That discrepancy is compatible with propagated uncertainty, and the short baseline cannot establish phase coherence. These circular phase differences provide a scale check, not a calibrated Gaussian significance. [Phase calculations](phase_transfer.json)

### Correlated noise and missed cycles

At the original mean separation, the historical strict-mask peak differs from the primary by **+2.040 cycles**. It lies in the +2 family, with a residual displacement of 0.040 cycle. This is consistent with a change of alias. A different physical period is unnecessary to explain the displacement. The mechanism behind the shift remains unresolved.

We used an independent Matérn-3/2 Gaussian process and white term for each detector, one common sine and cosine, and separate intercepts and cubic position terms. For these equal-parameter period comparisons the BIC parameter penalties cancel. Correlation changes the likelihood. Merely changing N in the penalty cannot repair the likelihood.

| Extra cycles | BJD grid peak (h) | ln B₀,ₖ | Primary weight | Both 2.5 px | Strict mask |
| ---: | ---: | ---: | ---: | ---: | ---: |
| −2 | 1.703484 | 14.53 | <0.01% | <0.01% | 0.13% |
| −1 | 1.693929 | 4.87 | 0.65% | 0.17% | 1.41% |
| 0 | 1.684481 | 0 | **85.21%** | **71.08%** | 9.45% |
| +1 | 1.675138 | 1.80 | 14.12% | 28.74% | 30.34% |
| +2 | 1.665898 | 9.07 | 0.01% | 0.02% | **39.43%** |
| +3 | 1.656759 | 20.28 | <0.01% | <0.01% | 19.24% |

Positive ln B favors the primary extraction's zero-cycle family. The primary odds against +1 are about 6:1. The leading peak has a conditional period SD of 0.000107 h. Alias uncertainty exceeds that width. Weights are conditional on a single sine, six equal-prior frequency windows and the stated noise priors. They cannot be interpreted as discovery, classification or uniqueness probabilities. The upper edge still carries significant weight under the strict mask, so the six-window truncation matters there. The previous two-frequency predictive result still stands. This analysis does not identify the physical origin of the additional residual structure.

Each window spans one inverse epoch separation, integrated by an 81-point trapezoid. At each frequency we marginalized two common Gaussian coefficients (SD 4 pp) analytically and projected out detector-specific nuisance coefficients with a common flat measure. Noise priors give equal mass to log-spaced grid nodes per detector, using 49 white scales from 0.32–6 pp, seven correlated-to-white amplitude ratios from 0.03–3 and seven timescales from 0.035–3 h. To bound computation we omitted combinations more than 27 log units below each detector's own profile maximum. Widening the signal prior to 10 pp gave ln B₀,₁ = 1.798. Subsampling the hyperparameter grid gave 1.725. The mode periods are discrete grid coordinates. A direct joint covariance calculation at a test point reproduced the projected log integral within 6 × 10⁻⁹. [Model results](bayes.json) · [Numerical checks](verification.json)

## 4. Detector checks

| Diagnostic | WFI09 | WFI08 |
| --- | ---: | ---: |
| Semiamplitude with intercept alone | 2.183% | 2.304% |
| With cubic position terms | 2.189% | 2.319% |
| With additional Fourier terms and jitter | 2.175% | 2.319% |
| Largest absolute phase/position Fourier correlation | 0.033 | 0.139 |
| Residual correlation with guide-star major jitter | 0.037 | 0.226 |
| Visits with jump flags within 3 px, scheduled / used | 13 / 3 | 80 / 0 |
| Immediately preceding windows checked / scheduled | 567 / 579 | 215 / 216 |
| Incomplete preceding windows | 8 | 62 |
| Controls at the fundamental | 14 | 31 |
| Median vector amplitude at f, 2f, 3f (%) | 0.007, 0.017, 0.006 | 0.027, 0.053, 0.034 |

No persistence or saturation bits occurred in the target's 3 px radius. Removing the three additional WFI09 visits with jump flags gives 2.186%. In available prior 5 × 5 detector windows within 300 seconds, no unflagged peak exceeded 1.28 times the median target peak and no saturation bit was present. Earlier illumination outside these windows and flagged pixels remain unknown. Control stars show low, nonzero power. The WFI09 comparison uses its original 438 visits. These checks do not independently calibrate interpixel capacitance or exclude all persistence. WFI08's jitter correlation merits attention despite little amplitude change.

[Diagnostics](checks.json) · [WFI08 controls](controls_WFI08.csv) · [WFI09 controls](controls_WFI09.csv)

## 5. Archive and catalog receipts

The [26-row audit](catalogs.csv) identifies the queries, radii, retained counts, nearest entries, nominal separations in 0.11 arcsec pixels, period checks and receipt hashes. These rows include Gaia subtables and a second VSX interface. They are not 26 independent surveys. The underlying cone receipts are in `outputs/roman-lmc-pair-audit/20261212T120650Z/receipts/WFI09/`. We rechecked their hashes and propagated 175 of 237 Gaia positions in the 30″ cone from 2016.0 to 2026.9 using reported proper motions. The remaining 62 retain their catalog positions.

No known variable was returned within 2″ by the reviewed OGLE, Gaia variability, SIMBAD, VSX, MACHO, EROS-2 or ASAS-SN checks. The nearest Gaia variability summary entry is 13.33″ away. Two general Gaia and two VMC entries within 2″ coincide with bright neighbors. There is no target period to compare from these matches. We explicitly distinguish absent positions from unknown periods. For positive periods, the script tests P and 2P at the original three primary trial aliases using a half inverse-baseline frequency tolerance. The result is conditional on catalog coverage.

The MAST cone service timed out and the TAP geometry requests failed. We then queried [MAST ObsCore](https://mast.stsci.edu/vo-tap/api/v0.1/caom/) for image centers within ±0.35° in RA and ±0.12° in declination and checked the returned footprint polygons on the local tangent plane. None of 499 HST rows (92 distinct observation IDs) or 58 JWST rows (8 IDs) covered the position. This bounded search cannot exclude products centered outside the box or absent from the index. No HST or JWST pixel data entered the analysis. [Query log](mast_query.json) · [Footprint results](overlap.csv)

## 6. Prospective test and reproducibility

[The local preregistration](preregistration/WFI09-180283_20261212T142034Z.json) freezes the six BJD_TDB predictions, phase convention, illustrative epochs, quality requirements and decision rules before another epoch. [SHA-256](preregistration/SHA256SUMS) · Git commit `941be4a`. The local commit records the rules without providing an independent public timestamp. Retain all competing hypotheses and report the predicted phases before refitting. A long delay could make phase extrapolation uninformative even for an accurate new light curve.

The verified archive is `outputs/roman-lmc-180283-review/20261212T140500Z/`. All 12 stages have successful final entries. The SQLite log retains one failed timing attempt that disallowed predicted vectors and two failed MAST attempts. All 758 archived files passed SHA-256, integrity_check returned ok and the foreign-key check returned no rows. Peak sampled usage was about 384 MiB and 1.33 CPUs. The [runner](../../../../../scripts/run_roman_lmc_180283_review.sh) pins the original image and caps CPUs at 1.5, total memory plus swap at 2 GiB and numeric threads at one. Only the metadata and catalog stages need networking. Science inputs are read-only. The working volume is Docker-managed and export stages under the workspace's tmp directory.

To replay using the original local inputs, run from the repository root. A replay creates a separate timestamped record. Keep the committed predictions unchanged.

```bash
set -eu
run=$(date -u +%Y%m%dT%H%M%SZ)
for stage in metadata pixels timing dia calibrate scene colors noise checks catalogs freeze report
do
  bash scripts/run_roman_lmc_180283_review.sh "$stage" "$run"
done
bash scripts/archive_roman_lmc_180283_review.sh "$run"
bash scripts/run_roman_lmc_180283_review.sh inspect "$run" < src/roman_lmc_180283_review_verify.py > "tmp/roman-lmc-180283-review/$run/mirror.json"
bash scripts/run_roman_lmc_180283_review.sh inspect "$run" < src/roman_lmc_180283_review_plot.py > "tmp/roman-lmc-180283-review/$run/map.svg"
cd "outputs/roman-lmc-180283-review/$run"
shasum -a 256 --check --quiet SHA256SUMS
sqlite3 -readonly progress.sqlite3 'PRAGMA integrity_check; PRAGMA foreign_key_check;'
```

The [analysis](../../../../../src/roman_lmc_180283_review.py) is also archived as `analysis.py`. The [post-export check](../../../../../src/roman_lmc_180283_review_verify.py) and [plotter](../../../../../src/roman_lmc_180283_review_plot.py) read the sealed run. The report copies these two supplemental products separately. Store visit IDs as text. The clock's used flag denotes inclusion in the primary 698. Absolute times are Julian days, light time and ephemeris offsets are seconds, and angles are degrees. Control coefficients and semiamplitudes are relative percentages. Color columns use µJy and AB magnitudes. Blank fields mean no supported value. The kernel and map coefficients retain the original native image scale.
