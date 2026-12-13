# WFI09-180283 • Does one period connect the two Roman epochs?

12 December 2026 · ICRS 80.2430716874°, −69.2294878773° · Dataset M, PID 1018, F146

**Update.** The [BJD_TDB and correlated-noise analysis](../review/README.md) supersedes the timing interpretation here. Its primary fit favors 1.68448 h over the next cycle count by about 6 to 1. The WFI08 centroid is outside the adopted localization threshold. The UTC results below remain available for comparison.

**The two detectors support a repeating signal near 1.68 hours. The number of cycles between epochs remains uncertain.** One sinusoid with a period of **1.68448 h** and a semiamplitude of **2.22%** describes the primary extraction. Removing more pixels near the two bright neighbors changes the favored cycle count. The evidence supports a high-priority short-period variable candidate. It leaves the precise ephemeris, stellar class, multiplicity of modes and novelty open.

[Visit ledger](visits.csv) · [Folded measurements](phase.csv) · [Epoch fits](epochs.csv) · [Predictions](comparison.csv) · [Earlier waveform and color tests](../README.md)

![The joint period scan shows several narrow minima. The two panels below fold WFI08 and WFI09 on the same fitted phase at 1.68448 hours.](joint.svg)

## Which observations count?

The [ledger](visits.csv) checks each visit ID and UTC start against the official Dataset M list. The three input sets are disjoint and cover the 795 scheduled visits exactly once. The matched sample requires valid fluxes for all three aperture extractions.

| Input | Scheduled | Primary | Matched masks | Use in the prediction check |
| --- | ---: | ---: | ---: | --- |
| WFI08, 17 Nov | 216 | 129 | 129 | Earlier epoch, fit |
| WFI09, 29–30 Nov, original search | 438 | 434 | 430 | Fit, including 216 first-half and 218 second-half measurements |
| WFI09, 29–30 Nov, additional | 141 | 135 | 135 | Withheld from prediction fits |
| Total | 795 | **698** | **694** | 563 fit and 135 predicted for the primary extraction |

The 569 WFI09 measurements **include** the 135 additional visits. Both WFI09 sets sample the same 21.2-hour interval. WFI08 supplies a different detector and epoch, spanning 6.76 usable hours. The earlier throughput comparison used 136 WFI08 measurements with a different aperture. The joint analysis uses 129 stricter measurements. All three sets had already been inspected. The prediction check is retrospective and cannot serve as a blind replication.

Times are hours from 2026-11-29 23:24:38.435 UTC, using visit starts. The full usable span is 316.266 h, the empty interval is 288.304 h and the mean observing times differ by 302.009 h. Exposure midpoint and barycentric timing corrections remain outstanding for a precision ephemeris.

## Do the two period estimates disagree?

The historical values were search grid points. For periods in hours, the accumulated difference in cycles is `Δt × |1/P₁ − 1/P₂|`. At 288 h the rounded 1.677636 and 1.689 h give **1.155 cycles**. The stored values 1.6776360671 and 1.6889090972 h give 1.146 cycles at 288 h and 1.202 cycles between epoch means. The fractional offset in period is about 0.67%.

At those fixed grid points, we reproduced the old amplitudes and estimated conditional standard errors. WFI09 gives 2.186 ± 0.099% with the first harmonic included, and WFI08 gives 2.317 ± 0.107% with one sine. A fixed grid point has no fitted period error. We instead refitted the frequency continuously with the same single-sine model on each detector.

| Detector | Free period (h) | Semiamplitude (%) | Residual scatter (pp) | Amplitude / SE |
| --- | ---: | ---: | ---: | ---: |
| WFI09 | 1.68141 ± 0.00313 | 2.191 ± 0.103 | 1.029 | 21.3 |
| WFI08 | 1.69221 ± 0.01953 | 2.316 ± 0.116 | 0.849 | 20.0 |

The difference is about 0.55 combined standard errors if the epoch errors are independent. Each uncertainty is a local leave-one-block-out jackknife scale with contiguous one-hour bins starting at the first usable visit in that epoch. There are only seven WFI08 bins and 22 WFI09 bins. Changing the bin width to 0.5 and 2 h gives WFI08 period errors of 0.0163 and 0.0281 h, respectively. These are estimates within a peak and omit ambiguity between peaks.

## Can a single cycle count connect the epochs?

We fit a common sine and cosine at each trial frequency with separate intercepts and nine cubic position terms for each detector. We express flux relative to each detector median. Each detector receives a fixed inverse-variance weight from its separately fitted residual scatter. The search spans 0.45–6 h with a frequency step of 1/(40 × total span), followed by local refinement of the 40 highest peaks. Single-epoch searches use 1/(50 × epoch span). ΔBIC means alternative minus reference, using weighted residual sums of squares plus the change in parameter count times ln N. Serial correlation and estimated noise scales make these comparisons approximate.

| [Primary period](aliases_primary.csv) (h) | Extra cycles between epoch means | ΔBIC vs best | Sampling window modulus |
| ---: | ---: | ---: | ---: |
| **1.684481** | 0 | 0 | 1.000 |
| 1.675132 | +1.001 | +8.11 | 0.994 |
| 1.693936 | −1.001 | +28.38 | 0.994 |
| 1.665886 | +2.001 | +51.81 | 0.975 |

The gap makes adjacent cycle counts look very similar at the actual observation times. The first competitor differs by 0.07952 cycles/day. The ±1 cycle/day alternatives fit poorly, with local Δχ² above 1,490 on either side. The original 1.677636 h trial held exactly fixed gives Δχ² of 728.61. Refinement in its neighborhood finds the 1.675132 h competitor. See the [sampling diagnostics](joint.json) and [background on periodogram aliases](https://arxiv.org/abs/1703.09824).

We added randomly sign-flipped time blocks of the measured residuals to the best common sine and searched again within ±0.04 cycles/h. With 0.5, 1 and 2 h blocks, **1,963, 1,947 and 1,836 of 2,048** trials recovered the same cycle count, respectively. The one-hour simulation gives **1.68448 ± 0.00010 h conditional on that peak**. This measures repeatability under the fitted model. It does not include extraction choices or give a posterior probability that the cycle count is correct.

The original WFI09 phase prediction missed WFI08 by +0.272 cycles, and the WFI09-only refinement missed by −0.289 cycles. The joint fit uses both epochs to select the frequency, so its close phase agreement cannot independently establish coherence. The [subsequent phase test](../review/phase_transfer.json) finds agreement within the propagated timing uncertainty.

## How much does the neighbor mask matter?

WFI09 uses a 3 px primary aperture. WFI08 uses 2.5 px with sky pixels within 6 px of either bright neighbor removed. For the strict test we use 2.5 px and exclude **both source and sky pixels** within 8 px of either neighbor. These comparisons use exactly the same visits within each detector.

| Detector and extraction | N | Free period (h) | Semiamplitude (%) | Amplitude / SE | Residual scatter (pp) |
| --- | ---: | ---: | ---: | ---: | ---: |
| WFI09, matched primary | 565 | 1.6815 ± 0.0032 | 2.18 ± 0.10 | 21.1 | 1.03 |
| WFI09, 2.5 px | 565 | 1.6803 ± 0.0024 | 2.11 ± 0.10 | 21.1 | 0.92 |
| WFI09, strict | 565 | 1.6654 ± 0.0088 | 2.20 ± 0.30 | 7.3 | 3.82 |
| WFI08, matched primary / 2.5 px | 129 | 1.6922 ± 0.0195 | 2.32 ± 0.12 | 20.0 | 0.85 |
| WFI08, strict | 129 | 1.7593 ± 0.1137 | 2.32 ± 0.56 | 4.1 | 3.59 |

The matched primary joint fit gives 1.68448 h. Using [2.5 px on both detectors](aliases_r25.csv) gives 1.68445 h with a +4.35 ΔBIC runner-up. Omitting the position terms gives 1.68451 h. The [strict mask](aliases_exclude8.csv) favors 1.66553 h, followed by 1.67479 h (+0.79) and 1.65638 h (+1.85). Its 1.68415 h peak is fourth (+4.13). Similar amplitudes coexist with much poorer period precision. Amplitude / SE is a local sensitivity measure, not a search-wide significance.

The [native-pixel test](../README.md#could-a-neighbor-account-for-the-wave) transferred only 0.171 and 0.168 percentage points (pp) from a 10% sinusoidal modulation of the nearer neighbor on two WFI09 subsets. Simple linear contamination looks too small to explain the observed wave. The finite PSF, loss of aperture area, saturation, nonlinear effects and unresolved companions limit that conclusion.

## Is there a second mode?

Relative to a single common sine, giving each detector its own amplitude costs +5.48 ΔBIC. Free amplitudes and phases at one frequency cost +10.64. Separate frequencies, phases and amplitudes cost +16.19. These [fits](models.json) support using one period as a working model.

A different hypothesis allows **two simultaneous frequencies** on both detectors. We searched 187,578 pairs within ±0.05 cycles/h of the best single frequency, separated by more than 1/total span, then refined the best eight grid seeds. The pair 1.71382 and 1.62892 h improved the full-data fit by 24.01 BIC units. Its 32.9-hour beat exceeds either observing window. The unrefined grid preferred 1.70399 and 1.61111 h. The strict mask penalizes the two-frequency model by 15.04 BIC units.

In a [conditional null test](nulls.json), 512 residual sign-flip draws per block width repeated both grid searches under the single sine. The primary grid gain gave corrected tail fractions of 0.0039, 0.0039 and 0.0214 for 0.5, 1 and 2 h blocks. This test covers that local grid only. It omits continuous refinement, target selection and photometry selection. The residual structure warrants follow-up.

We then excluded all 135 extra WFI09 visits from normalization, noise estimation, frequency selection and regression. All predictions use coefficients fitted on the other visits. The [per-visit errors](witness_primary.csv) are observed minus predicted flux.

| [Prediction RMS](comparison.csv) in pp | One sine | Two frequencies | Linearly varying WFI09 sine and cosine coefficients |
| --- | ---: | ---: | ---: |
| Primary | **1.018** | 1.053 | 1.072 |
| Both 2.5 px | **0.921** | 0.954 | 0.992 |
| Strict mask | **4.077** | 4.137 | 4.109 |

The pair improved squared errors in only 10 of 20 primary test blocks. The [prediction comparison](prediction.json) gives no reliable evidence that two frequencies predict better. A second pulsation mode remains unverified.

## What can be claimed?

- **Binary symmetry.** At the original WFI09 trial, ΔBIC(2P − P) is +21.32 and odd minus even residual flux is −0.032 pp (approximate 95% interval −0.591 to +0.527 pp). At the joint period, adding the two alternating terms to a common two-harmonic waveform gives +21.80. These tests disfavor strong alternating minima. They retain nearly equal-depth eclipses, contact systems, ellipsoidal modulation, rotation and pulsation as possibilities.
- **Colors.** [Dataset Q](colors.csv) gives F062 − F184 = −0.529 ± 0.426 AB mag (1.24σ from zero) and F062 − F129 = −0.349 ± 0.369 AB mag. We added magnitude errors in quadrature assuming zero covariance. The colors share a band, observations occurred at different phases, and extinction is unmodeled. The evidence is insufficient for a δ Scuti classification.
- **Novelty.** The [catalog audit](../../PAIR_AUDIT.md) found no matching known variable within 2″ in the catalogs searched. This run used existing files only. No subtype, discovery priority or new catalog identification is claimed.

**Decisive follow-up.** Freeze the competing frequencies and phase predictions before measuring another epoch. Use exposure midpoints corrected to the solar system barycenter, a cadence that separates the predicted phases, unsaturated neighbor measurements and a longer baseline within one epoch to test the proposed beat. Compare predictions before refitting.

## Data and replay

The [analysis](../../../../../src/roman_lmc_180283_joint.py) ran offline with the [Docker runner](../../../../../scripts/run_roman_lmc_180283_joint.sh) and [archive script](../../../../../scripts/archive_roman_lmc_180283_joint.sh). The runner pins the project image, mounts the inputs read-only, gives the container 1.5 CPUs and 2 GiB including swap, and uses a single numerical thread. Its input mounts identify the exact archived class search, pair audit, previous 180283 run, phase-follow-up cutouts and Dataset M schedule. The replay requires those local inputs.

The archive is `outputs/roman-lmc-180283-joint/20261212T131435Z/`. The SQLite ledger retains the initial failed joint stage from a nested field lookup and the corrected retry. The model stage was rerun to correct a unit label. All seven stages have successful final entries. SHA-256 checks passed for all 30 archived files. SQLite integrity and foreign keys passed. The accelerated search matched direct least squares at five test frequencies and recovered a noiseless 0.647 cycles/h synthetic signal with semiamplitude √5% on the actual timestamps. This checks the implementation only.

```bash
set -eu
run=$(date -u +%Y%m%dT%H%M%SZ)
for stage in prepare epochs joint modes nulls predict report
do
  bash scripts/run_roman_lmc_180283_joint.sh "$stage" "$run"
done
bash scripts/archive_roman_lmc_180283_joint.sh "$run"
cd "outputs/roman-lmc-180283-joint/$run"
shasum -a 256 --check --quiet SHA256SUMS
sqlite3 -readonly progress.sqlite3 'PRAGMA integrity_check; PRAGMA foreign_key_check;'
```

Read visit IDs as text to preserve leading zeros. In the ledger, `first`, `second`, `extra` and `early` identify the cohorts above. Coordinates x and y are local pixel positions relative to a stamp centered near (16, 16). The three flux columns retain the reduction's aperture sums in instrumental units, for relative photometry only. A blank is an unavailable measurement. Binary flags mark primary acceptance and the common mask sample. In the fold, zero phase is fitted maximum, flux and model are percent of the detector median after subtraction of fitted instrumental terms, and residuals are percentage points. In epoch tables, `paired` means matched primary and `plain` means primary without position terms. Alias tables report frequency in cycles/h, offset in cycles/day, relative cycles across mean times, dimensionless weighted χ², ΔBIC and window modulus. The JSON results retain unrounded values and resampling counts.
