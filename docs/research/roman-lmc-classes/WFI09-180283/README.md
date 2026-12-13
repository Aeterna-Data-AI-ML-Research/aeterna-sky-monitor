# WFI09-180283 • Period, colors and contamination

12 December 2026 · ICRS 80.2430716874°, −69.2294878773° · Dataset M PID 1018 and Dataset Q PID 1006

**Latest result.** The [direct centroid, joint color and GP tests](diagnostics/README.md) retain the approximately 1.68 h variable candidate. The two detectors' variable centroids differ by 0.177 ± 0.086 px, above the 0.10 px target. F062 returns at about 4σ, but F106 − F213 is only −0.690 ± 0.400 AB mag. Excluding 1–2 h GP timescales scarcely changes the ranking in the [barycentric timing review](review/README.md). Keep the [frozen phase predictions](review/preregistration/WFI09-180283_20261212T142034Z.json) for a new epoch. The tests below document the original search and follow-up.

[Joint period scan and phase folds](joint/joint.svg) · [Visit ledger](joint/visits.csv) · [Original waveform tests](waveform.csv) · [All 19 Dataset Q cutouts](q_photometry.csv)

![Odd and even WFI09 cycles and the WFI08 frequency scan](waveform.svg)

## Does alternate-cycle depth change?

The trial period P was fixed at 1.6776360671482182 h from the original WFI09 search. Its digits identify a grid point. The 438 scheduled visits and 141 other WFI09 visits have disjoint IDs, with 434 and 135 usable respectively. They interleave the same 21.2-hour interval. The 216 earlier WFI08 visits occupy a separate epoch.

For the short waveform, each regression includes an intercept, a cubic in fractional detector x and y, and sine and cosine at 1/P and 2/P. The longer waveform adds 1/(2P) and 3/(2P), allowing alternate cycles to differ. Positive ΔBIC = BIC(2P) − BIC(P) favors the short waveform. This comparison uses identical rows and an independent, constant-variance residual likelihood. Correlation and prior selection limit the interpretation of BIC.

| Flux series | Visits | ΔBIC | Odd minus even flux, percentage points |
| --- | ---: | ---: | ---: |
| Original WFI09 aperture, new regression | 434 | +21.17 | −0.058 |
| Original WFI09 joint PSF | 434 | +22.16 | −0.123 |
| Later half, aperture | 218 | +18.19 | −0.232 |
| Extra WFI09 visits, aperture | 135 | +17.35 | Too few separate troughs |
| All WFI09, aperture | 569 | **+21.32** | **−0.032** |

The table includes overlapping reductions. Do not sum the rows. We also reproduced the original search statistic (+20.39 after sign conversion), which used a different normalization, minimum definition and no pixel-phase terms. The older +10.69 comparison added only one subharmonic. Refining the period within the WFI09 frequency peak gives 1.68178 h and +21.36 with the present model.

We froze the phase of minimum from the first 219 scheduled visits. Each trough needed two points within ±0.12 cycles. We averaged residuals within each trough after subtracting the fitted common waveform, then compared seven even and six odd troughs with equal weight per trough. The approximate Welch 95% interval is **−0.591 to +0.527 percentage points**. Windows of ±0.08 and ±0.16 cycles gave −0.036 and −0.069 pp. Shared fit uncertainty and correlation between troughs are not included. The figure shows medians of bins containing at least three visits, with a small display offset between parities.

### What could this test miss?

We injected alternating Gaussian minima into flux residuals grouped by cycle, using 4,096 seeded sign patterns and both parity assignments at the actual times. Each minimum changed by half the listed difference, in opposite directions. The diagnostic counted ΔBIC below −10. These are conditional light-curve simulations, with no additional native-pixel injections in this particular test.

| Difference between minima | Width σ = 0.06 cycle | Width σ = 0.12 cycle |
| --- | ---: | ---: |
| 0 pp | 0% | 0% |
| 0.5 pp | 1.0% | 3.9% |
| 1.0 pp | 8.6% | 48.0% |
| 1.5 pp | 37.2% | 97.5% |
| 2.0 pp | 77.3% | 100% |

The data disfavor strongly alternating depths. Nearly equal-depth or narrow eclipses, contact binaries and ellipsoidal variation remain possible. A single wave is a useful description, but this test cannot distinguish rotation from pulsation. At the joint period the corresponding alternating-term penalty is +21.80 ΔBIC.

## Could a neighbor account for the wave?

We required clean target aperture pixels and measured the bright neighbors' wings at 2–4.5 px. The comparison below uses the same accepted visits within each column. Values are signed semiamplitudes in percent of the corresponding baseline at the discovery phase.

| Measurement | Later half, 214 | Extra visits, 135 |
| --- | ---: | ---: |
| Original 3 px aperture | 1.889% | 2.115% |
| 2.5 px aperture with sky masked within 6 px of both neighbors | 1.823% | 2.036% |
| Add neighbor-wing flux, core flag counts and background terms | 1.809% | 2.035% |
| Exclude all target and sky pixels within 8 px of either neighbor | 1.610% | 2.230% |
| Lower versus higher neighbor mask count | 1.760 / 1.889% | 2.142 / 2.025% |

The split uses a threshold of four invalid pixels across both neighbor cores from the training sample. The one-hour block sign test for the 8 px exclusion gave 0.00391 and 0.00316. The smaller effective aperture can change the flux scale. In the [matched-visit refit](joint/README.md#how-much-does-the-neighbor-mask-matter), the 8 px mask reduces amplitude divided by its block uncertainty from 21.1 to 7.3 on WFI09 and from 20.0 to 4.1 on WFI08. Period precision deteriorates on both detectors. The linear injection below does not test nonlinear or saturated variability.

We separately injected sinusoidal flux into the native pixels using an empirical PSF from 11 comparison stars and the discovery-half median scene fluxes. We retained the actual masks and repeated the sky and aperture fit. A 2% target modulation returned 1.983 and 1.981 pp. A 10% modulation of the nearer bright neighbor contributed 0.171 and 0.168 pp. The second contributed less than 0.004 pp in absolute value. These numbers describe the model's response. The PSF has finite wing support, and this test cannot rule out unmodeled scattering or an unresolved companion. The previous audit found only one extra exposure with both bright cores entirely clean.

## What changed on WFI08?

The earlier aperture pipeline divided each visit by an estimated PSF throughput. We exactly reproduced all 136 archived rates. Throughput ranged from 0.348 to 0.541. Undoing this correction reproduced ordinary 3 px fluxes to floating-point precision and reduced the standard deviation divided by the median from **11.21% to 2.01%**. This test isolates sensitivity to the PSF correction. Absolute aperture losses remain uncertain.

We verified 216 earlier cutouts and used 129 with the stricter 2.5 px aperture. A WFI08-only search of 400 grid frequencies over 0.450–3.974 h picked **1.689 h** with 2.317 ± 0.107% semiamplitude conditional on that grid point. Other aperture choices picked 1.689–1.703 h. The maximum-over-grid sign test gave 2/16,384 for half-hour blocks and 2/128 for hour blocks. This conditional test omits selection of the star and photometry variants. The usable span is only 6.76 hours.

The [continuous single-sine refit](joint/epochs.csv) gives **1.6922 ± 0.0195 h and 2.316 ± 0.116%** on WFI08, compared with **1.6814 ± 0.0031 h and 2.191 ± 0.103%** on WFI09. The uncertainties describe variation within each peak when deleting one hour at a time. They omit the ambiguity across cycle counts. The old 1.677636 h trial and the rounded WFI08 grid period of 1.689 h accumulate a difference of 1.155 cycles over 288 h.

At the fixed WFI09 period, fitting a WFI08 phase on the first 60 usable points predicted a 2.41% signal in the remaining 69. Their phase offset was 0.003 cycles. Only four one-hour blocks were available for this check (one-sided p = 0.0625). The combined WFI08 pixel map peaks at the target. The later half alone peaks one pixel away. None of the 31 nearby comparison apertures had a projected amplitude exceeding 0.57% in absolute value.

**The original point estimate missed the early phase.** The earlier WFI08 phase is +0.272 cycles from the original prediction and −0.289 cycles from the WFI09-only refined prediction. Deleting WFI09 time blocks of 0.5–2 hours gives a period jackknife scale of 7.9–10.1 seconds and an extrapolated phase scale of 0.23–0.30 cycles over the roughly 12-day gap. Thus phase drift is plausible from period uncertainty alone. Allowing a new phase in WFI08 tests recurrence of a timescale. It does not verify one precise ephemeris across epochs. The [midpoint timing analysis](review/README.md) subsequently measured a −0.327-cycle difference with a propagated uncertainty of 0.334 cycles.

## Which colors belong to the target?

We checked the official Q visit list, product, start time, checksum and WCS for 19 cached 241 × 241 cutouts across all eight bands. We forced both bright Gaia neighbors into the local fit before estimating the 3 px aperture flux. Five measurements across three bands exceeded 3σ. Eight other measurements are upper limits and six have masked cores. The same-product comparison uses the visits selected in the prior archive to avoid choosing more favorable detections.

| Filter | Visit suffix | AB magnitude | Uncertainty |
| --- | --- | ---: | ---: |
| F062 | 02040 | 20.804 | 0.241 |
| F129 | 04001 | 21.153 | 0.279 |
| F184 | 06032 | 21.334 | 0.351 |

F062 − F129 = **−0.349 ± 0.369 mag**, F062 − F184 = **−0.529 ± 0.426 mag**, and F129 − F184 = **−0.181 ± 0.449 mag**. Errors use quadrature without covariance. The measurements were taken at different times and are not dereddened. The colors share bands, and the apertures have substantial modeling uncertainties. F062 has a high full-scene residual statistic of 60.6. F213, formerly reported as a detection, now gives a 3σ upper limit of 29.29 µJy. Even F062 − F184 lies only 1.24σ from zero. The blue central values cannot establish a δ Scuti classification.

We reused the verified direct Gaia DR3 and VISTA VMC cone responses from the [pair audit](../PAIR_AUDIT.md). The two nearest Gaia entries have BP−RP of 1.075 and 1.222 mag at 0.940″ and 1.154″. The nearest VMC entries are 0.847″ and 1.091″ away from 180283, but only 0.149″ and 0.063″ from those Gaia neighbors. No Gaia or VMC color was assigned to the target.

## Reproduction and evidence

The closed run is `outputs/roman-lmc-180283/20261212T125935Z/`. The dataset uses the previous pair audit, archived class-search arrays, phase follow-up products and local cutouts. No fresh images or catalog queries were needed. The runner mounts inputs read-only, disables network access, pins the existing Docker digest, limits CPU to 1.5 cores and memory plus swap to 2 GiB, and uses one numerical thread. Live writes use a Docker volume. The export stages files under the workspace's `tmp/` and verifies SHA-256 before moving them.

```bash
set -eu
run=$(date -u +%Y%m%dT%H%M%SZ)
for step in colors symmetry masks transfer early throughput scan report
do
  bash scripts/run_roman_lmc_180283.sh "$step" "$run"
done
bash scripts/archive_roman_lmc_180283.sh "$run"
cd "outputs/roman-lmc-180283/$run"
shasum -a 256 --check --quiet SHA256SUMS
sqlite3 -readonly progress.sqlite3 'PRAGMA integrity_check; PRAGMA foreign_key_check;'
```

The main diagnostics are `symmetry.json`, `sensitivity.json`, `colors.json`, `masks.json`, `throughput.json`, `transfer.json`, `scan.json` and `early.json`. The Q table uses UTC, microjanskys, AB magnitudes, a dimensionless fit statistic and the source stamp hash. Blank fields mean masked, inapplicable or unavailable. A missing full-scene statistic indicates a fallback fit. The waveform CSV lists visit counts, semiamplitude in percent, BIC differences, numbers of distinct minima and percentage-point differences. Blank parity estimates mean fewer than two usable troughs on at least one side.

**Next observation.** Obtain a longer sequence spanning a separate epoch with well-measured neighbors and contemporaneous blue and infrared photometry. Test a fixed period with its propagated phase uncertainty before revising the classification.
