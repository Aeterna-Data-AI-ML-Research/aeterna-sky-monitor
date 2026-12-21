# Sprint 9 · Where the 4.2-hour signal comes from

**WFI09-2986 has a localized brightness cycle near 4.2 hours. Its physical cause remains open.** Both empirical PSFs place the changing light close to the target. Four modeled neighbors together could explain at most 2.59% of its 4.2 h semiamplitude under the linear test. The empirical waveform predicts the later WFI09 visits better than the primary contact model. A binary with similar eclipses remains viable.

This is a follow-up to [Sprint 8](ROMAN_LMC_SPRINT8.md) at fixed 4.2 h and 8.4 h periods. The periods were chosen after examining these observations. The development and holdout visits are disjoint, but neither the period selection nor this comparison is a new blind discovery test. No production threshold, tier or archived receipt changed.

## Phased images and neighbor tests

For source 2986 in the WFI09 fresh field (ICRS 80.19952655394724°, −69.1455055942107°), replay the original 3 px extraction on the 402 eligible Dataset M F146 visits. Each header and stamp must match the Sprint 8 input digests. Register using local references, apply the archived ensemble gain, preserve ERR weights and reject flagged pixels. Reproduce the earlier aperture rates to relative tolerance 10⁻⁵. Include the extra peak found by Sprint 6 in the simultaneous scene. It was absent from the original subtraction.

| WFI09 window | Visits | 4.2 h amplitude S/N | Variable minus static radius (px) | Largest combined leakage | 8.4 h amplitude S/N |
|---|---:|---:|---:|---:|---:|
| Discovery | 208 | 25.1 / 26.3 | 0.077 / 0.096 | 2.40% | 0.24 / 0.44 |
| Holdout | 194 | 43.4 / 36.1 | 0.043 / 0.039 | 2.59% | 1.45 / 1.06 |
| Combined | 402 | 68.7 / 61.7 | 0.010 / 0.029 | 1.62% | 1.41 / 1.28 |

Pairs give PSF1 then PSF2. The combined 4.2 h semiamplitudes were 20.98 and 20.91 percentage points (pp) of the fitted static flux. Offsets were (−0.010 ± 0.033, −0.000 ± 0.023) and (−0.024 ± 0.032, +0.016 ± 0.020) px. The diagonal two-axis consistency p-values were 0.951 and 0.551. No significant directed shift toward any neighbor occurred at 4.2 h. Deleting one occupied half-hour block at a time left all radii below 0.140 px. The largest alternate-PSF centered injection bias was 0.021 px. These are selected localization diagnostics. They do not complete the full verification protocol.

Solve simultaneously for cosine and sine at 8.4, 4.2 and 2.1 h plus a constant. This separates the orbital fundamental from its first harmonic. The 19 × 19 registered images are for inspection. Centroids come from native first-order target PSF derivatives fitted with four neighbors and a sky plane, then projected onto the variable component relative to the static centroid. The amplitude S/N divides the fitted quadrature norm by the largest principal standard error of the 30-minute delete-block jackknife. Treat ratios below 4 as insufficient for centroid interpretation. Numerical offsets and leakage fractions at 8.4 h in the machine tables are unstable divisions by a weak amplitude. They cannot identify a sky position or exclude a binary.

For each neighbor, pass both empirical PSF perturbations through the linear aperture operator at each pointing. Bound the neighbor quadrature amplitude by its measured norm plus the 95% two-dimensional Gaussian ellipse radius along its largest error direction. Multiply by the larger of the maximum single-visit response and the spectral norm of the harmonic transfer. Add leakage from static light and the other modeled frequencies through the varying masks. Sum absolute contributions. These are conditional stress estimates, not simultaneous 95% confidence bounds on all contamination.

| Neighbor | Distance (px) | Largest contribution relative to 4.2 h amplitude |
|---|---:|---:|
| 3009 | 8.83 | 0.31% |
| 2954 | 8.71 | 0.52% |
| 2945 | 6.72 | 0.28% |
| Additional discovery-stack peak | 7.28 | 1.65% |

Individual maxima need not occur together. The test does not exclude unresolved blends, nonlinear detector responses or sources outside the modeled scene. The independent Q images enter the timing comparison only. This run does not tie Q and M centroids across detectors.

## Predicting the light curves

Fit only the 208 discovery visits. Keep model parameters fixed and remove one mean from observed and predicted fluxes per comparison window. For Q normalize each filter to its median and compare both observing sequences together. Errors below are RMS in pp. Lower is better.

| Template | M discovery | M holdout | Q F146 · 46 visits | Seven other Q bands · 302 visits |
|---|---:|---:|---:|---:|
| Constant | 15.50 | 15.12 | 14.02 | 14.28 |
| 4.2 h sinusoid | 4.05 | 4.15 | 6.70 | 11.21 |
| 4.2 h two-harmonic wave | 2.51 | 2.55 | 3.95 | 10.57 |
| 4.2 h three-harmonic wave | 2.41 | 2.46 | 3.76 | 10.48 |
| 8.4 h first-contact model | 2.44 | 3.02 | 4.73 | 10.60 |
| 8.4 h identical components | 2.81 | 2.84 | 3.48 | — |

The primary contact model and the three-harmonic wave differ by 0.56 pp on M holdout. A paired 10,000-draw half-hour block bootstrap gives a conditional 95% interval of 0.12–0.92 pp for the contact model's excess RMS. It holds the fitted models fixed. It does not include period selection, training uncertainty or the full range of physical binary models. The earlier F146 sequences favor the identical-component sensitivity fit. Their short duration and the uncertain cycle count across the gap limit that comparison.

The pulsation proxy is a Fourier waveform, which can also describe orbital modulation. The contact template integrates two synchronous Roche surfaces at first contact on a circular orbit. It uses a convex projected silhouette for eclipses, linear limb darkening of 0.4, gravity exponents of 0 or 0.25 and constant dilution of 0–20%. Search mass ratios 0.15, 0.25, 0.4, 0.6, 0.8 and 1, inclinations 42°–90° in 4° steps with local 0.5° refinement, then refine phase, relative surface brightness and dilution. Rechecking the selected model on a finer surface mesh changed the discovery waveform by 0.032 pp RMS. The primary brightness ratio reached the 1.35 grid edge. Widening the range from 0.65–1.35 to 0.45–1.8 left holdout RMS near 3.02 pp. No fit includes starspots, irradiation, a deep common envelope or a wavelength-specific atmosphere. Template parameters are not measurements of stellar masses or inclination.

A six-harmonic orbital fit compares the two minima at the phase chosen on discovery. Within ±0.06 orbital cycles, the discovery window samples one minimum 55 times and the other zero times. The holdout samples each 22 times but spans only 7.95 h, less than one orbit. The signed holdout difference is −0.77 pp with conditional 30- and 60-minute cluster errors of 0.40 and 0.27 pp. This sensitivity to block width and the lack of repeated pairs prevent a secure alternating-depth claim. Several consecutive orbits with both minima covered would discriminate more effectively.

## Replay and archive

Run `bash scripts/run_roman_lmc_sprint9.sh` from the project root. The [launcher](../../scripts/run_roman_lmc_sprint9.sh) and [analysis](../../src/roman_lmc_sprint9.py) reuse the cached Sprint 6–8 tar inputs and the sealed Sprint 6 scene. No downloads. Docker runs with the pinned Roman image, network disabled, read-only root, 1.5 CPUs, 2 GiB memory including swap, one numerical thread and seed 20261213.

Run `20261218T145904Z-sprint9` is under `outputs/roman-verification/`. See `diagnostics.svg`, `localization.csv`, `leakage.csv`, `model_rms.csv`, `parameters.json`, `sensitivity.json`, `predictions.csv`, `progress.sqlite3` and `SHA256SUMS`. The `phased_images.npz` arrays contain the constant, then cosine and sine for 8.4, 4.2 and 2.1 h, in that order. The launcher verifies the input and output manifests, SQLite integrity, foreign keys, all seven jobs, the batch ID and a single source code digest before archiving.

