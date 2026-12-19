# An Uncataloged 4.20-Hour Variable on Nancy Grace Roman Space Telescope Detector WFI09

**Moran Zavdi** · Independent Researcher, Tel Aviv, Israel · ORCID [0009-0006-0494-9741](https://orcid.org/0009-0006-0494-9741)

**Keywords** · Variable stars — Eclipsing binaries — Large Magellanic Cloud — Space telescopes — Time series analysis — Photometry

## Abstract

WFI09-2986 is an uncataloged ~22.5-mag variable at ICRS (α, δ) = (80.199527°, −69.145506°), Epoch 2026.91, in the Roman Space Telescope Large Magellanic Cloud commissioning field (Program 1018, Dataset M). Across 522 usable WFI09/F146 visits spanning 21.206 hours (BJD_TDB), the star shows a 4.1984 ± 0.0032 h cycle with semiamplitude 21.05 ± 0.16% (129.4σ) and peak-to-trough dips of about 23–25%. Combined native-pixel localization on those 522 visits places the changing light 0.022 px from the target on PSF1 (2D p = 0.540) and 0.029 px on PSF2 (p = 0.248), with 0 neighbor flags and modeled leakage ≤ 1.14% of the target semiamplitude. Alternating eclipse depths at twice the period are not established (p = 0.867). Eight-band photometry gives V₀ = 22.10 mag, I₀ = 21.88 mag and A_V = 0.22 mag, which is fainter than the standard LMC δ Scuti ridges and leaves an 8.40 h equal-depth contact binary open. Stage 6 of the sealed v2026.2.3 receipt for run `20261219T092152Z-2986-regrade` is PASS: 0 variable matches across 25 catalogs within 5.0″, nearest catalog source 1.74″. The receipt assigns **TIER_3_EXPLORATORY**, with `publication_ready: false`. Persistence coverage is 94.36%. All timing is on a single detector. Independent confirmation on future Roman epochs remains required.

## 1. Target and field

WFI09-2986 was identified in a blind offline search of native-pixel Roman Wide Field Instrument (WFI) photometry on detector WFI09. The ICRS position is right ascension 80.199527° (05h 20m 47.89s) and declination −69.145506° (−69° 08′ 43.8″) at Epoch 2026.91. The field is the Large Magellanic Cloud commissioning campaign of Program 1018, Dataset M, through the F146 filter.

The source is faint. Dataset Q eight-band aperture photometry measures F062 = 22.49 mag and F146 = 22.99 mag (AB), consistent with the ~22.5-mag working description. No published variable-star catalog currently associates a counterpart at this position (Section 6).

This article reports the sealed verification receipt for run `20261219T092152Z-2986-regrade` (policy v2026.2.3, schema 2026.2) together with the Sprint 11–13 follow-up that supplied the 522-visit localization, the odd-harmonic eclipse test, and the eight-band class comparison. Those later measurements did not change the assigned tier.

## 2. Observations

The combined F146 series uses 522 unique WFI09 visits on barycentric dynamical time (BJD_TDB). The span is 21.206 hours. Sprint 8 supplied 402 eligible visits. Sprint 11 and Sprint 12 added previously unused late-sequence cutouts after header-digest checks, bringing the total to 522 usable measurements (402 from the earlier extraction plus 120 reconstructed from calibrated stamps).

| Cohort | Attempted | Used |
| --- | ---: | ---: |
| Sprint 8 | 438 | 402 |
| Sprint 11 | 31 | 27 |
| Sprint 12 previously measured | 70 | 58 |
| Sprint 12 new | 40 | 35 |
| Total | 579 | 522 |

Selection requires finite target measurements and errors, valid local references, and a clean 1.5 px target core. Amplitudes are percentage points of the training median. Raw photometry is the adopted reduction; a trial ensemble gain correction increased RMS from 2.2640 to 2.5254 percentage points on the original 402-visit hygiene sample and was not selected.

All science photometry ran offline in the pinned Docker image with networking disabled, 1.5 CPUs, 2 GiB combined memory and swap, and one numerical thread. Acquisition stages used network access only to retrieve public cutouts and calibration tables. The sealed receipt records 236 archived files verified and SQLite integrity OK.

Predecessor coverage on the original hygiene sample is 4,900 of 5,193 fixed-coordinate checks (94.36%). Zero saturation or persistence flags were recorded on the inspected target pixels. The 94.36% coverage is below the 95% protocol floor and contributes a Stage 1 warning. Mid-exposure BJD states on that sample were 216 DEFINITIVE and 186 PREDICTED.

## 3. Timing and waveform

A formal WFI09 fit on the sealed timing sample gives period 4.1984 ± 0.0032 h and first-harmonic semiamplitude 21.05 ± 0.16% (129.4σ). The quoted errors assume the fitted noise model. Peak-to-trough dips in the later 522-visit series are about 23–25%. Mean drops within nine minutes of the five frozen trough centers are 24.20, 23.31, 24.98, 23.08 and 25.00 percentage points.

The 4.2 h bin carries 99.992% of the conditional Gaussian-process weight across 11 tested cycle counts. Those weights condition on the tested periods and noise model. They are not a probability of discovery. Twice the photometric period, 8.40 h, remains a physically allowed orbital period for an equal-depth binary (Section 5).

![Sprint 11 missing-minimum test comparing the frozen 8.4 h contact model with the 4.2 h waveform](files/sprint11_minimum.svg)

A 4.2 h three-harmonic waveform fitted on the 208-visit training window predicts later measurements better than a frozen 8.4 h first-contact template. On 35 new Sprint 12 visits the contact RMS is 2.709 percentage points versus 1.851 for the Fourier waveform (Δ log predictive density +7.872). Sprint 11, which targeted a previously unsampled minimum, found an observed central depth of 23.31 percentage points (22.88 after gain correction). The 4.2 h three-harmonic prediction had RMS 2.48 percentage points versus 5.08 for the contact model. That test occupied only two half-hour blocks, so the preregistered p < 0.01 comparison was unreachable (paired sign-test p = 0.500).

No independent second period survives the Sprint 13 residual scans. At the 208-visit M0 residual peak, the 194-visit M1 free-phase test gives p = 0.657. Conservative 95% semiamplitude bounds near a 0.78 radial period ratio are 0.92 percentage points near 3.28 h and 1.04 percentage points near 5.39 h. A longer baseline is required for closely spaced modes.

## 4. Native-pixel localization

Both empirical PSFs were fitted with four neighbors, a tilted sky, and target derivatives. Combined 522-visit results at 4.2 h:

| Sample | Visits | PSF | Offset (px) | 2D p | Neighbor flags | Leakage |
| --- | ---: | ---: | ---: | ---: | ---: | ---: |
| Combined | 522 | 1 | 0.022 | 0.540 | 0 | 1.08% |
| Combined | 522 | 2 | 0.029 | 0.248 | 0 | 1.14% |
| Combined | 522 | 1 | 8.4 h unsupported | — | — | — |
| Combined | 522 | 2 | 8.4 h unsupported | — | — | — |

PSF1 offset 0.022 px with 2D p = 0.540 and PSF2 offset 0.029 px with p = 0.248 both agree with the catalog position under the diagonal two-axis test. Zero neighbor flags were raised. Combined leakage is at most 1.14% of the target semiamplitude. The 8.4 h fundamental falls below the 4σ localization floor (S/N 1.60 and 1.83), so it does not independently locate a sky position.

Holdout-only 314-visit offsets (0.062 and 0.049 px) remain within a few hundredths of a pixel of the target. They are a robustness split, not a disjoint discovery test: the 314 visits include previously examined measurements. Jackknife deletion of occupied half-hour blocks left the combined centroids stable. Strict-mask fitting on the original 402 visits shifted the period by 0.0011 h and retained S/N ≥ 111.

The Stage 3 receipt status is WARN because the aperture-radius sweep and a cross-detector centroid tie are incomplete. The available WFI09 evidence places the variable light on the target.

## 5. Alternating minima and the 8.40-hour binary

![Sprint 12 F146 light curve and alternating-minima comparison on 522 visits](files/sprint12_alternation.svg)

An equal-depth contact binary would modulate at twice the photometric period. The joint odd-harmonic test on 522 visits uses a six-harmonic 8.4 h model versus the even (4.2 h) subset. The signed A minus B depth is −1.074 ± 1.015 percentage points (raw). Δχ² = 2.51 for six extra odd terms, with conditional p = 0.867. ΔBIC = +35.03 favors the simpler 4.2 h repeat. Leave-one-trough-out values stay between −1.341 and −1.019 percentage points.

The five sampled troughs do not establish a repeating A/B depth difference:

| Trough | Elapsed hours | Central visits | Mean drop (pp) |
| --- | ---: | ---: | ---: |
| A | 0.984 | 8 | 24.20 |
| B | 5.184 | 7 | 23.31 |
| A | 9.384 | 8 | 24.98 |
| B | 13.584 | 7 | 23.08 |
| A | 17.784 | 6 | 25.00 |

Equal-depth binaries can have little odd-harmonic power. A Fourier waveform can also describe orbital modulation. The 8.40 h contact interpretation therefore remains open. It is not the model favored by the current RMS comparison, and it is not ruled out by the odd-even test.

## 6. Eight-band photometry and catalog novelty

Sprint 13 fitted eight Roman passbands with CALSPEC A/F spectra, CCM extinction, and the local OGLE red-clump map prior 46.5″ from the target (E(V−I) = 0.075 mag, σ = 0.066 mag including a scatter floor). Map-constrained eight-band aperture fits give A_V = 0.22 mag (0.10–0.36), V₀ = 22.10 mag (21.98–22.21) and I₀ = 21.88 mag (21.77–21.99). At distance modulus 18.49 this implies M_V = 3.61 mag (3.49–3.72).

| Hypothesis | Photometric test | Interpretation |
| --- | --- | --- |
| LMC δ Scuti | I₀ offsets +2.68 / +3.05 mag | Both OGLE radial ridges disfavored |
| Galactic δ Scuti | 174.25 (146.40–206.85) kpc if fundamental | Strains a foreground interpretation |
| SX Phoenicis | 171.24 (155.30–187.77) kpc if fundamental | Extrapolation only; no metallicity constraint |
| LMC overtone RR Lyrae | Synthetic V about 3.00 mag fainter than the OGLE modal V | 4.2 h is shorter than the usual range; doubling gives a plausible period but a brightness mismatch |

The colors are non-simultaneous. Template mismatch, correlated calibration, and crowding can bias the estimates. Viable physical classes on the receipt remain `binary` and `pulsator`. Class, membership, and subtype are open.

Stage 6 catalog novelty is PASS. Twenty-five fresh catalog searches returned 0 known variables within 5.0″ and 0 period matches at 4.2 h, 8.4 h, or the tested aliases. The nearest catalog source is 1.74″ (VISTA VMC). Association-cone (2.0″) variable matches are also 0. Catalog non-association does not prove that the star is new; it is the sealed novelty result for this position.

## 7. Verification record and remaining checks

The [sealed receipt](files/gate_receipt.json) for run `20261219T092152Z-2986-regrade` records **TIER_3_EXPLORATORY** under policy v2026.2.3. Stage 6 (catalog novelty) is PASS. Stages 0–5 are WARN. Blocking gates are provenance, hygiene, persistence, localization, timing, and multiband physics. The receipt sets `publication_ready` to `false` and recommends withholding promotion pending missing or unresolved checks.

| Gate | Status | Sealed reason (abridged) |
| --- | --- | --- |
| Stage 0 provenance | WARN | Retrospective discovery/timing split. Follow-up predictions were sealed later. |
| Stage 1 hygiene | WARN | 4,900/5,193 predecessor checks (94.36%). 0 shared comparison peaks. Coverage below 95%. |
| Stage 2 persistence | WARN | 4.2 h holdout adjusted p = 0.000244. Previously inspected arms; no fresh positive-control replay. Single detector WFI09. |
| Stage 3 localization | WARN | 522-visit PSF1/PSF2 radii 0.022/0.029 px. Incomplete aperture sweep and cross-detector tie. |
| Stage 4 timing | WARN | Conditional GP aliases; odd-term p = 0.867 over 522 visits. No independent second mode. |
| Stage 5 multiband | WARN | Eight bands; A_V = 0.22 mag; I₀ = 21.88 mag; class open. Joint dither fit incomplete. |
| Stage 6 catalogs | PASS | 0/25 variable matches within 5.0″. Nearest source 1.74″. |
| Stage 7 decision | TIER_3_EXPLORATORY | `publication_ready: false` |

Remaining work named on the receipt is independent future-epoch confirmation. Persistence coverage is 94.36%. Timing exists on a single detector (WFI09). A third Roman epoch that covers both 8.40 h minima, without refitting the frozen predictions, is the next measurement that can distinguish an equal-depth contact binary from a 4.20 h pulsator.

Sprint 11–13 figures are archived with this article: the [Sprint 11 missing-minimum test](files/sprint11_minimum.svg), the [Sprint 12 light curve and alternation panel](files/sprint12_alternation.svg), the [Sprint 9 diagnostics](files/sprint9_diagnostics.svg), and the [combined phased native-pixel stamps](files/phased_images.png). Reproduction commands are `bash scripts/run_roman_lmc_sprint11.sh`, `bash scripts/run_roman_lmc_sprint12.sh`, and `bash scripts/run_roman_lmc_sprint13.sh`. The verification replay is `bash scripts/run_roman_lmc_open_leads_verify.sh` for run `20261219T092152Z-2986-regrade`.
