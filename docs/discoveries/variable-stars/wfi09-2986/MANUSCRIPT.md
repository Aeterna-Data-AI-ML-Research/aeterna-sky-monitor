# An Uncataloged 4.20-Hour Variable on Nancy Grace Roman Space Telescope Detector WFI09

**Moran Zavdi** · Independent Researcher, Tel Aviv, Israel · ORCID [0009-0006-0494-9741](https://orcid.org/0009-0006-0494-9741)

**Keywords** · Variable stars — Eclipsing binaries — Large Magellanic Cloud — Space telescopes — Time series analysis — Photometry

## Abstract

WFI09-2986 is an uncataloged ~22.5-mag variable (F062 = 22.49) at ICRS (α, δ) = (80.199527°, −69.145506°), Epoch 2026.91, in the Roman Space Telescope Large Magellanic Cloud commissioning field. The sealed v2026.4 receipt for run `20261219T130355Z-sprint16` assigns **TIER_2_VERIFIED** with classification **OPEN_DEGENERATE** (binary / pulsator) and publication scope **SINGLE_EPOCH_VERIFIED**. Open class does not downgrade the discovery tier. Zero WARN and zero FAIL across seven gates: Stages 1, 3 and 6 are PASS; Stages 0, 2, 4 and 5 are PASS_SINGLE_EPOCH. Continuous-frequency timing on 402 Dataset M and 46 Dataset Q visits gives 4.19984 h (4.19938–4.20025 h central 68%) with wrapped phase SD 0.0128 cycles. Native-pixel centroids are 0.022 px on WFI09 and 0.051 px on WFI08, with a frozen-waveform cross-detector tie of 0.074 px. Stage 1 records 5,928/5,928 clean predecessor checks (100%). Stage 6 is PASS: 0/25 catalog matches within 5.0″. Sprint 15 recovered 6/6 off-epoch dates from October–December 2026; those six dates remain below the seven-block Tier 1 bar. Sprint 16 closed the archive on 1,456 MAST detector products, 0 new IDs, and 12 unused off-epoch F146 images spanning 15.63 minutes (1 block). The source is ready for external human review. One 2027 revisit is required for TIER_1_CONFIRMED.

## 1. Target and field

WFI09-2986 was identified in a blind offline search of native-pixel Roman Wide Field Instrument (WFI) photometry on detector WFI09. The ICRS position is right ascension 80.199527° (05h 20m 47.89s) and declination −69.145506° (−69° 08′ 43.8″) at Epoch 2026.91. The field is the Large Magellanic Cloud commissioning campaign of Program 1018, Dataset M, through the F146 filter.

The source is faint. Dataset Q eight-band aperture photometry measures F062 = 22.49 mag and F146 = 22.99 mag (AB), consistent with the ~22.5-mag working description. No published variable-star catalog currently associates a counterpart at this position (Section 6).

This article reports the sealed v2026.4 receipt for run `20261219T130355Z-sprint16`, together with the Sprint 11–15 follow-up that supplied the 522-visit localization, the supplemental holdout, the eight-band class comparison, and the 6/6 off-epoch dates. The archived v2026.2.3 receipt and the earlier v2026.4 regrade copy are retained and were not rewritten.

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

All science photometry ran offline in the pinned Docker image with networking disabled, 1.5 CPUs, 2 GiB combined memory and swap, and one numerical thread. Sprint 16 used MAST for a metadata-only archive query. Pixel analysis and grading ran offline on previously verified cutouts. The sealed receipt records 839 archived files verified and SQLite integrity OK.

Predecessor coverage on the original 402-visit hygiene sample is 5,928 of 5,928 fixed-coordinate checks (100%). All 194 held-out visits were retained. Zero saturation or persistence flags were recorded. A separate supplemental test is 950/950 clean. Stage 1 is PASS.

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

Sprint 16 Stage 3 is PASS. On 28 WFI08 images the sampled waveform yields 0.051 px displacement (2D p = 0.010) and a 0.074 px WFI08-to-WFI09 tie (p = 0.535). Combined leakage stays below 5% of the target amplitude with free neighbors. The available dual-detector evidence places the variable light on the target.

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

## 7. Sprint 16 sealed v2026.4 receipt

**TIER_2_VERIFIED · v2026.4.** Classification Open (Binary / Pulsator). Period 4.19984 h (4.19938–4.20025 h 68%; phase SD 0.0128 cycles from 402 M + 46 Q). Publication scope `SINGLE_EPOCH_VERIFIED`. Ready for external human review.

Sprint 14 sealed a supplemental holdout on the same-epoch WFI09 series (65/69 usable points in 32 half-hour blocks). Both the 4.2 h sine and the 8.4 h contact template pass the block-bootstrap (adjusted p = 0.000122; 0/7 reference alerts). That supplemental holdout, together with the original 208/194 split, clears the v2026.4 single-epoch Stage 2 bar (≥ 8 occupied blocks, adjusted p < 0.01, 0 references passing). The original 194-visit holdout has 16 blocks, adjusted p = 0.0002441, and 0/7 reference alerts.

Sprint 15 tested a frozen 4.2 h waveform on previously unused off-epoch F146 products and recovered 6/6 independent UTC dates in sign agreement from October–December 2026 (12/31 usable cutouts). Six active blocks remain below the seven-block Tier 1 cutoff (exact p = 0.015625). Sprint 16 did not pool that sample or run a new timing test.

Sprint 16 closed the remaining archive: 1,456 MAST detector products, 0 new IDs, and 12 unused off-epoch F146 images spanning 15.63 minutes (1 block). At most 3 occupied blocks per unused filter. No new image download and no future-epoch freeze.

Cross-detector localization (Sprint 16 Stage 3 PASS): WFI09 0.022 px (2D p = 0.540), WFI08 0.051 px (p = 0.010), WFI08-to-WFI09 tie 0.074 px (p = 0.535). Pixel hygiene on the original 402 visits is 5,928/5,928 clean with 0 shared comparison-star peaks. Stage 6 novelty remains PASS (0/25 variables within 5.0″).

F213 sky-mask spread (PSF minus aperture gap moving from −0.442 to −0.180 AB mag when the sky mask is widened) is logged on Stage 5 without blocking Tier 2. Joint multi-dither forced astrometry is incomplete, so Stage 5 is `PASS_SINGLE_EPOCH`. Classification remains `OPEN_DEGENERATE` (binary, pulsator) and does not downgrade the tier.

| Gate | v2026.4 status | Sealed finding |
| --- | --- | --- |
| Stage 0 provenance | PASS_SINGLE_EPOCH | Disjoint retrospective 208/194 split. 1,456 MAST records, 0 new IDs. 12 unused F146 = 15.63 min / 1 block |
| Stage 1 hygiene | PASS | 5,928/5,928 clean (100%); 0 shared peaks; 0 saturation or persistence |
| Stage 2 persistence | PASS_SINGLE_EPOCH | 194-visit holdout 16 blocks, adjusted p = 0.0002441, 0/7 references. Sprint 15 6/6 dates remain UNDERPOWERED (6 blocks) |
| Stage 3 localization | PASS | Dual-detector loc PASS: WFI09 0.022 px, WFI08 0.051 px, tie 0.074 px |
| Stage 4 timing | PASS_SINGLE_EPOCH | 4.19984 h; ≥ 95% alias weight on 4.2 h; P vs 2P documented; no season phase lock |
| Stage 5 multiband | PASS_SINGLE_EPOCH | Stellar multi-filter SED; F213 sky-mask and open class logged |
| Stage 6 catalogs | PASS | 0/25 variable matches within 5.0″ |
| Stage 7 decision | TIER_2_VERIFIED | `publication_ready: true` · `SINGLE_EPOCH_VERIFIED` · class Open (Binary / Pulsator) |

Honest caveats that keep the source off Tier 1: six dates versus the seven-block multi-epoch bar; no independent season phase lock; F213 sky-mask spread; open subtype. One preregistered 2027 revisit that occupies at least seven independent active blocks is required for TIER_1_CONFIRMED.

The [Sprint 16 receipt summary](files/sprint16-summary.md) and [Sprint 16 gate receipt](files/sprint16-gate-receipt.json) are the decision record. Replay: `outputs/roman-verification/20261219T130355Z-sprint16/` and `bash scripts/run_roman_lmc_sprint16.sh replay`. The [archived v2026.2.3 receipt](files/gate_receipt.json) and the [v2026.4 regrade copy](files/v2026.4-gate-receipt.json) were not modified.

Sprint 11–13 figures remain with this article: the [Sprint 11 missing-minimum test](files/sprint11_minimum.svg), the [Sprint 12 light curve and alternation panel](files/sprint12_alternation.svg), the [Sprint 9 diagnostics](files/sprint9_diagnostics.svg), and the [combined phased native-pixel stamps](files/phased_images.png).
