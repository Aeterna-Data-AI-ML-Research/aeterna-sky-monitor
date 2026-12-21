# Sprint 13 · WFI09-2986

Run 20261218T163449Z-sprint13 · exploratory follow-up to Sprint 12 · prior tier TIER_3_EXPLORATORY

The 4.2 h variation localizes to the target. No independent second period survives the checks. Standard radial pulsator relations predict a substantially brighter star at the LMC distance. The physical class, membership and novelty remain open. The earlier verification receipt stands.

## Native pixels

The 522 unique WFI09 F146 visits span 21.206 h on BJD TDB. Replayed the original 402 scenes and reconstructed 120 from calibrated stamps, checking stamp and header hashes, registration from reference stars, native error weights, DQ masks and aperture agreement. Raw and gain-corrected series each use their own training mean and median. Both PSFs fit four neighbors plus a tilted sky and target derivatives. The phased fit includes 8.4, 4.2 and 2.1 h terms. Errors use deletion of 30-minute blocks. Leakage sums modeled bounds as a percentage of the target semiamplitude.

| Sample | Visits | PSF | Period (h) | S/N | dx ± SE (px) | dy ± SE (px) | Offset (px) | 2D p | Neighbor flags | Leakage |
|---|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| discovery | 208 | 1 | 4.2 | 25.14 | -0.075 ± 0.069 | -0.016 ± 0.050 | 0.077 | 0.5285 | 0 | 2.40% |
| discovery | 208 | 2 | 4.2 | 26.35 | -0.096 ± 0.061 | -0.005 ± 0.047 | 0.096 | 0.2856 | 0 | 2.36% |
| holdout | 314 | 1 | 4.2 | 72.04 | +0.059 ± 0.023 | +0.019 ± 0.023 | 0.062 | 0.0280 | 0 | 1.63% |
| holdout | 314 | 2 | 4.2 | 60.88 | +0.037 ± 0.023 | +0.032 ± 0.021 | 0.049 | 0.0848 | 0 | 1.61% |
| combined | 522 | 1 | 4.2 | 80.87 | +0.019 ± 0.021 | +0.012 ± 0.019 | 0.022 | 0.5401 | 0 | 1.08% |
| combined | 522 | 1 | 8.4 | 1.60 | Unsupported | — | — | — | — | — |
| combined | 522 | 2 | 4.2 | 76.59 | -0.003 ± 0.021 | +0.029 ± 0.017 | 0.029 | 0.2479 | 0 | 1.14% |
| combined | 522 | 2 | 8.4 | 1.83 | Unsupported | — | — | — | — | — |

Here holdout denotes all 314 nontraining measurements, including previously examined visits. This is a robustness split. Both combined 4.2 h offsets agree with zero under the diagonal 2D test. The 8.4 h fundamental falls below the 4σ localization floor. An equal-depth binary remains possible.

## Secondary frequencies

The primary search fits three harmonics near 4.2 h with a Matérn 3/2 covariance (1 pp correlated amplitude, 0.5 h scale, 2.5 pp white). Fit periods are local estimates within this observing block. The scan covers 0.3–10 h, excludes one inverse span around fitted harmonics and projects out a linearized frequency shift. Each p compares the maximum across the grid to simulated maxima conditional on the fitted primary. Block tests flip residual signs within time blocks. The main scan and eight-harmonic checks use 4,096 trials per null, sensitivity runs use 1,024.

| Reduction | Main h | Peak h | Semiamplitude (pp) | Global GP p | 30 min p | 60 min p |
|---|---:|---:|---:|---:|---:|---:|
| primary | 4.20079 | 0.83604 | 0.653 | 0.0840 | 0.0122 | 0.0059 |
| gain | 4.19901 | 0.52650 | 0.636 | 0.0576 | 0.0351 | 0.0156 |
| four_harmonics | 4.20013 | 0.83604 | 0.659 | 0.0800 | 0.0098 | 0.0078 |
| short_memory | 4.20086 | 0.83604 | 0.649 | 0.1980 | 0.1317 | 0.0420 |
| M0 | 4.20354 | 0.83812 | 0.938 | 0.1707 | 0.0020 | 0.0146 |
| M1 | 4.22524 | 0.40399 | 0.819 | 0.3141 | 0.3015 | 0.4615 |
| 8 harmonics raw_pp | 4.20096 | 0.40438 | 0.429 | 0.9387 | 0.3905 | 0.2021 |
| 8 harmonics gain_pp | 4.19886 | 0.79929 | 0.477 | 0.8865 | 0.5228 | 0.3083 |

The raw and gain peaks fall within one inverse span of harmonics five and eight. The 60-minute result for the raw series is sensitive to block length. At the 208-visit M0 peak, the 194-visit M1 free-phase test gives p = 0.657. The expanded harmonic fit is a post-hoc sensitivity check. It removes sensitivity to modes close to those harmonics. The short-memory test uses 0.15 h and 2 pp white noise.

At a fixed 0.78 radial period ratio, conservative individual 95% semiamplitude bounds in the raw series are 0.92 pp near 3.28 h and 1.04 pp near 5.39 h. Each bound encloses a two-coefficient confidence ellipse assuming the specified noise. These are pointwise tests. A longer baseline is needed for closely spaced modes.

## Extinction and class tests

Used eight [Roman passbands](https://svo2.cab.inta-csic.es/theory/fps/) and five CALSPEC A/F spectra. The closest [OGLE red-clump map cell](https://vizier.cds.unistra.fr/viz-bin/VizieR?-source=J/ApJS/252/23/table1) is 46.5 arcsec away. Its E(V−I) is 0.075 mag. The map prior includes a local scatter floor, giving σ = 0.066 mag. The prior describes a sightline through the field. A foreground star could see less dust.

Model intervals are 16th–84th percentiles. Eight-band aperture fits give E(V−I) 0.09 (0.04–0.15), A_V 0.22 (0.10–0.36), synthetic V₀ 22.10 (21.98–22.21) and I₀ 21.88 (21.77–21.99) mag. At distance modulus 18.49 this implies M_V 3.61 (3.49–3.72) mag. Positive offsets below mean fainter than expected.

| Hypothesis | Photometric test | Interpretation |
|---|---|---|
| LMC δ Scuti | I₀ offsets +2.68 / +3.05 mag | Both [OGLE radial ridges](https://acta.astrouw.edu.pl/Vol73/n2/pdf/pap_73_2_1.pdf#page=16) disfavored |
| Galactic δ Scuti | 174.25 (146.40–206.85) kpc if fundamental | [Ziaali et al. Eq. 4](https://arxiv.org/pdf/1904.08101#page=4) strains a foreground interpretation |
| SX Phoenicis | 171.24 (155.30–187.77) kpc if fundamental | [Cohen & Sarajedini](https://academic.oup.com/mnras/article/419/1/342/1001831) extrapolation only, no metallicity constraint |
| LMC overtone RR Lyrae | Synthetic V about 3.00 mag fainter than [OGLE modal V](https://arxiv.org/abs/0903.2482) | 4.2 h is shorter than the [usual range](https://ogle.astrouw.edu.pl/atlas/RR_Lyr.html). Doubling gives a plausible period but weak fundamental and a brightness mismatch |

Distances assume one star on the specified relation at 4.2 h. There is no geometric distance measurement. Adopted scatter is 0.34 and 0.104 mag respectively with independently sampled slope and intercept errors. These intervals omit uncertainty from applying a relation outside its calibration population. I offsets include photometric uncertainty only.

| Aperture or scene | Library | Dust assumption | A_V (mag) | V₀ (mag) | δ Scuti distance (kpc) |
|---|---|---|---:|---:|---:|
| raw | calspec | map | 0.22 (0.10–0.36) | 22.10 (21.98–22.21) | 174.25 (146.40–206.85) |
| raw | calspec | broad | 0.57 (0.20–1.07) | 21.92 (21.37–22.13) | 152.87 (120.30–190.36) |
| raw | calspec | zero | 0.00 (-0.00–0.00) | 22.20 (22.10–22.29) | 183.06 (155.06–217.79) |
| raw | blackbody | map | 0.22 (0.10–0.39) | 22.14 (21.87–22.41) | 178.44 (145.47–218.12) |
| raw | blackbody | broad | 0.95 (0.43–1.34) | 21.47 (21.18–21.97) | 133.62 (107.60–173.09) |
| raw | blackbody | zero | 0.00 (-0.00–0.00) | 22.39 (22.17–22.62) | 200.17 (165.20–241.96) |
| two_harmonics | calspec | map | 0.24 (0.10–0.39) | 22.12 (22.01–22.23) | 176.64 (149.24–210.94) |
| two_harmonics | blackbody | map | 0.22 (0.10–0.38) | 22.30 (22.03–22.57) | 191.52 (156.39–234.74) |
| eclipses | calspec | map | 0.24 (0.10–0.39) | 22.12 (22.01–22.23) | 176.97 (149.09–210.84) |
| eclipses | blackbody | map | 0.22 (0.10–0.38) | 22.29 (22.02–22.56) | 190.94 (155.57–233.70) |
| scene | calspec | map | 0.24 (0.12–0.39) | 21.95 (21.84–22.07) | 164.12 (138.24–196.84) |
| scene | blackbody | map | 0.22 (0.10–0.38) | 22.15 (21.88–22.41) | 179.04 (146.47–218.66) |

Fits use independent Sprint 10 magnitude errors including phase and calibration terms, a free magnitude offset, uniform template weights, CCM extinction scales 0–1.6 mag and R_V of 2.5, 3.1 or 3.7. Broad dust uses uniform E(V−I) over the grid. Blackbody fits span 5,000–18,000 K. The phase alternatives adjust seven bands and retain the raw F146 magnitude. Colors are non-simultaneous. Template mismatch, correlated calibration and crowding can bias the estimates.

## Reproduction

Run bash scripts/run_roman_lmc_sprint13.sh with the existing local archives. The calibration acquisition used network access for four filter responses and the reddening table. No new images were needed. Science used offline read-only Docker, 1.5 CPUs, 2 GiB combined memory and swap, single-thread numerics and seed 20261213. The archive outputs/roman-verification/20261218T163449Z-sprint13/ includes the SQLite ledger, calibration receipts, source snapshots, phased images, leakage and localization tables, frequency scans, model summaries and SHA256SUMS.
