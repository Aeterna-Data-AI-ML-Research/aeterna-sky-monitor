# Period–luminosity test for WFI01 source 820

## Reference and inputs

The test uses the 1.59095854-hour period measured independently in Roman Dataset M and the four qualified absolute fluxes from Dataset Q in F062, F106, F158 and F213. The Dataset Q observations cover different visits and pulsation phases. Their quoted measurement errors and the archived 0.060-mag phase allowance enter the flux likelihood. The same fit is repeated with the independent lower F158 aperture estimate. The Dataset M time series supplies the period, while the calibrated Dataset Q points supply the brightness scale. [Independent timing](ROMAN_LMC_SOURCE_820_INDEPENDENT.md) · [Dataset Q color extraction](ROMAN_LMC_SOURCE_820_COLORS.md)

The reference is Table 2 of Soszyński et al. (2023). It gives separate fundamental and first-overtone relations for the dereddened apparent $I_0$ and $V_0$ magnitudes of LMC δ Scuti stars, and for $W_I = I - 1.55(V-I)$. The reference already includes the LMC distance in its apparent-magnitude zero points. The comparison includes the paper's approximately 0.20-mag relation dispersion and tabulated coefficient errors. It also propagates a conservative frequency range of half the inverse 15.55-hour Roman baseline around the locked frequency. The three optical diagnostics share the same photometry and cannot be combined as independent evidence. [OGLE δ Scuti relations, Table 2](https://arxiv.org/pdf/2309.15147#page=16)

## Extinction and filter conversion

The calibration stage retrieved an 8-arcminute cone from the OGLE-IV red-clump reddening map. It uses the nearest map cell's $E(V-I)$ and the published 34-percentile widths, plus a floor of 0.035 mag for local differences between the target and regional map. The extinction calculation uses the Cardelli–Clayton–Mathis optical and near-infrared law, with $R_V=2.5, 3.1, 3.7$. It computes broad-band color excesses directly through the adopted responses. A wider reddening prior tests sensitivity to the unknown dust in front of the specific star. [OGLE-IV reddening map](https://doi.org/10.26093/cds/vizier.22520023) · [CCM extinction law](https://doi.org/10.1086/167900)

Synthetic photometry integrates the model spectra through the tabulated Roman, standard Bessell V/I, and instrumental OGLE-IV V/I responses. It respects photon versus energy response conventions and uses the tabulated Vega zero points for the optical comparison. The method fits a grid of blackbody continua and tests five CALSPEC A- and F-star spectra. An optical interpolation check uses the nearest measured Roman bands F062 and F106 and fits a smooth spectral slope. Its synthetic I lies between those bands, and synthetic V involves a short extrapolation. A 0.05-mag per-band conversion allowance supplements the variation across response curves and spectral models. [SVO filter profiles](https://svo2.cab.inta-csic.es/theory/fps/) · [STScI CALSPEC spectra](https://www.stsci.edu/hst/instrumentation/reference-data-for-calibration-and-tools/astronomical-catalogs/calspec)

## Results

The 1.59096-hour period is 0.06628994 days. The nearest reddening cell is 25.4 arcseconds from the target and gives $E(V-I)=0.048$ mag, with reported lower and upper widths of 0.087 and 0.090 mag. The analysis used a nonnegative extinction grid and a 0.095-mag effective prior width. The nearby-cell RMS is 0.011 mag across 14 cells within 3 arcminutes.

| Diagnostic | OGLE fundamental ridge | OGLE first-overtone ridge | Roman model medians using OGLE-IV filter curves |
| --- | ---: | ---: | ---: |
| $I_0$ | 20.553 | 20.242 | 19.79–19.98 |
| $V_0$ | 20.933 | 20.539 | 19.80–20.21 |
| $W_I$ | 20.051 | 19.652 | 19.58–19.98 |

The four-band CALSPEC fit gives $I_0=19.98_{-0.12}^{+0.18}$, $V_0=19.92_{-0.12}^{+0.42}$, and $W_I=19.98_{-0.19}^{+0.19}$ mag. Its I-band estimate is about 0.27 mag brighter than the first-overtone ridge, within the combined measurement and relation dispersion. The four-band blackbody fit gives $I_0=19.82_{-0.13}^{+0.14}$, about 0.43 mag brighter than that ridge. Its V-band result is about 2.2 combined standard deviations brighter than the first-overtone relation. The optical-only interpolation and CALSPEC checks have a wider V-band uncertainty and are compatible with the first-overtone V and I ridges. All six Wesenheit comparisons are within two combined standard deviations of each ridge on their own.

Replacing F158 with the independent aperture estimate or widening the reddening prior shifted the all-band blackbody $I_0$ median by at most 0.02 mag. Substituting standard Bessell responses for the instrumental OGLE-IV curves changed the median $I_0$ by less than 0.01 mag and median $W_I$ by less than 0.03 mag. The choice of spectrum and the noisy F062 anchor have greater influence on the synthetic optical brightness. The all-band fit favors a bluer spectrum and brighter optical estimate than the optical-only fit. Those scenarios share the same data and should not be averaged as independent measurements.

Source 820 remains **compatible with an LMC δ Scuti pulsator, particularly on the first-overtone ridge**, with a systematic bright offset in the synthetic V and I comparisons. The period–luminosity test leaves the radial mode and LMC membership open. The existing catalog audit found no Gaia DR3 counterpart within 2 arcseconds, so there is no independent distance measurement from those catalog data. [Catalog and color assessment](ROMAN_LMC_SOURCE_820_CATALOGS.md)

The completed run is `/Volumes/RomanSweep/archives/source-820-pl/20261212T041000Z/`. SQLite run 91 verified 14 calibration assets, and run 92 completed six comparison scenarios. The SQLite snapshot passed `PRAGMA integrity_check`, and all 20 archive checksum entries passed verification. Peak observed use was 167 MiB of memory and 0.83 CPU cores.

The [second-mode search](ROMAN_LMC_SOURCE_820_SECOND_MODE.md) found zero confirmed independent periods in the fundamental-to-first-overtone windows. Thus the period–luminosity interpretation has no direct multimode confirmation from these Roman visits.

## Reproduce

```bash
run="$(date -u +%Y%m%dT%H%M%SZ)"
bash scripts/run_roman_lmc_source_820_pl.sh calibration "$run"
bash scripts/run_roman_lmc_source_820_pl.sh assess "$run"
```

The runner reuses the certified Docker image with a 1.5-CPU limit, 2 GiB RAM and memory plus swap, and one numerical thread. The calibration stage retrieves reference data. The assessment runs with `--network none` and read-only Roman evidence mounts. Both append to `/Volumes/RomanSweep/work/20261211T134603Z/progress.sqlite3`. Each complete archive contains the input reference receipts, machine-readable comparison, SQLite snapshot, resource traces and SHA-256 manifest.
