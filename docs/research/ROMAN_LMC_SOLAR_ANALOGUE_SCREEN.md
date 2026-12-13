# Solar-analogue candidates in the Roman LMC archive

An offline search using the existing Dataset Q cutouts around WFI01-820 and LMC-1272 identified **24 sources with colors and brightness consistent with a near-solar star at the assumed LMC distance**. G-type main-sequence classification and LMC membership remain unverified. These are separate stars in the fields of the two named objects. The integer source IDs index detections in the F106 reference exposure for this run.

| Dataset Q field | F106 detections | Passed isolation and reference edge check | Passed multiband detection check | In F106 brightness window | Passed solar fit and repeat checks |
| --- | ---: | ---: | ---: | ---: | ---: |
| WFI01-820 | 1,970 | 1,253 | 84 | 10 | 9 |
| LMC-1272 | 371 | 216 | 37 | 18 | 15 |
| Total | 2,341 | 1,469 | 121 | 28 | 24 |

| Selected leads | RA ICRS (°) | Dec ICRS (°) | Detected bands | Bands measured in ≥2 exposures | F106 (AB mag) | F062 − F106 (AB mag) | Reduced χ² |
| --- | ---: | ---: | ---: | ---: | ---: | ---: | ---: |
| LMC-1272 field / 140 | 80.0862102 | −69.2129676 | 7 | 6 | 23.009 | +0.38 ± 0.26 | 0.55 |
| LMC-1272 field / 313 | 80.0962212 | −69.2152539 | 7 | 3 | 22.909 | +0.15 ± 0.26 | 0.57 |
| LMC-1272 field / 164 | 80.0881008 | −69.2141797 | 7 | 3 | 22.805 | +0.22 ± 0.26 | 0.68 |
| LMC-1272 field / 185 | 80.0885381 | −69.2124903 | 7 | 1 | 23.019 | +0.13 ± 0.26 | 0.47 |

Source 140 has the broadest independent filter coverage among the candidates. Source 185 has the largest measured nearest-source separation in the shortlist, 16.8 reference pixels. No candidate had a >3σ disagreement between repeated measurements in a single filter, under the retained per-exposure uncertainties. The cached Gaia DR3 cones fully covered the 0.5″ search radius for nine candidates, yielding zero positional matches. Fifteen, including the selected leads, were outside the fully covered areas. This positional check supplies no distance or surface gravity.

## Measurement and screen

- Verified SHA-256 digests for 29 Dataset Q cutouts from commissioning PID 1006. Twenty exposures contributed measurements. Nine had too few suitable stars for their aperture growth calibration. All eight filters contributed in the LMC-1272 field. F062, F106, F158, and F213 contributed in the WFI01-820 field. [STScI Roman Dataset Q documentation](https://roman-docs.stsci.edu/roman-news-hub/roman-commissioning-datasets/photometric-and-astrometric-performance-datasets#dataset-q--lmc-bar-observations-to-characterize-photometric-and-astrometric-performance)
- Detected sources in the largest available F106 cutout in each field. Mapped them with the Level 2 WCS and refined each registration by a local translation from at least eight unique matches. Measured native weighted 3-pixel apertures, checked 4-pixel results, and normalized both to a 6-pixel growth curve from isolated references. Rejected close detected neighbors, masked aperture pixels, and insufficient usable sky. The 6-pixel normalization remains a finite-aperture approximation.
- Required at least four formally ≥5σ bands, including F062, F106, and one of F146, F158, F184, or F213, with F106 between 22.45 and 23.75 AB mag. Detection significance uses the propagated random pixel uncertainty. Fit weights retain growth-curve scatter and conversion uncertainty with at least a 7% growth-calibration floor, plus a separate 0.08 mag template allowance. Repeat exposures contribute to random error reduction while the larger systematic term is retained.
- Fit synthetic AB solar magnitudes at distance modulus 18.477 mag, with approximate wavelength-dependent extinction on a grid of 0–0.60 mag in Aᵥ and a common luminosity offset of ±0.50 mag. Retained reduced χ² ≤ 2.5 and agreement within 3σ between measurements of the same band. The single solar template provides a photometric consistency check. Extinction, distance, temperature, unresolved blends, and surface gravity can produce overlapping colors at this precision. The two cutouts were selected for earlier research, and this run provides no completeness or contamination estimate for the LMC population. [Solar absolute magnitudes](https://mips.as.arizona.edu/~cnaw/sun) · [LMC distance calibration](https://arxiv.org/abs/1903.08096)

## Reproduce

Run from the repository root with the archived cutouts and original manifests present.

```bash
bash scripts/run_roman_lmc_solar_screen.sh "$(date -u +%Y%m%dT%H%M%SZ)"
```

The launcher uses the existing Docker image, read-only input mounts, no network, a 1.5 CPU limit, and 2 GiB memory including swap. The recorded peak was 192 MiB total container memory and 1.01 CPU cores. Successful run `20261213T081153Z` is in `tmp/roman-lmc-solar-screen/`. All six output hashes and SQLite `PRAGMA integrity_check` passed. The output includes the complete `candidates.csv`, forced `measurements.csv`, per-exposure `inputs.json`, `screen.json` with per-candidate spectral energy distributions, `progress.sqlite3`, and the resource log. The read-only inputs are indexed by product name and hash in `inputs.json`.
