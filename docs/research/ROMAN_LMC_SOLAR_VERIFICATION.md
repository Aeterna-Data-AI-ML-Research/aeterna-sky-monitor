# Roman solar-candidate verification

Applied the [Roman Time-Domain Discovery Verification Protocol v2026.2.1](../protocols/VERIFICATION_PROTOCOL.md) to the 13 sources retained by the [official Level 4 color screen](ROMAN_LMC_SOLAR_L4_CROSSMATCH.md). All 13 individual gate receipts passed schema validation. The protocol decisions are TIER_3_EXPLORATORY for 13.

**13/13** passed the fixed solar-spectrum diagnostic. **0/13** triggered the single-exposure color threshold. This was a retrospective replay of Dataset Q. The selection has no predeclared variability signal or independent timing holdout. A solar-shaped spectrum and a brightness consistent with the assumed LMC distance leave stellar gravity and membership unresolved.

## Gate results

| Gate | Outcomes | Evidence and limitations |
| --- | --- | --- |
| 0 | PASS 13 | Verified archive identity, native cutout and header digests, catalog selections, exposure IDs, and SQLite. The prior catalog selection was reused with an empty independent holdout. |
| 1 | UNAVAILABLE 13 | Audited 194 candidate-exposure target cores in the available cutouts, including 128 cores in visits with usable official photometry. Checked current saturation, persistence, and jump flags. A 30-minute predecessor history and a phase-based hygiene replay require further evidence. |
| 2 | UNAVAILABLE 13 | No frozen variability waveform or independent chronological holdout was supplied. |
| 3 | UNAVAILABLE 13 | Measured static positional counterparts. Phased difference centroids and period-specific neighbor leakage remain unavailable. |
| 4 | UNAVAILABLE 13 | A registered period and waveform are required for the GP, alias and binary-symmetry checks. |
| 5 | UNAVAILABLE 13 | Measured the SED and exposure counts. Joint native scene fits with separated neighbor, PSF and phase uncertainties and independent stellar classification remain unavailable. |
| 6 | UNAVAILABLE 13 | Audited Roman positional identification and the prior cached Gaia status. The dual-cone variable-catalog and P/2P audit remains unavailable. |

## Candidate results

Catalog matches are unique by visit and filter. Native cores refer to candidate–exposure checks. Solar χ² uses a fixed unreddened solar shape and one fitted magnitude offset. The diagnostic threshold is reduced χ² ≤ 2.5. “OK” refers to that diagnostic.

| Candidate | Matches | Clean filters | Native cores | F062−F106 (AB mag) | Solar χ² / dof | Solar SED | Color mode |
| --- | ---: | ---: | ---: | ---: | ---: | --- | --- |
| LMC1272-field-115 | 10 | 5 | 15 | +0.141 ± 0.112 | 0.28 / 4 | OK | STANDARD |
| LMC1272-field-156 | 7 | 4 | 15 | +0.103 ± 0.114 | 0.35 / 3 | OK | STANDARD |
| LMC1272-field-164 | 9 | 5 | 15 | +0.220 ± 0.114 | 1.19 / 4 | OK | STANDARD |
| LMC1272-field-199 | 10 | 5 | 15 | +0.183 ± 0.113 | 0.70 / 4 | OK | STANDARD |
| LMC1272-field-249 | 12 | 6 | 15 | +0.447 ± 0.113 | 7.21 / 5 | OK | STANDARD |
| LMC1272-field-313 | 10 | 5 | 15 | +0.129 ± 0.114 | 0.89 / 4 | OK | STANDARD |
| LMC1272-field-317 | 10 | 5 | 15 | +0.218 ± 0.114 | 0.32 / 4 | OK | STANDARD |
| LMC1272-field-320 | 9 | 5 | 15 | +0.248 ± 0.115 | 0.68 / 4 | OK | STANDARD |
| LMC1272-field-332 | 12 | 6 | 15 | +0.207 ± 0.112 | 0.60 / 5 | OK | STANDARD |
| LMC1272-field-349 | 10 | 5 | 15 | +0.144 ± 0.112 | 0.17 / 4 | OK | STANDARD |
| LMC1272-field-58 | 13 | 7 | 15 | +0.268 ± 0.118 | 9.33 / 6 | OK | STANDARD |
| LMC1272-field-87 | 11 | 6 | 15 | +0.221 ± 0.114 | 0.63 / 5 | OK | STANDARD |
| WFI01-820-field-649 | 7 | 4 | 14 | +0.277 ± 0.112 | 0.95 / 3 | OK | STANDARD |

The retained visits with native core coverage yielded 0 saturation, 0 persistence, and 0 jump-flagged candidate–exposure checks. The clock converted 194 candidate–exposure midpoints to BJD_TDB from archived spacecraft states. HST and JWST archive footprint coverage is unavailable for all 13 candidates because the MAST lookups timed out.

The existing two-template CALSPEC comparison completed for 13/13 with every detected passband and a fixed extinction scenario. Its χ² difference compares the particular A5 V and M7 V templates. The solar-shape diagnostic fits only an offset and carries the official catalog errors plus the existing 0.08 mag template allowance. The catalog colors share Roman images and calibration with the earlier extraction. [Solar magnitudes](https://mips.as.arizona.edu/~cnaw/sun) · [SVO Roman response curves](https://svo2.cab.inta-csic.es/theory/fps3/index.php?id=Roman) · [MAST footprint query documentation](https://docs.astropy.org/projects/astroquery/en/stable/mast/mast_obsquery.html)

**LMC1272-field-58** has the widest catalog wavelength coverage among the audited sources, with 7 clean bands and solar χ²/dof = 9.33/6.

## Replay

```bash
run=$(date -u +%Y%m%dT%H%M%SZ)
bash scripts/run_roman_lmc_solar_verify.sh "$run" aux
bash scripts/run_roman_lmc_solar_verify.sh "$run" science
bash scripts/run_roman_lmc_solar_verify.sh "$run" verify
```

Reference run `20261213T083847Z` outputs are in `tmp/roman-lmc-solar-verify/`. The science extraction and receipt validation ran with Docker networking disabled, 1.5 CPU cores, 2 GiB RAM and a 2 GiB memory-plus-swap limit, one numerical thread and read-only inputs. Science container peak memory was 185 MiB. Acquisition requested reference curves and footprint metadata. No new Roman, HST, or JWST science images were downloaded. The report was rendered after all saved receipts passed validation.
