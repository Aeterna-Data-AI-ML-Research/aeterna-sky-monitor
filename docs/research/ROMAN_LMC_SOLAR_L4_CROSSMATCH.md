# Official Roman Level 4 cross-match of the solar-analogue candidates

## Results

**All 24 candidates matched official Roman Level 4 sources, and 13 passed the solar color and brightness screen.** Twelve of the passes are in the LMC-1272 field and one is in the WFI01-820 field. The study searched the 29 public detector catalogs corresponding to the [original Dataset Q exposures](ROMAN_LMC_SOLAR_ANALOGUE_SCREEN.md) and 29 corresponding public skycell catalogs that cover the candidate coordinates. Catalog PSF photometry tests sensitivity to extraction method on substantially the same Roman exposures. Surface gravity and LMC membership remain unconfirmed. [Roman Level 4 schema and photometry](https://roman-docs.stsci.edu/data-handbook/wfi-data-levels-and-products#level-4--extracted-data)

| Official catalog selection | Positional matches | Pass solar screen | Insufficient clean bands | Repeat discrepancy | Outside brightness window | No unique match |
| --- | ---: | ---: | ---: | ---: | ---: | ---: |
| Detector only | 22 | 7 | 15 | 0 | 0 | 2 |
| Skycell only | 23 | 10 | 11 | 1 | 1 | 1 |
| Combined, one reduction per visit and filter | 24 | 13 | 9 | 1 | 1 | 0 |

The combined run recovered WFI01-820 field sources 57 and 1222 through skycell detections. Both still lack sufficient clean bands. Source 239 has a repeat discrepancy in F158, with 3.465 and 5.317 μJy in two skycell visits. Source 1645 has F106 = 22.398 AB mag, outside the 22.45–23.75 AB mag screening interval. Source 58 has the most complete passing catalog photometry, with seven detected filters and F062 − F106 = +0.268 AB mag.

### Source 140

At (80.08621018°, −69.21296757° ICRS), source 140 matched five official detector rows in F062, F087, and F106, with a median separation of 0.0319″. The F106 counterpart has label 129556 in `r0100601002001003017_0001_wfi06_f106_cat.parquet`, 0.0263″ from our position.

| Filter | Usable detector rows | Catalog PSF AB mag | Local aperture AB mag |
| --- | ---: | ---: | ---: |
| F062 | 2 | 23.319 ± 0.081 | 23.388 |
| F087 | 2 | 23.253 ± 0.082 | 23.390 |
| F106 | 1 | 23.159 ± 0.088 | 23.009 |

The official F062 − F106 color is **+0.160 ± 0.120 AB mag**, close to the unreddened solar template (+0.15 AB mag) and compatible with our aperture estimate (+0.378 ± 0.262 AB mag). The detector and mosaic catalogs supply no counterpart within the match radius from F129 through F213 for this source. The mosaics recovered F062 in two visits and F087 in one visit already represented by the detector catalogs. Source 140 has a Sun-like measured color and remains short of the four clean bands and red coverage required for the full catalog test.

### All 24 outcomes

The match count includes at most one official entry per visit and filter. The clean filter count requires formal PSF S/N ≥5. The CSV identifies the full catalog filename associated with each local row label.

| Field | Source | Matched visits | Clean filters | Closest F106 label | F062 − F106 (AB mag) | Result |
| --- | ---: | ---: | ---: | ---: | ---: | --- |
| LMC-1272 | 58 | 13 | 7 | 17155 | +0.268 ± 0.118 | Supports solar template |
| LMC-1272 | 87 | 11 | 6 | 105043 | +0.221 ± 0.114 | Supports solar template |
| LMC-1272 | 111 | 4 | 3 | 126971 | +0.162 ± 0.121 | Insufficient clean bands |
| LMC-1272 | 115 | 10 | 5 | 101815 | +0.141 ± 0.112 | Supports solar template |
| LMC-1272 | 140 | 5 | 3 | 129556 | +0.160 ± 0.120 | Insufficient clean bands |
| LMC-1272 | 156 | 7 | 4 | 117995 | +0.103 ± 0.114 | Supports solar template |
| LMC-1272 | 164 | 9 | 5 | 102397 | +0.220 ± 0.114 | Supports solar template |
| LMC-1272 | 185 | 5 | 3 | 114661 | +0.147 ± 0.121 | Insufficient clean bands |
| LMC-1272 | 199 | 10 | 5 | 112097 | +0.183 ± 0.113 | Supports solar template |
| LMC-1272 | 249 | 12 | 6 | 95135 | +0.447 ± 0.113 | Supports solar template |
| LMC-1272 | 313 | 10 | 5 | 113601 | +0.129 ± 0.114 | Supports solar template |
| LMC-1272 | 317 | 10 | 5 | 110526 | +0.218 ± 0.114 | Supports solar template |
| LMC-1272 | 320 | 9 | 5 | 18982 | +0.248 ± 0.115 | Supports solar template |
| LMC-1272 | 332 | 12 | 6 | 93945 | +0.207 ± 0.112 | Supports solar template |
| LMC-1272 | 349 | 10 | 5 | 17283 | +0.144 ± 0.112 | Supports solar template |
| WFI01-820 | 57 | 3 | 3 | 7852 | +0.303 ± 0.127 | Insufficient clean bands |
| WFI01-820 | 145 | 6 | 3 | 134150 | +0.084 ± 0.112 | Insufficient clean bands |
| WFI01-820 | 239 | 10 | 6 | 134208 | +0.300 ± 0.112 | F158 repeats disagree |
| WFI01-820 | 319 | 5 | 3 | 7048 | +0.202 ± 0.118 | Insufficient clean bands |
| WFI01-820 | 649 | 7 | 4 | 124900 | +0.277 ± 0.112 | Supports solar template |
| WFI01-820 | 669 | 4 | 2 | 8358 | +0.475 ± 0.120 | Insufficient clean bands |
| WFI01-820 | 688 | 4 | 2 | 8096 | +0.294 ± 0.119 | Insufficient clean bands |
| WFI01-820 | 1222 | 6 | 3 | 7806 | +0.725 ± 0.157 | Insufficient clean bands |
| WFI01-820 | 1645 | 8 | 5 | 12415 | +0.182 ± 0.111 | Outside brightness window |

## Methods and reproducibility

- Resolved the individual `_cat.parquet` products with MAST `MastMissions`. Verified archive file size against catalog metadata, embedded filename, visit, detector, filter, and stable cloud ETag across byte ranges. Recovered the remaining F106 catalog from the public Roman mirror after the presigned endpoint returned HTTP 403. The catalog audit read 318,487,508 bytes across the 29 products and retained candidate neighborhoods and metadata. [MAST Roman data and product levels](https://outerspace.stsci.edu/spaces/Roman/pages/473858406/WFI%2BScience%2BData%2BProducts%2Bin%2BMAST)
- Listed public prompt skycell candidates by exact visit and filter on the Roman AWS mirror. Checked three catalog footprints to predict nearby skycells and verified each shortlisted footprint from its Parquet metadata. The 29 overlapping mosaics provided catalog measurements from all 29 visits. The 29 adjacent tiles were checked by metadata and excluded by footprint. Skycell queries through MAST timed out or returned no results. The public mirror yielded the visit-specific catalogs with verified embedded names, filters, sizes, and ETags. When both reductions yielded clean measurements for the same visit and filter, the combined replay used the detector PSF result. A clean skycell value could fill a detector gap. Both reductions were preserved in their respective receipts. [Roman prompt skycell catalog definitions](https://roman-docs.stsci.edu/data-handbook/wfi-data-levels-and-products#level-3-and-4-file-names)
- Accepted candidates within 0.20″ if the next neighbor was at least 0.10″ farther away. Retained official row labels, source flags and nearest-neighbor information. Required zero PSF, image, and centroid-warning flags for photometry. Combined official total PSF fluxes in nJy after conversion to μJy, retaining at least a 7% systematic floor or the catalog calibration uncertainty if larger. The screening fit also includes the existing 0.08 mag template allowance. [RomanCal flag definitions](https://roman-pipeline.readthedocs.io/en/latest/roman/source_catalog/main.html#flag-columns)
- Applied the frozen requirement of four formally ≥5σ filters including F062, F106, and at least one of F146–F213. A pass additionally requires F106 in 22.45–23.75 AB mag, reduced χ² ≤2.5 for the solar template at the assumed LMC distance, and no >3σ same-band repeat discrepancy. The check measures compatibility with one template and does not estimate population contamination.

```bash
# Run from the repository root with the sealed 24-candidate run present.
run=$(date -u +%Y%m%dT%H%M%SZ)
bash scripts/run_roman_lmc_solar_l4.sh "$run" fetch
bash scripts/run_roman_lmc_solar_l4.sh "$run" analyze
bash scripts/run_roman_lmc_solar_l4.sh "$run" skycell
bash scripts/run_roman_lmc_solar_l4.sh "$run" combined
```

Run `20261213T082252Z` reused 28 SHA-verified catalog subsets from `20261213T081816Z`. The Docker runs used 1.5 CPU cores, 2 GiB memory including swap, one numerical thread, and read-only inputs. The detector analysis and final combined replay ran with networking disabled. The detector retrieval peak was 380 MiB and the skycell retrieval peak was 265 MiB. Results and SQLite checkpoints are under `tmp/roman-lmc-solar-l4/20261213T082252Z/`. All four output manifests verified and the final SQLite ledger passed `PRAGMA integrity_check` with all five recorded runs marked successful. The combined CSV presents one row per candidate. `chosen_catalog_rows.csv` gives the selected individual catalog records, and the detector analysis records official and local aperture measurements from the same exposure.
