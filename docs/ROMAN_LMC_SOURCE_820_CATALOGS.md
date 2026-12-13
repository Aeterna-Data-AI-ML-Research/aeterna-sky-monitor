# Catalog and color assessment for WFI01 source 820

## Position and period comparison

The frozen Roman position is ICRS `(80.374084443°, −69.532266847°)`. The independent Dataset M sequence recovered a 1.59096-hour waveform over 15.55 hours. Its local best fit is 1.59375 hours. The orbital hypothesis is 3.18192 hours. The catalog review used a 2-arcsecond association radius and retained rows to 5 arcseconds for context. For Gaia DR3, the initial 30-arcsecond query allowed for motion from the 2016 Gaia epoch to the 2026 Roman epoch where proper motions were available. The review compared catalog positions with the target and three close stars retained in the Dataset Q scene. [Independent timing test](ROMAN_LMC_SOURCE_820_INDEPENDENT.md) · [Gaia DR3 variability tables](https://gea.esac.esa.int/archive/documentation/GDR3/Gaia_archive/chap_datamodel/sec_dm_variability_tables/ssec_dm_vari_summary.html)

For published periods, the script checks both the Roman frequency and the case where a published orbital period is twice the Roman photometric period. The comparison window is half the inverse Roman time span, or about 0.032 cycles per hour in photometric frequency. Spatial association is required before a period is identified with source 820.

## Catalog results

All 25 catalog checks completed. No catalog row fell within 2 arcseconds, and none of the published periods in the wider 5-arcsecond cone matched either Roman period. The original stellar-search report also records zero short-period catalog matches.

| Catalog | Result |
| --- | --- |
| OGLE-IV direct LMC lists | Zero matches within 2 arcseconds across seven classes. The 15,256-object δ Scuti list places the nearest entry at 6.82 arcsec. The 63,252-object eclipsing and ellipsoidal list places the nearest entry at 37.64 arcsec. |
| OGLE-III collections | No variable within 2 arcseconds across eight published collections. The nearest cataloged variable is the long-period source OGLE-LMC-LPV-45339 at 2.76 arcsec. |
| Gaia DR3 | No source within 2 arcseconds after proper-motion projection. The nearest general source is 4657986350039991936 at 2.51 arcsec, with no variability summary entry. The closest classified variable, 4657986354395454592, is the long-period source at 2.81 arcsec. The short-timescale and main-sequence-oscillator tables give no records for the Gaia sources in the 5-arcsecond cone. |
| AAVSO VSX, SIMBAD and EROS-2 | No matching variable inside the association radius. The wider queries recover the long-period neighbor. SIMBAD also returned OGLE J052130.48-693156.9 at 3.744 arcsec. |
| MACHO and ASAS-SN | No variable or binary entries within 2 arcseconds in the queried tables. |
| VISTA VMC DR6 | No verified infrared counterpart within 2 arcseconds. The nearest infrared entry at 2.82 arcsec is consistent with the position of the long-period neighbor. |

The archived OGLE-III catalog row `J/AcA/59/239/catalog` for OGLE-LMC-LPV-45339 places it 2.76 arcseconds northeast of WFI01-820. Its EROS-2 entry `lm0012m17224` gives 72.809513 days, and Gaia classifies the counterpart as an LPV. The independent Roman fit found that none of the three close Dataset Q scene stars favored a 1.59-hour waveform over a constant model. [OGLE-IV LMC variable-star lists](https://www.astrouw.edu.pl/ogle/ogle4/OCVS/lmc/) · [Gaia DR3 long-period variable table](https://gaia.aip.de/metadata/gaiadr3/vari_long_period_variable/) · [EROS-2 LMC variables](https://vizier.cds.unistra.fr/viz-bin/VizieR?-source=J/A+A/566/A43)

The successful raw SIMBAD response `catalog_receipts/simbad-1.json` contains OGLE J052130.48-693156.9 with `otype=Be?` at 3.743952 arcseconds from WFI01-820, roughly 34 WFI pixels. It lies 2.814 arcseconds from the LPV’s position in the OGLE identification table. The assessment keeps the distinct Be candidate in the 5.0-arcsecond context. It is outside the 2.0-arcsecond association radius and the type is outside the Stage 6 variable-record whitelist. SIMBAD lists the LPV as `LP*` at 2.767986 arcseconds from WFI01-820 in the same response.

### Current OGLE row and implications for the Roman baseline

A direct check on 13 December 2026 found OGLE-LMC-LPV-45339 in field `LMC100.1` as object `38900`, with OGLE-II identifier `LMC_SC6_304890` and MACHO identifier `78.6706.46`. Its catalog classification is oxygen-rich AGB OSARG (OGLE Small Amplitude Red Giant). The current OGLE parameter table gives intensity-mean I = 14.292 mag and V = 16.749 mag, yielding an observed V − I = 2.457 mag. The VizieR row preserved in the Roman catalog receipt gives I = 14.259 mag. OGLE documents a 2011 correction to the I-band magnitudes. Keep the table version with any quoted I magnitude. [OGLE identification table](https://www.astrouw.edu.pl/ogle/ogle3/OIII-CVS/lmc/lpv/ident.dat) · [Current OSARG parameters](https://www.astrouw.edu.pl/ogle/ogle3/OIII-CVS/lmc/lpv/OSARGs.dat) · [OGLE catalog documentation](https://www.astrouw.edu.pl/ogle/ogle3/OIII-CVS/lmc/lpv/)

| Catalog component | Period (days) | Catalog I-band amplitude (mag) |
| --- | ---: | ---: |
| Primary | 72.06 | 0.070 |
| Secondary | 109.25 | 0.039 |
| Tertiary | 73.88 | 0.024 |

OGLE identified the secondary and tertiary periods automatically. The catalog paper cautions that either can be spurious, so identifying a physical oscillation mode would require a separate period analysis. The original light-curve files contain 982 I-band rows and 105 V-band rows before quality cuts. [OGLE catalog paper](https://arxiv.org/abs/0910.1354) · [OGLE I-band light curve](https://www.astrouw.edu.pl/ogle/ogle3/OIII-CVS/lmc/lpv/phot/I/OGLE-LMC-LPV-45339.dat) · [OGLE V-band light curve](https://www.astrouw.edu.pl/ogle/ogle3/OIII-CVS/lmc/lpv/phot/V/OGLE-LMC-LPV-45339.dat)

The 12.6-day Roman gap spans about 17.5% of the catalog primary cycle. A real change in the giant’s brightness can shift its PSF-wing contribution between epochs, independently of the ensemble zero point. For a follow-up fit, use epoch-specific giant fluxes from the unsaturated Roman wings and test any short event against that variable baseline. Historical OGLE photometry describes the long-period behavior. The F146 leakage limit and localization of any short event depend on the Roman images. The sealed WFI01-820 verification receipt still leaves the giant’s two-PSF wing bound open. [WFI01-820 verification audit](ROMAN_LMC_SOURCE_820_VERIFICATION.md)

| Direct OGLE response | SHA-256 of retrieved content |
| --- | --- |
| `ident.dat` | `ff91a58b53ebf74a528f0aa7a3623630f531daee535a91c89e138d18eabf44f5` |
| `OSARGs.dat` | `0962bd79c9fd2b5ad9fdd7364885eb39306d5f066c862e180693f03bc8050151` |
| `phot/I/OGLE-LMC-LPV-45339.dat` | `5d6d28b02b11a32a6d6f4fa4d4a07a264a76a5f5ff212f06f4c1c4f0c684a7d1` |
| `phot/V/OGLE-LMC-LPV-45339.dat` | `ad5e1ade468d8583cc51dc73fe4d9f3835d3e85270bb1a72fd5b451b63dcf7e0` |

## Color and classification

Dataset Q qualified four bands in the targeted scene. The phase-allowance colors are `F062 − F213 = −1.74 ± 0.38` and `F106 − F213 = −1.38 ± 0.19` AB magnitudes. The stronger color uses the two better measured bands. The measurements come from different exposures and phases. A pivot-wavelength blackbody check fits 6,500–8,500 K models much better than models at or below 4,500 K. The exact temperature remains poorly constrained by four broad bands and the commissioning calibration.

The blue slope, the 1.59-hour period, and the indistinguishable alternating minima favor a pulsator. A δ Scuti-like interpretation is plausible. The subtype and LMC membership remain open, and a warmer eclipsing pair with nearly equal minima remains viable. [Dataset Q color analysis](ROMAN_LMC_SOURCE_820_COLORS.md) · [OGLE LMC δ Scuti collection](https://ogle.astrouw.edu.pl/cont/4_main/var/ogleiv/dsct_lmc/)

The [period–luminosity comparison](ROMAN_LMC_SOURCE_820_PERIOD_LUMINOSITY.md) finds synthetic optical magnitudes brighter than both LMC δ Scuti ridges and closer to the first overtone. The Wesenheit index is compatible with either ridge. The period–luminosity evidence leaves the radial mode and membership open.

## Replay

```bash
run="$(date -u +%Y%m%dT%H%M%SZ)"
bash scripts/run_roman_lmc_source_820_catalogs.sh query "$run"
bash scripts/run_roman_lmc_source_820_catalogs.sh assess "$run"
```

The query stage saves archive responses and their URLs. The assessment runs in Docker with `--network none` and read-only evidence mounts. Both stages use the certified image, 1.5 CPUs, 2 GiB RAM and memory plus swap, and one numerical thread. The stages append to `/Volumes/RomanSweep/work/20261211T134603Z/progress.sqlite3`. The completed archive contains the query receipts, a catalog-neighbor CSV, synthesized JSON, a SQLite snapshot, and SHA-256 verification. The catalog audit reused the Roman timing and color archives.

The final archive is `/Volumes/RomanSweep/archives/source-820-catalogs/20261212T034700Z/`. SQLite run 88 completed the query and run 90 completed the offline assessment. The ledger also retains the initial query, which had a Gaia short-timescale schema mismatch, and the first offline assessment, which used the wrong field name for the prior stellar report. The final query and offline retry resolved both. The final SQLite snapshot passed `PRAGMA integrity_check`, and all 39 SHA-256 entries verified. Peak container usage across the final stages was 173 MiB and 0.66 CPU cores.
