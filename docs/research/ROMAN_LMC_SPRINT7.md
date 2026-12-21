# Sprint 7 · WFI09 fresh 2986

**Conclusion.** Independent F146 observations support a brightness change near this source. A stable period, a specifically irregular light curve and a new astrophysical classification all remain unverified. No production threshold, verification tier or website claim changed.

The target is the **fresh** WFI09 patch source 2986 at ICRS (80.19952655394724°, −69.1455055942107°). The detector in its name refers to its discovery field.

## Catalog search

All 25 entries in the production catalog roster were checked at 2″ for associations and 5″ for context. Eighteen queries used live services, including an OGLE OCVS retry after HTTP 502. Seven OGLE-IV class lists were checked against the frozen Sprint 3 SHA-256 inventory. The full list, including zero rows, is in `catalogs.csv`. The raw service responses are in `catalog_receipts/`. The first query ledger entry records the original 5″ search metadata, while the final summary distinguishes the 2″ association cut from the 5″ query radius. The successful OCVS retry is preserved separately.

| Evidence | Finding |
|---|---|
| Variable associations | Zero inside 2″. No secure period was available for a P or 2P test. |
| Gaia DR3 | 4658280233182610944 at 1.873″. No proper motion for this entry, no positive variability flag or variability-summary ID. |
| VISTA VMC | vmc J052048.20-690843.28 at 1.740″. |
| Context | Ten Gaia and four VMC entries inside 5″. Survey entries can refer to the same stars. |

The two nearest entries are about 17 and 16 WFI pixels away at 0.11″/pixel. Neither identifies the variable unambiguously. Gaia proper motions were propagated when present. The position search does not prove novelty or completeness at this magnitude.

## Independent coverage

The search used archived commissioning visit lists and nominal footprints of all 18 detectors. This inventory is limited to the locally available visit lists. All 795 Dataset M visits were included. The November 17 block was nominally outside by at least 57″ in all 216 visits. Three early WCS checks put the source outside by more than 435 pixels. The 579 November 29–30 pointings span the known epoch.

The Dataset Q search found 51 nominal F146 overlaps, of which 49 had at least 45 pixels of WCS margin. After checking product identity and WCS, the acquisition read only ASDF ranges for 81 × 81 science, ERR and DQ stamps. The 49 stamp requests accounted for 580,191,075 bytes in aggregate, with an 80 MiB per-product budget. ETags enforce consistency across byte ranges. Local SHA-256 values cover the retained extracts and headers. These partial reads do not establish whole-file MAST hashes. Two edge cases were excluded before pixel transfer. Three further measurements did not meet photometry requirements.

| Observation | Usable | Duration | Finding |
|---|---:|---:|---|
| Q · Nov 9 | 31/32 | 75.2 min | Median of last five points 40.7% above first five. Detector-stratified permutation p = 0.000061. |
| Q · Nov 10 | 15/17 | 39.5 min | No ordered change detected, p = 0.668. |
| M · discovery | 208 | 12.64 h span | Detrended 10-minute test p = 0.000244. 30-minute test p = 0.000732. |
| M · confirmation | 194 | 7.95 h span | Detrended 10-minute test p = 0.000244. 30-minute test p = 0.106. |

### What the images support

Use a fractional 3-pixel aperture with local sky, a clean core and limited wing masking, with 2.5 pixels as a sensitivity check. Registration uses field stars and requires at least three acceptable shifts per exposure. Some individual centroid fits warned or were unusable. Per-visit support and shifts are in `registration.json`. The formal errors in `Q_series.csv` exclude uncertainty in the comparison ensemble. The exploratory time-order statistic uses adjacent visits within five minutes, with a 16,384-draw shuffle restricted by detector and a two-night correction. Detector-preserving shuffles can still underestimate time-correlated noise.

Three of 18 local comparison stars also showed ordered changes on November 9. The target retained a rise of 41.0% after removing those three. This removal was a sensitivity check. The two disjoint nine-star halves gave 41.3% and 42.1%. The WFI08-only result was 40.3% over 26 points. The positive peak within six pixels of the target in the normalized late-minus-early WFI08 image (eight visits per stack) landed on the predicted pixel. This is a pixel-grid diagnostic, with no subpixel confidence bound. A linear trend removed the November 9 order signal (residual p = 0.331). A partial periodic cycle can produce the same pattern.

### Irregular variability

Use the original disjoint Sprint 4 windows and [Sprint 6](ROMAN_LMC_SPRINT6.md) light curve. Subtract a line separately in each window, rerun the 10-minute screen and require correlation of adjacent 30-minute block medians with p < 0.01 in both windows. Only blocks with at least three measurements and windows with at least ten adjacent block pairs qualify. Of 300 comparison stars, 220 had sufficient coverage in both windows and none passed both. The remaining 80 are underpowered. These were preselected quiet candidates, so this result does not calibrate a survey-wide false discovery rate.

**Next test.** Obtain another long, continuous same-band sequence and compare a frozen periodic prediction with a correlated-noise variability model. The independent rise strengthens the variability case, while the current timing results cannot distinguish irregular variability from a longer or multimode cycle.

## Reproduction

Run `bash scripts/run_roman_lmc_sprint7.sh replay` for offline analysis using the staged Sprint 7 and Sprint 4 inputs. The explicit `acquire` mode issues new requests in a separate directory. The fixed visit-count assertions guard this particular experiment. The analysis runs in the pinned Roman Docker image with network disabled, 1.5 CPUs, 2 GiB including swap, one numerical thread and seed 20261213. Catalog, header and cutout retrieval use separate network-enabled stages. No full-frame images were fetched.

Final batch `20261218T111427Z-sprint7` is under `outputs/roman-verification/`. The 151-entry SHA256SUMS has SHA-256 `fec77f252870b3b826f7ec9b872087cd89f760e4c52d582c5b34e0173db8d16e`. A staging copy of the local scene initially failed its digest check and was rebuilt from the verified original before analysis. The plot is a standalone SVG generated from the measured fluxes and the registered image. The final payload includes:

- `catalogs.csv`, `catalog_match.json`, `catalog_inputs.json` and raw receipts
- `footprints.csv`, `headers.json`, `stamps.json` and the native extracts
- `M_series.csv`, `irregular.json`, `controls.json`
- `Q_series.csv`, `Q_flux.npz`, `Q_order.json`, `sensitivity.json`, `Q_check.svg`, `Q_difference.npy`
- `progress.sqlite3` with coverage, catalog retrieval, WCS, pixel retrieval and analysis runs
