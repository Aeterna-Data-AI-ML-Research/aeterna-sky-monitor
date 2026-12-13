# Two Roman LMC periodic signals under review

12 December 2026 · Dataset M · F146 · PID 1018

**Prioritize WFI09-180283 for another epoch.** Its signal repeats on disjoint WFI09 visits and peaks at the target. Nearby bright stars have heavily flagged cores, and the [subsequent analysis](WFI09-180283/review/README.md) finds an inconclusive WFI08 phase test and a centroid offset of 0.188 px. **Withhold WFI05-83636 from the novelty list.** Its apparent 3.77-hour variation persists, but a published EROS-2 variable lies 0.637″ away and a possible alias is close. Neither result establishes a new pulsator.

[Updated 180283 analysis including WFI08 re-extraction](WFI09-180283/README.md) · [Search and shortlist](README.md) · [Catalog counts](pair_catalogs.csv) · [Full-size figure](pair.svg)

| Source | ICRS RA, Dec in degrees | Trial P and 2P in hours | Spatial evidence | Time evidence | Variable catalogs within 2″ |
| --- | --- | --- | --- | --- | --- |
| WFI09-180283 | 80.2430716874, −69.2294878773 | 1.677636, 3.355272 | Target favored, neighbor masks limit exclusion | Repeats on WFI09. WFI08 falls within propagated phase uncertainty | No variable entry returned in the completed checks |
| WFI05-83636 | 80.2921145767, −69.3557150881 | 3.773281, 7.546562 | Target favored less securely. PSF result changes under stricter masks | Split repeat only | EROS-2 lm0010n24210, 1.736184 h. Association unresolved |

![Phase-folded apertures and signed pixel fits for the later halves and extra WFI09 visits](pair.svg)

## Which observations count?

The input search is `outputs/roman-lmc-class-search/20261212T112900Z`. We checked 438 native packs per detector and the corresponding 876 ASDF headers against their acquisition or archive hashes. The visit IDs, detector, filter and header start times matched the official Dataset M clock. Each 438-visit sample spans 21.143 hours with gaps from 2026-11-29 23:24:38.435 UTC. The two detectors share visit times. A further 141 WFI09 target stamps had separate visit IDs and verified checksums, with 135 usable. They interleave the same observing window. Earlier work already inspected these images.

The 136 earlier WFI08 measurements come from the archived light curve. This first audit used the archived WFI08 photometry. The [follow-up](WFI09-180283/README.md) re-extracted the pixels and identified an unstable throughput correction. WFI09 development 5025 is 0.0148″ from 180283. Its earlier 20-visit localization was unresolved. We count that association once and exclude it from the additional visit totals. No comparable independent WFI05 sample was available in this audit.

## How well does the signal repeat?

We reproduced the discovery frequency and phase from the first 219 scheduled visits of each archived curve and fixed both for the tests. Period decimals identify the tested grid points. Their precision does not represent an ephemeris uncertainty. Full-series noise estimation and earlier inspection mean these checks are retrospective.

| Sample | Usable | Fixed-phase semiamplitude | Phase offset in cycles when freed | Leave-one-hour-out range | One-hour block p |
| --- | ---: | ---: | ---: | ---: | ---: |
| 180283 first half | 216 | 2.526% | Reference | — | — |
| 180283 later half | 218 | 1.949% | +0.012 | 1.845–2.060% | 0.00195 |
| 180283 extra WFI09 | 135 | 2.115% | −0.015 | 2.081–2.178% | 0.000092 |
| 180283 earlier WFI08 | 136 | −1.578% | +0.356 | −1.890 to −1.185% | 0.969 |
| 83636 first half | 181 | 0.404% | Reference | — | — |
| 83636 later half | 176 | 0.705% | −0.010 | 0.659–0.756% | 0.00195 |

Signed semiamplitude measures the projection onto the unit discovery waveform as a percentage of baseline flux. A negative value opposes the prediction. The WFI08 phase discrepancy could reflect period uncertainty accumulated over the long gap, instrumental effects, or a changing waveform. The leave-out range deletes each block's contribution to the centered score. The separate scene checks in `assess.json` refit nuisance terms for every deletion.

The one-sided null flips the signs of whole blocks of the centered projection, assuming block sign symmetry. We enumerate all combinations up to 16 blocks and use 65,536 seeded draws otherwise. With two-hour blocks there are only five later-half groups per star, so both p-values rise to 0.03125. Extra WFI09 gives 0.00293. No comparable normalized projection exceeded the candidate's in 350 eligible WFI09 or 38 WFI05 comparison series at the same respective template. These are conditional checks after selection, with limited independent time coverage. They do not measure a survey-wide false-alarm rate or the probability of novelty.

## What do the pixels show?

The 33 × 33 stamps had zero SATURATED or PERSISTENCE flags. Minimum target distances to a detector edge exceeded 761 and 1,459 px for WFI09 and WFI05 respectively. We excluded any nonzero DQ, nonfinite science/error or nonpositive error within 1.75 px. Four WFI09 and 81 WFI05 discovery-sequence visits failed this check. Six additional WFI09 visits failed. Flagged cores included jump detections and, on WFI05, telegraph noise with DO_NOT_USE. The stricter 3 px mask retained 431 and 282 visits respectively, plus 135 additional WFI09 visits.

We trained separate fourfold oversampled empirical PSFs from first-half comparison stars only, using 573 stamps from 11 stars on WFI09 and 225 from six on WFI05. The native-pixel weighted scene fit includes forced catalog positions, nearby static peaks, a sloping background and position derivatives. We also regressed each native pixel on the locked wave and a cubic polynomial in subpixel position. The displayed map is a diagnostic of signal location with nominal errors. Its brightest pixel is the maximum signed amplitude divided by its error. No grid interpolation was applied.

- **180283.** The map maximum was at (16,16) in each half and the extra sample. Flux-weighted positive-core offsets relative to the median scene were below 0.09 px. Two bright Gaia neighbors lie about 8.7 and 11.1 px from the target. The combined modeled wing contribution at the trial phase was −0.085 and +0.076 percentage points for the later and extra samples. Joint PSF fits gave 1.855% and 2.117% after subpixel correction. The corresponding aperture fits gave 1.923% and 2.115%.
- **Neighbor limitation.** Jump flags affect the two bright neighbors frequently. Among stricter later/extra samples, only 3/215 and 1/135 had both neighboring 2 px cores clean. A direct neighbor aperture comparison is underpowered. Regressing on detector position, subpixel location, sky, neighbor mask counts and fitted neighbor flux still gave 1.887% and 2.108%. Using only the three pixels on the far side of the target core gave 1.987% and 1.842%. That argues against simple bleed. Neither a missing flag nor a truncated empirical PSF excludes unmodeled wings or an unresolved blend.
- **83636.** The map peak moved from (16,16) to (17,16). The positive-core centroid stayed within 0.14 px of the median scene. An aperture on the side away from the catalog position yielded 0.693% on 140 stricter later visits. A simultaneous fit including the EROS period gave 0.549% at P for 357 aperture measurements and 0.556% for 282 stricter measurements. The PSF projections fell from 0.429% to 0.257%. Treat the amplitude and localization as provisional.

## Catalog and alias audit

The two positions were queried directly in [OGLE](https://ogle.astrouw.edu.pl/ogle/ogle4/OCVS/lmc/), eight OGLE-III tables, [Gaia DR3](https://www.cosmos.esa.int/web/gaia/dr3), SIMBAD, [VSX](https://www.aavso.org/vsx/), MACHO, [EROS-2](https://cdsarc.cds.unistra.fr/viz-bin/cat/J/A%2BA/566/A43), ASAS-SN and VISTA VMC. We used a 2″ association radius, 10″ context except for direct VSX, and an initial 30″ Gaia query with linear proper-motion adjustment when available. Gaia variability checks included vari_summary and seven additional tables. Seven local OGLE identification lists provided a second positional check. The positive control recovered OGLE-LMC-RRLYR-12442 and its approximately 0.4926-day period in OGLE, Gaia and VSX.

- **180283.** No cataloged variable was returned at the position, so there was no catalog period there to compare to P or 2P. Nearby general Gaia DR3 entries 4658273979738377984 and 4658273979707312640 are approximately 0.940″ and 1.154″ away after propagation. A missing variability flag does not establish constant flux.
- **83636.** Gaia DR3 4658270367624944640 is 0.019″ away after propagation. A separate positional match in [EROS-2 table 2](https://cdsarc.cds.unistra.fr/viz-bin/ReadMe/J/A%2BA/566/A43?format=html) is **lm0010n24210**, record 61180, at (80.29219°, −69.35589°). We reproduced the cone result by scanning all 150,115 rows of the same catalog. Its published 0.072341 d is 1.736184 h, different from P and 2P. The catalog position projects 5.9 Roman pixels away. The joint model gives only 0.010% of the target baseline at the Roman period at that forced position. Catalog astrometry in a crowded scene leaves the identity open.
- **Daily alias.** Fitting the exact EROS period instead of the Roman period worsens the aperture BIC by 150.63. If the EROS frequency is a one-cycle-per-day alias of the second harmonic, the implied period is 48 / (24 / 1.736184 − 1) = 3.743151 h. It differs from the Roman trial by about 1.81 minutes. Its BIC is only 5.20 higher, falling to 4.51 with stricter masks. These descriptive fits assume independent residuals and compare a selected grid period to fixed alternatives. The alias remains plausible.
- Adding a sinusoid at 2P alongside P increased aperture BIC by 10.69 for 180283 and 10.41 for 83636. Both data sets favor the simpler waveform. Equal-depth binaries remain possible.

**Next discriminating observation.** For 180283, use another epoch with clean bright-neighbor cores and test phase transfer with a period uncertainty interval. For 83636, compare the EROS time series and astrometry against the Roman field, then test 3.743151 and 3.773281 h on a longer disjoint baseline. Keep both sources out of confirmed-discovery counts.

## Evidence and replay

The archives are under `outputs/roman-lmc-pair-audit/`. Primary run `20261212T120650Z` includes the visit and catalog receipts, extracted arrays, fitted fluxes and maps, `time.json`, `spatial.json`, `assess.json`, `eros_full.json`, `diagnostics.json`, SQLite history and resource logs. Four failed attempts to retrieve the full EROS table remain in SQLite. The successful Harvard VizieR response passed the row-count and unique-record checks. The archive keeps its query, response hash and nearest rows. Run `20261212T121950Z` holds the mask test in `stress.json` and its separate ledger. Each archive has a SHA-256 manifest.

Use the existing pinned image and read-only Roman inputs with both volumes mounted. Docker limits are 1.5 CPUs, 2 GiB including swap and one numerical thread. Only catalog and full-table stages use the network. The scripts use separate Docker volumes for live writes and verified export through the project’s `tmp/`. Catalog results can change on replay.

```bash
set -eu
run=$(date -u +%Y%m%dT%H%M%SZ)
for step in extract catalogs timing crosscheck spatial assess diagnostics seal
do
  bash scripts/run_roman_lmc_pair_audit.sh "$step" "$run"
done
bash scripts/archive_roman_lmc_pair_audit.sh "$run"
extra=$(date -u +%Y%m%dT%H%M%SZ)
bash scripts/run_roman_lmc_pair_audit.sh stress "$extra" "$run"
bash scripts/archive_roman_lmc_pair_audit.sh "$extra"
for id in "$run" "$extra"
do
  (cd "outputs/roman-lmc-pair-audit/$id" && shasum -a 256 --check --quiet SHA256SUMS && sqlite3 -readonly progress.sqlite3 'PRAGMA integrity_check')
done
```
