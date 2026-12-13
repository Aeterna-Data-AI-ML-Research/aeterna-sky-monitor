# WFI01-820

**Status** · **Tier 3 (exploratory)** in the [v2026.2.1 receipt for run `20261212T174900Z-policy`](files/verification-gate-receipt.json). The periodic signal repeated independently, and its phased difference-image centroid is consistent with the target. Stage 3 remains a warning. The saturated giant OGLE-LMC-LPV-45339 has no wing leakage bound supported by both empirical PSFs, and source 931 exceeds the leakage budget at both aliases. Stage 3 blocks Tier 1A. Stage 5 remains open for subtype classification. [Verification SHA-256 manifest](files/verification-SHA256SUMS)

| Measurement | Result |
| --- | --- |
| ICRS position | RA 80.374084443°, Dec −69.532266847° |
| Verified F146 visits | 646 total. 242 discovery and 404 holdout visits (114 sealed independent plus 290 additional late visits). |
| F146 period aliases across 12.6 days | **1.5998245 h** and **1.5914158 h**. Their conditional GP alias weights are 76.83% and 23.10% in the primary fit, and 59.81% and 40.16% after subpixel correction. |
| Flux semiamplitude | 4.16 ± 0.27 percentage points (pp) in the sealed November 30 sequence. The two late cohorts give 4.13 and 4.37 pp after subpixel correction. |
| Phased difference-image centroid | Offset of 0.030 native pixels (3.3 mas) from the target centroid, with 2D p = 0.926. |
| Correlated-noise comparison | Δ(2 ln L) = 164.41 in favor of a periodic model. Matérn-3/2 correlation timescale of 7.76 min. |
| Dataset Q color | F106 − F213 = −1.38 ± 0.19 AB mag using the archived diagonal error estimates. F106 has one usable exposure. |
| Catalog checks | Zero known variable matches within 2.0″ across 25 catalog checks. No catalog period matches the photometric or doubled period within 5.0″. |

The locked 1.59096-hour waveform repeated in 114 usable visits held out of the original search (p = 1.22 × 10⁻⁴). The 646-visit audit found two plausible periods because the roughly 12.6-day gap leaves the number of elapsed cycles uncertain. A separate 290-visit test of the weak 1.249-hour feature gave 0.18 ± 0.15 pp (p = 0.186) after correcting for frame gain and neighbor 806. The secondary period remains unconfirmed.

**Nearby catalog sources** · OGLE-LMC-LPV-45339 lies 2.76″ northeast. OGLE classifies it as an oxygen-rich AGB OSARG and lists a 72.06-day primary period with an I-band amplitude of 0.070 mag. The current OGLE table gives intensity-mean I = 14.292 mag and V = 16.749 mag. The archived VizieR row gives I = 14.259 mag. The 12.6-day Roman gap spans about 17.5% of the primary cycle, so the giant’s brightness can change the PSF-wing baseline across epochs. The archived SIMBAD cone also contains OGLE J052130.48-693156.9 (`Be?`), a distinct source at 3.744″ (about 34 WFI pixels), beyond the 2.0″ association radius. [OGLE identification table](https://www.astrouw.edu.pl/ogle/ogle3/OIII-CVS/lmc/lpv/ident.dat) · [OGLE OSARG parameters](https://www.astrouw.edu.pl/ogle/ogle3/OIII-CVS/lmc/lpv/OSARGs.dat)

## Files

- [F146 finder image and phase-folded light curve](files/card_WFI01_820.png)
- [Original source measurements and follow-up results](files/measurements.json)
- [F146 light curves for both follow-up samples](files/light_curves.csv)
- [Validated v2026.2.1 gate receipt for 20261212T174900Z-policy](files/verification-gate-receipt.json)
- [646-visit detector history](files/detector-history.csv)
- [Native-pixel PSF wing injection results](files/psf-wing-injections.csv)
- [SHA-256 checksums for the verification downloads](files/verification-SHA256SUMS)
- [Manuscript by Moran Zavdi](MANUSCRIPT_ROMAN_WFI01_SOURCE_820.md)
