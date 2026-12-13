# Astrophysical review of LMC1272-field-58

13 December 2026

**Roman repeatedly detects a source with roughly solar F106 luminosity if it lies in the LMC. Its light profile is broader than expected for a single point source, and the archival spectrum cannot determine surface gravity or membership.** The evidence supports an exploratory solar-color candidate. A yellow-dwarf classification remains provisional.

The target is at **80.08332824°, −69.21715530° (ICRS)**. The identifier refers to source 58 in the field around LMC-1272. The photometric evidence comes from Roman commissioning Dataset Q, program 1006. [Level 4 cross-match](ROMAN_LMC_SOLAR_L4_CROSSMATCH.md) · [Verification replay](ROMAN_LMC_SOLAR_VERIFICATION.md)

## 1. Detection and source shape

Thirteen usable Level 4 measurements in seven filters agree on the position. The median displacement from the target coordinate is **0.039″**, and the largest separation between any two measured positions is **0.093″**. The closest other Level 4 source is **0.733″** away in the products checked. Four of the 13 measurements come from individual detector catalogs and nine from skycell catalogs, whose inputs can overlap. These counts support a reproducible source position and should not be treated as 13 independent morphology measurements.

The main new result is that **11 of 13 rows are flagged `is_extended`**. The Roman test compares the ratio of flux measured in 0.4″ and 0.2″ radius apertures against the ratio expected for a point source. Both F087 detector exposures are flagged, so the excess light outside the core is present in native detector catalogs as well as mosaics. Both F062 exposures are unflagged for extension but have a median PSF reduced χ² of **13.46**, versus **4.18** in the comparison rows. Thus the unflagged band also warrants a pixel-level PSF check. [Roman source catalog measurements and flags](https://roman-pipeline.readthedocs.io/en/latest/roman/source_catalog/main.html)

| Filter | Adopted AB mag | Catalog type | Extended rows, target / comparison | Median outer-to-inner aperture flux ratio, target / comparison |
| --- | ---: | --- | --- | --- |
| F062 | 23.386 ± 0.082 | Detector | 0/2 · 4/26 | 1.16 · 1.09 |
| F087 | 23.234 ± 0.082 | Detector | 2/2 · 8/24 | 1.56 · 1.14 |
| F106 | 23.117 ± 0.085 | Skycell | 2/2 · 0/3 | 1.53 · 1.03 |
| F129 | 23.083 ± 0.085 | Skycell | 2/2 · 0/3 | 1.62 · 1.08 |
| F146 | 23.177 ± 0.080 | Skycell | 2/2 · 2/7 | 1.82 · 1.25 |
| F158 | 23.050 ± 0.087 | Skycell | 2/2 · 2/3 | 1.87 · 1.61 |
| F184 | 23.096 ± 0.115 | Skycell | 1/1 · — | 2.38 · — |

Comparison rows come from other matched candidates in the same field and catalog products with formal PSF S/N ≥ 5. They describe the local behavior of the catalog. The comparison sample is small, repeats some stars, and has no explicit brightness or crowding match. One F129 comparison row has a nonpositive inner-aperture flux and is excluded from the flux ratio. The native-pixel hygiene audit found zero flagged cores in the 13 adopted checks. A close blend, structured background, an extended object, or a local PSF mismatch could each produce the observed shape and bias the reported colors. The archived catalog rows alone cannot distinguish them. [Source verification diagnostics](ROMAN_LMC_SOLAR_VERIFICATION.md)

## 2. What the colors and brightness imply

The fixed, unreddened solar template with a free magnitude offset gives **χ² = 9.33 for 6 degrees of freedom** across the seven bands after a 0.08 mag per-band template allowance. This makes a solar-like broadband shape plausible. The shape alone leaves temperature, metallicity and gravity poorly constrained. The existing A5 V and M7 V checks use two main-sequence templates and provide no dwarf–giant comparison. F213 has no adopted detection or calibrated upper limit in the reviewed tables. [Willmer solar AB magnitudes](https://mips.as.arizona.edu/~cnaw/sun) · [Solar candidate verification](ROMAN_LMC_SOLAR_VERIFICATION.md)

Two color checks expose the uncertainty behind the fit. **F062−F106 = +0.268 ± 0.118 mag**, compared with +0.15 for the solar template. **F106−F184 = +0.021 ± 0.143 mag**, compared with −0.30 for the Sun. The latter is redder by 0.32 mag, about 2.25 formal standard deviations with diagonal errors. F184 has one adopted measurement and carries the extension flag. The original local aperture and catalog give F062−F106 of about 0.00 and +0.27 mag respectively. They share underlying data, and the individual magnitude differences reach +0.52 mag in F062 and −0.34 mag in F158. Accordingly, catalog uncertainties describe the adopted photometry, with cross-band systematics and covariance still to be measured. A temperature, extinction, or G-dwarf subtype quoted to high precision would exceed the evidence. [Level 4 photometry comparison](ROMAN_LMC_SOLAR_L4_CROSSMATCH.md)

At the LMC distance modulus of **18.477 mag**, assuming a mild foreground screen with \(A_V=0\)–0.60 mag and \(A_{106}\simeq0.37A_V\), the measured F106 gives **\(M_{106}=4.42\)–\(4.64\) AB mag**, with a separate ±0.085 mag photometric uncertainty. The Sun has \(M_{106}=4.51\) AB mag. The source would emit about **0.89–1.09 times the Sun’s F106 luminosity** over that extinction range. This is a band luminosity, with radius depending on the surface flux. For example, two unresolved equal-flux components at the assumed distance would each contribute about 0.44–0.54 solar F106 luminosities. [Geometric LMC distance](https://arxiv.org/abs/1903.08096) · [Solar absolute magnitudes](https://mips.as.arizona.edu/~cnaw/sun)

For illustration, fixing the F106 surface flux to the solar value gives the following distance–radius trade-off. The distances use the mild extinction range above. The last two columns instead hold distance fixed at the LMC and use approximate extinction coefficients for an ordinary screen. The large-extinction rows show the scale of the effect and carry no fitted extinction estimate. [Cardelli, Clayton and Mathis extinction law](https://doi.org/10.1086/167900)

| Assumed radius | Distance with mild extinction | Required \(A_V\) at the LMC | Added F062−F106 reddening |
| --- | ---: | ---: | ---: |
| 1 R☉ | 48–53 kpc | 0.35 mag | 0.17 mag |
| 3 R☉ | 143–158 kpc | 6.8 mag | 3.3 mag |
| 5 R☉ | 238–263 kpc | 9.8 mag | 4.8 mag |

A large star with solar-like surface brightness at the LMC distance would have to be dimmed substantially. The required ordinary dust screen would also redden its color by far more than observed. This weighs against that particular giant model. The trade-off still permits a cooler or fainter foreground dwarf, a more distant luminous star, or composite light. No target-specific distance enters the calculation.

## 3. Independent evidence and membership

The previous archive search found no counterpart within the adopted 0.40″ radius in Gaia DR3, VISTA VMC, or the completed SMASH query. The nearest sources are **2.29″**, **2.23″**, and **1.46″** away, respectively. These neighbors supply no usable astrometry or colors for source 58. The exact-position CADC footprint queries returned zero covering HST or JWST products. Some alternate archive queries timed out, including the separate SMASH deep-table query. [Archive query receipts and coverage limits](ROMAN_LMC_SOURCE_58_ARCHIVE.md)

One 58 s ESO MUSE exposure covers the target. Its seeing is approximately **1.40″** after registration against 41 Gaia references. At 6100–6500 Å, changing the extraction moves the forced flux density from **−45.0 to +42.6 μJy**. Ten nearby controls return a robust scatter of **14.4 μJy**, about nine times the candidate’s Roman F062 flux density of **1.61 ± 0.12 μJy**. The archive data provide no credible continuum, gravity-sensitive line measurement, radial velocity, or calibrated upper limit for the target. The radial velocity of the cataloged carbon star 4.00″ away applies to that separate source. [MUSE extraction audit](ROMAN_LMC_SOURCE_58_ARCHIVE.md) · [ESO observation metadata](https://archive.eso.org/datalink/links?ID=ivo%3A%2F%2Feso.org%2FID%3FADP.2016-06-16T23%3A21%3A30.568)

## 4. Classification and decisive tests

| Question | Assessment |
| --- | --- |
| Is there a reproducible Roman source? | Yes. Its catalog positions agree across bands and product types. |
| Is it a single star? | Unresolved. The broader profile in two native F087 exposures makes the blend or extension test the highest priority. |
| Are its colors compatible with a solar-like star? | Yes, at the current precision. Red-band leverage and measurement-dependent colors limit classification. |
| Do the data distinguish a dwarf from a giant? | The luminosity favors a dwarf under the LMC distance and mild-extinction assumptions. A direct gravity measurement is unavailable. |
| Is it an LMC member? | Unverified. There is no target-specific distance, proper motion or reliable radial velocity. |
| Does it qualify as a confirmed discovery? | The existing verification receipt is `TIER_3_EXPLORATORY`. Only Stage 0 provenance passed. Stages 1–6 lack the evidence for a formal pass, including the Stage 5 physics classification. |

The best next test uses existing Dataset Q pixels. Fit a single empirical PSF, a blend with free component positions shared between exposures, and a modestly extended profile. Use the same nearby-source and background model for all three. Train the PSF on isolated field stars, match controls by brightness and crowding, and compare predictive residuals across separate visits. Native F062 and F087 are the first test. Repeat on red-band native frames where the source core is covered. If a point-source or blend solution is reproducible, recompute the SED for the recovered component with correlated photometric errors. Source-resolved astrometry would then test membership, and a clean spectrum with gravity diagnostics and radial velocity would test class and kinematics together. A fresh spectrum would need exposure and resolution estimates based on crowding as well as photon statistics, given the background sensitivity of the existing cube.

## Provenance and execution

This review recomputed the catalog counts, aperture ratios, colors, and conditional luminosity scenarios from checksum-verified inputs. The audit JSON is `tmp/roman-lmc-source-58-deep/20261213T124653Z/archived_evidence_audit.json` and records input hashes. Reference run IDs are `20261213T081153Z` (initial screen), `20261213T082252Z` (Level 4), `20261213T083847Z` (verification), and `20261213T084350Z` (archive and MUSE). The prior Docker runs retain their SQLite ledgers. The Docker daemon failed to start with its virtual disk filesystem read-only and the host system volume nearly full. The source-shape review therefore uses archived catalog measurements. A new native-pixel model fit and new stellar-template fits remain unexecuted.
