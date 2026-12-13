# Archive follow-up of LMC1272-field-58

**An archival MUSE exposure covers source 58. Its extracted spectrum cannot constrain stellar gravity or radial velocity.** The HST and JWST footprint queries at CADC completed with zero covering products. The Roman measurements imply dwarf-like luminosity if the source belongs to the LMC. Membership remains unverified.

The search used the sealed Roman coordinates **80.08332824°, -69.21715530° (ICRS)** from the [Level 4 catalog cross-match](ROMAN_LMC_SOLAR_L4_CROSSMATCH.md). Photometric and astrometric catalogs were searched to 5″, with a 0.40″ association radius.

| Archive or catalog | Result |
| --- | --- |
| HST via CADC and Hubble Legacy Archive | Zero products in the exact-position queries. CADC returned 30 WFPC2 image products in a 120″ context search. The closest parsed detector footprint stops 108.4″ from the source. |
| JWST via CADC | Zero products with footprints intersecting the 0.20″ target cone. The MAST footprint queries timed out, and the ESA archive returned a downtime page. |
| ESO MUSE | One cube covers the target. Exposure 58.1 s, barycentric air wavelength coverage 4750–9350 Å. |
| Gaia DR3 | Seven sources within 5″ and zero positional matches. The nearest is 2.29″ after approximate propagation to the Roman epoch. |
| VISTA VMC DR6 | Three sources within 5″ and zero positional matches. The nearest is 2.23″ away. |
| Hubble Source Catalog v3 and DES DR2 | Both cones completed with zero rows. |
| SIMBAD | Carbon star [KDM2001] 3401 is 4.00″ away. Its published radial velocity belongs to the neighbor. |
| SMASH DR2 | Twenty sources in the 5″ cone and zero positional matches. The nearest is 1.465″ away and has \(g=21.870\pm0.039\) mag. The separate deep-table query timed out. |
| NOIRLab Source Catalog DR2 | Six sources in the 5″ cone and zero positional matches. The closest catalog position is 1.349″ away. |

Footprint searches refer to the public products and endpoints tested. [CADC HST and JWST archive query service](https://www1.cadc-ccda.hia-iha.nrc-cnrc.gc.ca/en/doc/tap/) · [Hubble Legacy Archive](https://hla.stsci.edu/hla_help.html) · [ESO spectral archive](https://archive.eso.org/tap_obs/examples/) · [VMC DR6 data](https://cdsarc.cds.unistra.fr/viz-bin/cat/II/375) · [SMASH archive](https://datalab.noirlab.edu/data/smash) · [NOIRLab Source Catalog](https://datalab.noirlab.edu/data/nsc)

## What the MUSE data show

ESO provided a 4.8″ radius, 64.8 MiB native data and variance cutout for `ADP.2016-06-16T23:21:30.568`. Its companion white-light image gave **41 Gaia astrometric references**. The WCS translation had magnitude 1.21″ and the matched-reference RMS was 0.079″. The field-derived PSF FWHM was about 1.40″. The nearest prominent white-light source lies 2.31″ from the registered target. [ESO DataLink record](https://archive.eso.org/datalink/links?ID=ivo%3A%2F%2Feso.org%2FID%3FADP.2016-06-16T23%3A21%3A30.568)

| Extraction | Measured flux density near 6300 Å (μJy) |
| --- | ---: |
| Joint PSF, field-scale plane | -45.0 |
| Local PSF, quadratic background | +13.8 |
| 0.6″ aperture, local plane | +33.8 |
| 0.8″ aperture, local plane | +42.6 |
| Joint PSF with two additional SMASH neighbors | −43.3 |

Adding the SMASH neighbors at 1.465″ and 2.243″ to the joint PSF left the large negative continuum residual in that model. The forced flux changes sign and amplitude with background modeling. The ten nearby control positions show **14.4 μJy** robust scatter in the same wavelength window, compared with source 58’s **1.61 ± 0.12 μJy** in the broadly overlapping Roman F062 filter. The extraction therefore yields no credible source-specific continuum, gravity diagnostic, radial velocity, or upper limit. The CSV retains the forced measurements and sensitivity variants for audit.

## Conditional luminosity and membership

Roman F106 is **23.117 ± 0.085 AB mag**. Taking the LMC distance modulus as 18.477 mag and allowing the earlier extinction scenario of 0–0.60 mag in `A_V` gives absolute F106 of **4.42–4.64 AB mag** before the measurement error. The Sun is 4.51 AB mag in F106. This luminosity favors a dwarf-like star conditional on that distance and extinction range. Neither the MUSE extraction nor the astrometric catalog search supplies a target-specific distance, motion or radial velocity. The candidate remains exploratory. [LMC distance measurement](https://arxiv.org/abs/1903.08096) · [Solar absolute magnitudes](https://mips.as.arizona.edu/~cnaw/sun)

## Reproduce

```bash
run=$(date -u +%Y%m%dT%H%M%SZ)
for stage in archive retry photometry spectrum register photometry-direct analysis; do
  bash scripts/run_roman_lmc_source_58_archive.sh "$run" "$stage" || exit 1
done
```

Reference run `20261213T084350Z` lives under `tmp/roman-lmc-source-58-archive/`. The Docker science replay used `--network none`, 1.5 CPUs, a 2 GiB memory and memory-plus-swap ceiling, one numerical thread, and read-only inputs. The archive stages retained raw query responses, a checksummed bounded MUSE cutout, and the white-light reference. Earlier extraction attempts are preserved. The final replay adds the extraction, neighbor queries, and membership summary to the inherited SQLite ledger. All seven stage manifests verified and the final SQLite integrity and foreign-key checks passed.
