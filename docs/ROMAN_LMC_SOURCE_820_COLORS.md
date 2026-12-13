# Dataset Q colors for WFI01 source 820

The follow-up targets ICRS position `(80.37408444°, −69.53226685°)`, the position frozen in the [Source 820 timing audit](ROMAN_LMC_SOURCE_820.md). Dataset Q contains eight imaging bands from Roman program 1006, CAR-138. The earlier cache inventory had only F146 coverage at this source. [STScI commissioning visit lists](https://roman-docs.stsci.edu/roman-news-hub/roman-commissioning-datasets)

## Coverage and acquisition

The coverage stage ranks the official visits by nominal detector footprint and requests only ASDF header ranges. It projects the target through each calibrated WCS and requires at least 125 pixels of detector margin. The signed archive location, object ETag, and header checksum identify each verified product. The acquisition stage requires a successful SQLite coverage checkpoint before it requests any science arrays.

The first acquisition takes the best verified footprint per band and a second footprint in each of F062 and F213 to test the longest color baseline. Each retained cutout contains 241 × 241 native pixels in the science, error, and DQ arrays, together with WCS and Level 2 calibration. Only byte ranges needed to recover those arrays are requested. A bounded retry can choose up to four unused, preverified footprints after checking the initial results.

The source had calibrated WCS coverage in **F062, F087, F106, F129, F146, F158, F184, and F213**. All 40 probed headers passed the margin check. The best footprint in every band was on WFI14, roughly 1,917 pixels from the nearest detector edge. The two additional color checks used WFI11. SQLite run 78 sealed the footprints before run 79 verified the ten first-pass cutouts, which transferred 175,205,322 bytes in archive ranges.

## Photometry

Photometry uses the established neighbor-subtracted, weighted three-pixel aperture and trains the band-specific PSF on separate local reference stars. It propagates the Level 2 pixel errors, local PSF mismatch and aperture response, differences between separately trained PSFs, and absolute calibration uncertainty. A detection requires flux greater than three times the propagated error. Dithers that disagree by over three measurement errors are flagged.

The independent aperture check registers the Q stamp against nearby stars in the sealed Dataset M patch. It masks detected neighbors in the sky annulus and uses separate isolated stars to measure growth from three and four pixels to six pixels. The uncertainty includes the growth-curve scatter, the difference between the two radii, the delivered calibration uncertainty, and a 7% scale allowance for flux beyond six pixels. This check supplies a measurement when the PSF method is inconclusive and the aperture criteria pass. Where both methods qualify, they must agree within three combined errors. The archived exposure table retains both estimates.

The color errors also give a sensitivity estimate with a 0.060-mag scale per band, drawn from the earlier F146 semiamplitude. The color exposures are non-simultaneous and this scale is approximate. The continuum comparison uses a normalized blackbody evaluated at the published pivots of the seven narrower filters, with a separate smooth reddening sensitivity check. It describes the observed spectral slope. Commissioning throughput can vary with wavelength and detector, especially at F062 and F087. [WFI filter pivots](https://roman-docs.stsci.edu/roman-instruments/the-wide-field-instrument/observing-with-the-wfi/wfi-optical-elements) · [Commissioning data considerations](https://roman-docs.stsci.edu/roman-news-hub/roman-commissioning-datasets/commissioning-data-considerations)

## Verified colors

The first pass produced no qualified detections. Most 241-pixel WFI14 cutouts provided too few clean stars for a local PSF, and the two WFI11 fits had large propagated PSF uncertainties. The bounded retry retained four 481 × 481 stamps on WFI01 in F062, F106, F158, and F213. The retry added 92,023,852 bytes of archive traffic. The full set contains 14 verified cutouts and is about 15 MiB on disk.

| Filter | Qualified measurements | Flux (μJy) | AB magnitude |
| --- | ---: | ---: | ---: |
| F062 | 1 | 27.82 ± 9.00 | 20.289 ± 0.351 |
| F087 | 0 | — | — |
| F106 | 1 | 19.81 ± 2.03 | 20.658 ± 0.111 |
| F129 | 0 | — | — |
| F146 | 0 | — | — |
| F158 | 1 | 15.18 ± 2.67 | 20.947 ± 0.191 |
| F184 | 0 | — | — |
| F213 | 2 | 5.58 ± 0.64 | 22.034 ± 0.125 |

The table gives the extraction errors before the non-simultaneous phase allowance. The adopted F062 measurement comes from WFI11 and clears the three-error cut by a small margin. The WFI01 retry in F062 had two flagged core pixels. Both WFI11 and WFI01 measured F213, at 4.94 ± 0.55 and 6.22 ± 1.12 μJy, with agreement within 1.03 combined errors. At F158 the scene aperture gave 15.18 ± 2.67 μJy. The independent growth-corrected result was 11.05 ± 1.51 μJy and quantifies additional sensitivity to the local extraction.

With the phase allowance, **F062 − F213 = −1.74 ± 0.38 mag** and **F106 − F213 = −1.38 ± 0.19 mag**. The latter uses the more precise F106 detection and is independent of the choice of the F158 extraction. The source has a blue optical-to-infrared slope. Under the pivot-wavelength blackbody approximation, the unreddened grid minimum is at approximately 12,400 K with χ² 5.58 for two degrees of freedom. The 6,500–8,500 K grid is only about two χ² units above the global minimum. Models at or below 4,500 K fit substantially worse even with free positive reddening (minimum χ² 41.79). Four broad-band measurements and commissioning systematics leave the effective temperature and reddening poorly constrained.

The blue colors disfavor a **cool, low-mass eclipsing pair**. Together with the 1.591-hour waveform and weak evidence for alternating minima at 3.182 hours, they make pulsation the stronger working hypothesis. The colors remain compatible with an unresolved binary containing warmer stars, and the data leave the pulsation subtype open. Short-period eclipsing pairs of cool M dwarfs are known, and the OGLE LMC catalog includes pulsators with additional eclipsing or ellipsoidal signals. [Ultrashort M-dwarf eclipsing binaries](https://academic.oup.com/mnras/article/425/2/950/1201698) · [OGLE LMC δ Scuti study](https://acta.astrouw.edu.pl/Vol73/n2/a_73_2_1.html)

## Replay

```bash
run="$(date -u +%Y%m%dT%H%M%SZ)"
bash scripts/run_roman_lmc_source_820_q.sh coverage "$run" &&
  bash scripts/run_roman_lmc_source_820_q.sh acquire "$run" &&
  bash scripts/run_roman_lmc_source_820_q.sh measure "$run"
```

The runner reuses the certified Docker image with 1.5 CPUs, 2 GiB memory, 2 GiB memory plus swap, and one numerical thread. Archive requests are enabled for the header and cutout stages. Photometry runs with `--network none` and read-only science inputs. Run `retry` and then `measure` on the same run ID if a needed band has a spare, preverified footprint.

The verified run is in `/Volumes/RomanSweep/archives/source-820-q/20261212T024718Z/`. SQLite runs 78–82 contain the coverage, cutout, first fit, dither retry, and final analysis checkpoints. The archive contains the 14 ASDF files, coverage and measurement reports, resource traces, a SQLite snapshot, and SHA-256 verification.
