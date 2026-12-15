# A single dimming event on WFI09-156699

14 December 2026 · Roman Dataset M · PID 1018 · F146

**One exploratory lead.** WFI09-156699 (ICRS 80.164244691°, −69.164843459°, `Se21cba6d5c7bf636`) faded by about 3% near 19:35 UTC on 30 November. The last ten measured points had a median 3.09% below the normalized baseline. Coverage ended at 20:33:46 UTC, before a return to baseline was observed. We cannot measure a full duration or establish a period, an eclipse, a planet or a previously unpublished variable.

![Roman F146 measurements of source 156699 and nearby comparisons](WFI09-156699.svg)

## Where the signal came from

Two searches used the existing repository scorers without changing their thresholds.

1. **Previously untargeted positions.** We ran the source detector on the separate WFI09 reference exposure ending in 1001. Of 760 detections at least five pixels from the centers of the 380 archived 33 × 33 stamps and within 12 pixels on each axis, 95 lay within 0.25″ of the preexisting Sprint B input roster. The other 665 positions yielded 231,382 usable measurements across 438 checksum-verified visit packs. The three-pixel aperture used the detector WCS, ERR, DQ and an annular sky plane. Masked padding kept adjacent stamps separate. Partial sky annuli, crowding, and spurious detections near bright stars limit sensitivity. These positions do not amount to 665 confirmed distinct stars.
2. **Long-series event search.** We ran the [existing symmetric peak and flux change screen](NONPERIODIC_SEARCH.md) on 544 qualifying off-center series and 607 previously extracted series on WFI01–06, WFI09 and WFI10. The 607 comprise 30 each on WFI01–03, 40 each on WFI04, WFI05 and WFI10, 21 on WFI06 and 376 on WFI09. Source 156699 came from the previously extracted WFI09 series. The event search is new for this sample. The two searches overlap and their denominators should stay separate.

The [Sprint B](SPRINT_B.md) periodic and paired-dip scorers evaluated 612 off-center light curves, of which 560 had at least 150 visits. The split removed 39 short series and normalization rejected 14 more. No signal passed either timing gate. Within-arm flux permutations yielded 0/612 alerts. The existing coverage-conditioned injections recovered 336/612 sinusoids and 43/500 eclipses. These tests use light curves, including noisy hosts, and differ from the original quiet-host benchmark. The low eclipse recovery leaves many possible eclipses undetectable. Shuffling disrupts time-correlated noise and cannot establish survey specificity.

The event search used alternating six-minute bins within each window. These bins share an epoch and can share correlated noise. Of 35 triggers, 14 lost to a periodic rival, nine lacked coverage, five missed the validation signal-to-noise cut, and one lost to a linear trend. All six survivors were changes in flux level. None was a symmetric brightening.

| Source | Result of the 2″ OGLE check | Separation |
|---|---|---:|
| WFI09-198770 | OGLE-LMC-RRLYR-12360 | 0.037″ |
| WFI09-216152 | OGLE-LMC-RRLYR-12456 | 0.101″ |
| WFI09-221094 | OGLE-LMC-RRLYR-12433 | 0.073″ |
| WFI09-223189 | OGLE-LMC-RRLYR-12442 | 0.052″ |
| WFI10-36928 | OGLE-LMC-RRLYR-12498 | 0.164″ |
| WFI09-156699 | No match in the seven local OGLE-IV tables or OGLE-III LPVs | — |

The five RR Lyrae associations demonstrate that a partial pulsation can pass the step screen. The earlier low-score brightening of 156699 at visit 0101802001001001215 is a different feature. It supplies no repeat of this dimming.

## Tests on the unmatched event

The discovery and validation step fits yielded −2.46% and −3.11%, respectively, with nominal S/N 7.40 and 9.71. The validation fit improved χ² by 44.33 over the tested sinusoidal rival. These are scan statistics after choosing the transition. They cannot determine discovery significance.

| Check | Result |
|---|---|
| Before and after | Fourteen visits per side, excluding the inner 0.224 h on each side of the fitted center. One later visit had a flagged core and was excluded from both native fits. |
| Native localization | Both empirical PSFs supported the target at S/N 4.43 and 4.42. Apparent offsets were 0.188 and 0.293 pixels, inside the finder limit of 0.450 pixels. Four neighbors entered the scene. None reached absolute S/N 1. The two PSFs use the same exposures. |
| Aperture sensitivity | Independent remeasurement at radii 2.5, 3.0 and 3.5 pixels gave median drops of 2.95%, 2.55% and 2.36%. The change in the 3-pixel sky subtraction was 0.078% of the target baseline. |
| Frame-wide variation | The raw and ensemble-corrected drops were 2.68% and 2.86%. Two of 357 other series fell at least as much, both cataloged RR Lyrae (221094 and 223189). The median light curve of the 20 nearest eligible comparisons changed by +0.15 percentage points. |
| Pixel phase | A first-order Fourier model in x, y and both diagonal phases, fit on 380 visits more than an hour before the transition, left a 2.42 percentage point drop. Removing one post-event point at a time gave 2.39–2.45 points. This is a sensitivity range, not a confidence interval. |

The event passed the finder’s two-PSF localization test only. A full verification receipt has not been issued. Residual detector effects, partial stellar cycles and contamination from other sources remain possible.

## Catalog context

The [Gaia DR3 source table](https://vizier.cds.unistra.fr/viz-bin/VizieR?-source=I/355/gaiadr3) lists 4658274422088139008 at 0.022″ using its reference-epoch ICRS coordinates. The VizieR J2000 columns give 0.110″. The [VISTA VMC table](https://vizier.cds.unistra.fr/viz-bin/VizieR?-source=II/375/vmc_dr6) lists 558385869089 at 0.164″. These are positional counterparts. Gaia’s parallax of 3.62 ± 1.63 mas cannot establish membership here.

The ESA endpoint returned a maintenance page. The VizieR mirror supplied the source table and no entries in [Gaia variability summary](https://vizier.cds.unistra.fr/viz-bin/VizieR?-source=I/358/varisum) within the 5″ query. Live OGLE OCVS, eight OGLE-III tables, SIMBAD, AAVSO VSX, the VSX mirror, MACHO, EROS-2 and ASAS-SN returned no associated variable. Direct VSX used 2″ and the other live cones used 5″. No catalog non-match establishes novelty.

**Next test.** The official Dataset M visit list ends with 0101802001001003216, just one scheduled visit beyond this light curve. Its archived midpoint is 20:35:40 UTC, less than two minutes later. This search did not measure the target in that exposure. Seek a separate observing window for independent complete dips or an observed recovery. A detector-history audit and a held-out repeat are needed before promotion.

## Reproduce and audit

The offline runs use the pinned science image with one numerical thread, 1.5 CPUs, 2 GiB memory and swap combined, read-only inputs and SQLite stage logging. Only the separate public catalog requests use networking. No new Roman exposures were downloaded.

Run IDs below identify the archived parents. For a fresh replay substitute the ID printed by the corresponding preceding stage.

```bash
bash scripts/run_roman_lmc_offcenter.sh extract
bash scripts/run_roman_lmc_offcenter.sh search 20261214T104746Z
bash scripts/run_roman_lmc_offcenter.sh vet 20261214T105003Z
bash scripts/run_roman_lmc_offcenter.sh diagnose 20261214T105241Z
bash scripts/run_roman_lmc_offcenter_catalogs.sh 20261214T105241Z
bash scripts/run_roman_lmc_offcenter_catalogs.sh 20261214T105241Z gaia-mirror
```

Under `outputs/roman-lmc-offcenter/`, extraction `20261214T104746Z` contains the time series, search `20261214T105003Z` contains scores and controls, and vetting `20261214T105241Z` contains the window CSV, difference maps and fit records. Catalog receipts are in `20261214T105346Z` and `20261214T105432Z`. Phase diagnostics and the figure are in `20261214T105619Z`. All six archives passed SHA-256 and SQLite integrity and foreign-key checks.
