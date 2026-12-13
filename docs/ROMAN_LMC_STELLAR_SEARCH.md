# Roman stellar discovery search on WFI01–03

This search uses the WFI01 cadence cutout and the archived 438-visit WFI01, WFI02, and WFI03 native-pixel photometry. The four data sets can share visits. Each detector and source is identified explicitly in the output. The search downloads no additional Roman pixels.

## Evidence criteria

- **Short-period pulsations.** Cross-match to the published OGLE δ Scuti positions and periods within 0.5 arcsec. Separately find blind sinusoidal periods in the most variable light curves, with the 22.8–25.2 minute pointing interval excluded from the blind frequency grid. Fit phase on one set of whole 30-minute intervals. Test the amplitude and phase coverage in the other intervals. The test requires positive amplitudes of at least 5 and 4 error units in the two folds with at least six of eight phase bins in the witness fold. A coherent sine is also compatible with other classes.
- **Eclipses.** Cross-match to the official OGLE LMC eclipsing-system catalog. For both cataloged systems and blind leads, fit a box ephemeris on one fold and evaluate its depth at the same times and period in the witness fold. Require two sampled events across the visit set, with an event in each fold. Save secondary-eclipse and half-period sinusoidal evidence to assess the binary interpretation. A box signal alone leaves the astrophysical class open.
- **Flares.** Screen for a positive excursion with a 5σ peak and three adjacent samples above 2.5σ relative to pre- and post-event baselines. Screen sign-inverted curves as a comparison for dip-like events and artifacts. Native review remeasures the strongest WFI01 excursions with a fixed pooled PSF scene and a planar background. It checks that the excess persists near the target, exceeds modeled neighbor changes, has little centroid displacement, and avoids bad-pixel flags, bright preceding footprints, and frame-wide excursions. A fast-rise and slower-decay shape motivates the screen. Flux ratios and significance are measured in Roman F146. [Empirical flare morphology](https://arxiv.org/abs/1411.3723)

The cataloged systems are validation targets. A position without a match in the two OGLE reference tables remains a candidate pending wider catalog coverage and independent confirmation. The time folds share a detector, a calibration method, and an observing sequence. The formal signal-to-noise cuts are screening thresholds across the searched stars and templates. [OGLE LMC δ Scuti catalog](https://ogle.astrouw.edu.pl/ogle/ogle4/OCVS/lmc/dsct/) · [OGLE LMC eclipsing-system catalog](https://ogle.astrouw.edu.pl/ogle/ogle4/OCVS/lmc/ecl/)

## WFI01–03 results

The search evaluated 1,761 WFI01 cadence sources and 30 archived light curves on each of WFI01, WFI02, and WFI03. The WFI09 flare extension examined 23,628 more light curves in three cached patches. Detector visits and calibration can be shared between cohorts, so these totals describe the search workload.

| Class | Best result | Disposition |
| --- | --- | --- |
| Short-period pulsator | WFI01 cadence source **820**, **1.591 h**, 5.55% witness semiamplitude. Native phase-matched bright-minus-faint pairs had the predicted sign in 9 of 10 cases and a median contrast of 9.58%. | Short-period variable and pulsator candidate. Stellar subtype and novelty remain provisional. |
| Eclipsing binary | WFI03 source **82476** is **0.027 arcsec** from **OGLE-LMC-ECL-12603**. Its OGLE light curve shows primary and secondary eclipses at a published **8.5823-day** period. | Cataloged binary association. The 383 Roman visits missed both eclipse windows. |
| Stellar flare | Two WFI01 cadence sources and two WFI09 holdout sources triggered the multi-visit positive-excursion screen. | Native-pixel scene measurements supported none of the four. |

Source 820 is at ICRS `(80.37408444°, −69.53226685°)`. The original WFI01 catalog vet found no match in 13 queried catalog tables. The new checks recovered photometric periods of **1.611 h** and **1.556 h** in separate November observing blocks. Each period was measured with a free phase around the locked discovery frequency. The frequencies agree within the resolution of their 5.77- and 7.16-hour baselines. This supports a persistent short-period signal. Equal-depth binary minima and other stellar variability remain possible interpretations of an approximately sinusoidal light curve. Two other periodic leads reached the initial fold thresholds. WFI01 source 1841 had three positive comparisons among four native pairs in a heavily crowded scene. WFI02 source 47707 showed a 7.54-hour modulation in the corrected aperture curve. The stronger evidence is for source 820.

The [source 820 classification follow-up](ROMAN_LMC_SOURCE_820.md) found no convincing odd–even difference at a 3.182-hour orbit and only F146 coverage among the retained Dataset Q pixels. The physical classification remains open.

The direct OGLE download for ECL-12603 returned 5,672 I-band observations. Folding the optical series at the cataloged period and epoch measured about 0.50 mag at the primary and 0.22 mag at the secondary. The Roman samples were confined to orbital phase 0.120–0.223, between primary and secondary windows. This established the counterpart's class through the optical data and quantified why Roman did not independently recover its eclipses.

Both WFI01 flare-like excursions peaked on visit `0101801003001001069`. Source 1188 showed mixed signs in the scene fit. Source 1206 showed a larger fractional change in a modeled neighbor and no event measurement above 2σ in the scene fit. The two additional WFI09 candidates, 9717 and 596, also lacked significant native-pixel excess. These results leave the flare count at zero for the multi-visit screen.

An additional two-visit screen tested 3,034 lower-crowding light curves across the WFI01 cadence and three WFI09 patches. It required an 8σ peak and a 5σ following sample, a return to the local baseline, and a native-scene check for any surviving alert. Neither the positive nor the inverted curves triggered. The archived WFI09 catalog check also identified three additional known eclipsing binaries, ECL-32042, ECL-32018, and ECL-13320. None of their light curves sampled the predeclared primary or half-period windows. The short-event screen and the fixed-ephemeris table are in `stellar_archived_events_report.json`.

The results support a short-period variable candidate, a cataloged eclipsing binary with independently verified optical eclipses, and zero qualified Roman flares. No new eclipsing binary was confirmed. Roman's observed eclipse phases and its sampling of short flares limit what can be established from these cached images. A separate follow-up for source 820 can use multi-band colors and a test of alternating minima at twice the photometric period.

## Replay

```bash
run="$(date -u +%Y%m%dT%H%M%SZ)"
bash scripts/run_roman_lmc_stellar_search.sh catalog "$run" &&
  bash scripts/run_roman_lmc_stellar_search.sh search "$run" &&
  bash scripts/run_roman_lmc_stellar_search.sh followup-catalog "$run" &&
  bash scripts/run_roman_lmc_stellar_search.sh followup "$run" &&
  bash scripts/run_roman_lmc_stellar_search.sh archived-events "$run"
```

The two catalog stages use the network for the binary period table and the matched source's public OGLE photometry. The science analysis runs offline with read-only input mounts, the certified Docker image, 1.5 CPUs, 2 GiB memory and memory plus swap, and one numerical thread. The results, per-source time series, native scene checks, and SQLite snapshot are in `/Volumes/RomanSweep/archives/stellar-search/20261212T020952Z/`.

SQLite runs 70–74 succeeded. The archived database returned `ok` to `PRAGMA integrity_check`, and all files in the SHA-256 manifest passed read-back.
