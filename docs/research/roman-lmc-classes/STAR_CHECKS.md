# Pixel and catalog checks of ranked stars

22 December 2026 · Dataset M · F146 · Runs `20261222T145251Z` and `20261222T112401Z`

**None of the three requested stars is confirmed or ruled out. A comparison star, WFI09-226212, shows a real-looking 2% fade on the star itself.** It is an exploratory lead, not a discovery.

| Star | Pixel check | Change in the pixels | Change in the light curve | Best S/N possible (4 needed) |
|---|---|---:|---:|---:|
| WFI09-243430 | Undecided, change too small | 1.14 ± 0.33% | 0.91% | 2.7 |
| WFI09-244831 | Undecided, change too small | 0.49 ± 0.27% | 0.52% | 1.9 |
| WFI03-80941 | Not testable with local files | — | — | — |
| WFI09-226212 | On the star, seen once | 2.31 ± 0.27% | 2.18% | 8.0 |

No published variable lies within 2″ of any of the four. SIMBAD did not answer on 22 December, so it is unchecked for this date. Gaia DR3 and VISTA list all four as ordinary stars, and Gaia gives no variability assessment for them.

## WFI09-226212

- Position 80.349356, −69.204545. Gaia G = 20.66.
- It faded by about 2.5% between about 08:00 and 12:00 UTC on 30 November and stayed faint until coverage ended near 20:30 UTC. No recovery or repeat was seen.
- With all frames, the change sits on the star in all four PSF fits (S/N 6.8 to 8.5). The 30 control stars in the same frames stay within 1.4.
- The first half alone passes with two of four PSFs. The second half has no change to detect, so the frozen two-half gate is not met.
- Medians before 07:30 UTC and after 12:00 UTC were compared for the 376 WFI09 stars with light curves. This star fades by 13.6 sigma and the typical star shows no step. The only other strong fade is the published RR Lyrae star 216152.
- The dimming of [WFI09-156699](OFFCENTER_SEARCH.md) began about seven hours later, so the two do not share one event.
- The star was noticed among the controls, after looking. The block shuffle gives p = 0.15 in the ranking because one slow change cannot be tested that way.

## WFI09-243430 and WFI09-244831

Every PSF gives a change of the right sign and about the right size. The noise is too high to separate it from zero, so this is not evidence against the stars.

The 243430 result also depends on the nearby stars used to build the PSF. The all-frame S/N of the first local PSF was 4.3, 3.0 and 2.4 in three runs with different reference stars. The first value passed the gate and must not be quoted alone. Each star now uses its own fixed reference stars, so its result no longer depends on which other stars are requested.

For 243430, 117 later visits were never used in the ranking. A steady 1.80 h wave fitted to the ranked data does not predict them (r = 0.12, p = 0.11). The 23 visits within 15 minutes of a ranked frame do follow that frame's brightness (r = 0.47, p = 0.01, and r = 0.68, p = 0.001 after pixel phase is removed). So the short-term changes are repeatable over minutes, but this does not show whether the star or the detector causes them, and no period is confirmed.

No tested frame of these stars or of 226212 followed a bright star on the same pixels within the previous half hour, so persistence from that source is unlikely.

## WFI03-80941

The computer holds 20 stamps, all from earlier dip windows, and only four usable PSF stars where five are needed. A proper test needs about 300 cutouts from MAST, roughly 4 GB. The earlier [frozen vetting](../../ROMAN_LMC_FROZEN_VETTING_HOLDOUT.md) found three dips of 0.68 to 0.85% that support a real dip.

## Earlier follow-up

These stars were not new to the project when the ranking listed them.

| Star | Earlier result |
|---|---|
| WFI09-243430 | 11 December alert audit: repeat survives, unclassified (4.25 h). The 117 unused visits gave 3.89 h with p = 0.041. The period changes from test to test. |
| WFI09-244831 | 11 December alert audit: sensitive to period or coverage, unresolved (5.13 h, then 4.75 h). |
| WFI03-80941 | Frozen vetting: supports a real dip, confirmation pending. |

## Method

- Frames are sorted by the mean brightness of *other* frames within 15 minutes, never by their own. The brightest third is compared with the faintest third.
- Each star is fitted in the discovery half, the holdout half and all frames, with two PSFs built from 32 nearby stars and the two archived `wfi09-fresh` PSFs. The frozen gate in `roman_lmc_offline_differences.localize` is unchanged.
- Thirty control stars of similar noise go through the same frames.
- The catalog search covers 18 live catalogs, with 5″ context and 2″ association. OGLE-IV lists are matched offline.

## Reproduce

```bash
RANKING=20261222T105129Z bash scripts/run_roman_lmc_star_checks.sh --stars WFI09-243430,WFI09-244831,WFI09-226212
RANKING=20261222T105129Z bash scripts/run_roman_lmc_star_check_catalogs.sh WFI09-243430 WFI03-80941 WFI09-244831
```

The pixel check is also on the **New scan** tab of the [local dashboard](../../../web/discovery-browser/README.md#run-a-scan). The catalog command needs the network and writes a sealed folder under `outputs/roman-lmc-star-check-catalogs/`. Without `RANKING`, both commands use the newest sealed ranking. Archives, kept out of Git, are in `outputs/roman-lmc-star-checks/` and `outputs/roman-lmc-star-check-catalogs/20261222T113500Z/`. Run `20261222T112401Z` holds the WFI03-80941 result. Run `20261222T111633Z` is superseded. Run `20261222T113026Z` is an earlier copy of the final run with the same pixel results. Code: [roman_lmc_star_checks.py](../../../src/roman_lmc_star_checks.py) and [roman_lmc_star_checks_catalogs.py](../../../src/roman_lmc_star_checks_catalogs.py).
