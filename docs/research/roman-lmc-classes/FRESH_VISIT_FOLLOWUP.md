# Two Roman LMC candidates tested on unused visits

13 December 2026 · Roman WFI/F146 · Dataset M, Program 1018 · Run `20261213T013838Z`

**WFI04-58529 is the stronger lead.** The 4.293-hour waveform repeated in disjoint late-epoch aperture photometry. The result survived a pixel-phase check, but the native PSF fits did not recover a stable variable position. **WFI02-63244 did not reproduce the proposed 11.116-hour alternating waveform.** Both candidates remain exploratory.

| Source (ICRS degrees) | Frozen hypothesis | Late test, 3 px aperture | Disposition |
| --- | --- | --- | --- |
| WFI04-58529 (80.676392640, −69.379224535) | 4.293068 h short-period waveform | 52/70 usable visits. Locked scale 1.105 relative to the search waveform. Adjusted p = 0.00989 using 30-minute blocks and 0.0190 using one-hour blocks. Free-phase semiamplitude 0.642 percentage points (pp). | Repeated aperture signal. Source attribution and subtype open. |
| WFI02-63244 (80.094512920, −69.438830301) | 5.558024 h photometric waveform with alternating minima at 11.116047 h | 37/70 usable visits. The full waveform and the conditioned alternating component gave adjusted p = 1.00. | No support for the frozen eclipse hypothesis in these visits. |

## WFI04-58529

The three aperture radii gave positive locked scales and adjusted 30-minute block p-values of 0.00732, 0.00989, and 0.01135. At 3 px the raw aperture also repeated (adjusted p = 0.00439). None of 12 local comparison curves gave a raw p-value as small as the target's. Adding first-order x and y pixel-phase terms to the same 3 px aperture yielded adjusted p = 0.0335 and 0.0344 for 30- and 60-minute blocks. Both tests support an aperture-level modulation in the late epoch.

The interpolated difference-image screen returned an offset of 0.985 px with substantial jackknife uncertainty. A native fit trained on 12 reference stars placed the best variable template 0.25 px south of the target on the clean visits. Its leave-one-hour-out position moved from −0.25 to +0.75 px along y. Adding pixel-phase terms moved the peak to the search grid boundary on the clean subset. The phase-adjusted fit using all 70 visits put it back at 0.25 px, with jackknife solutions reaching the boundary. None of the three native PSF flux tests recovered the fixed waveform at the screening threshold (30-minute adjusted p = 0.161, 1.00, and 0.445). The native PSF fit was substantially noisier than the aperture, including 6.65 pp null RMS on the clean phase-adjusted visits versus 0.95 pp with the phase-adjusted aperture. Source attribution remains open.

The nearest epoch-propagated Gaia DR3 counterpart was **4658083523719669760**, 0.0225 arcsec away. None of the completed cone queries returned a variable association within 2 arcsec. The result warrants another epoch with clean target pixels that can verify both phase and localization.

A metadata-only scan of the other local commissioning visit lists found possible F146 coverage only in Dataset Q. Its 57 nominal overlaps split into windows of 34 visits over 1.374 hours and 23 visits over 1.098 hours. Both windows are shorter than one 4.293-hour cycle. No additional pixels were acquired for that check.

## WFI02-63244

The ensemble waveform projection changed sign (locked scale −0.742). Removing the ensemble calibration or changing aperture radius gave the same sign. The conditioned alternating component also changed sign (scale −2.26). Clean photometry sampled one predicted trough with enough points to measure both the core and local shoulders. The measured depth was −0.18 pp. This run leaves the binary classification unsupported.

The unflagged-wing fit was a post-hoc check for sensitivity to target-core jump flags. The narrower inner exclusion provided 70 signed late flux fits. It still gave adjusted p = 1.00, with only 0.20 correlation to the aperture on their 37 shared visits. The wider exclusion and both early wing fits had nonpositive median fitted target rates, leaving them without a usable fractional scale. The nearest Gaia DR3 counterpart was **4658176771702917248**, 0.0199 arcsec away. None of the queried variable catalogs returned an association within 2 arcsec.

## Coverage and method

- The official 795-visit list and calibrated WCS agreed on 357 unused exposures per target after excluding all 438 search visits. The selected cutouts were 73 × 73 native pixels. Each source received 70 November 29–30 and 106 November 17 cutouts. All 352 verified. Range reads transferred 5.24 GB for the science cutouts, plus 51.7 MB for the WCS headers. [STScI Dataset M documentation](https://roman-docs.stsci.edu/roman-news-hub/roman-commissioning-datasets/high-cadence-time-series-datasets)
- Only eight November 17 apertures were usable for each target. Both targets had jump flags within 3 px in 98 of 106 early exposures. There was no observed target-core saturation or persistence in either sample. The November 17 timing tests are underconstrained. The primary repeats compare disjoint exposures within the same late epoch. Times use official UTC exposure starts and preserve the search time origin.
- The freeze derived the waveform coefficients from the original search only. The primary endpoint was the 3 px aperture on the late exposures, with one-sided sign flips of 30-minute block scores and a three-test Bonferroni factor. The tests were WFI04's waveform, WFI02's full waveform, and WFI02's alternating component conditioned on the shorter-period harmonics. One-hour blocks, aperture-radius checks, raw photometry, pixel-phase regressions, the wing extraction, and the native PSF tests are sensitivity analyses on the same follow-up data.
- Fresh cones queried OGLE, Gaia DR3, SIMBAD, eight OGLE-III tables, MACHO, EROS-2, ASAS-SN, VSX via VizieR, and VISTA VMC. The Gaia queries included a variability-summary join and seven follow-up tables. The cones assess a possible prior variability report. They place no bound on discovery priority. [OGLE Collection of Variable Stars](https://ogle.astrouw.edu.pl/main/collections.html)
- Both schema-validated v2026.2.1 receipts remain Tier 3 exploratory. They preserve the screen as evidence. Barycentric timing with propagated uncertainty, clean detector history, formal neighbor leakage limits, correlated-noise aliases, multiband classification, and complete novelty vetting remain open.

## Evidence and replay

The checksummed evidence archive (`outputs/roman-lmc-new-leads/20261213T013838Z/`, not public) contains the per-visit receipts, light curves, pixel diagnostics, catalog responses, formal gate receipts, code snapshots, and SQLite logs. Run `shasum -a 256 --check SHA256SUMS` from the archive directory. All seven SQLite files passed integrity and foreign-key checks. The peak measured Docker working set was about 304 MiB. The pinned image used 1.5 CPUs, 2 GiB including swap, and one numerical thread. Only WCS, cutout acquisition, and catalog queries used networking. The raw cutouts remain in the named Docker volume `roman-new-leads-20261213T013838Z`, with their provenance and SHA-256 hashes in `cutouts.json`. An earlier export overlapped the next stage, and a shell edit interrupted the automatic transition after acquisition. The final run resumed from the verified cutouts.

Reproduce with the checkout and `/Volumes/RomanSweep` available. Use a fresh UTC run ID for a new acquisition. Online catalog responses can change.

```bash
run=$(date -u +%Y%m%dT%H%M%SZ)
for stage in freeze coverage acquire measure catalogs native prepare-receipts export
do
  bash scripts/run_roman_lmc_new_leads.sh "$stage" "$run" || exit
done
bash scripts/run_roman_verification.sh "tmp/roman-lmc-new-leads/$run/WFI02-gate-input" "$run-new-leads-WFI02"
bash scripts/run_roman_verification.sh "tmp/roman-lmc-new-leads/$run/WFI04-gate-input-native" "$run-new-leads-WFI04-native"
```
