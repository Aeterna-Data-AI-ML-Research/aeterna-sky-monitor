# Roman LMC search for pulsators, eclipses and flares

12 December 2026 · Dataset M · PID 1018 · F146 · Run `20261212T112900Z`

**WFI09-180283** has the strongest evidence of a repeating short-period signal. The [two-epoch refit](WFI09-180283/joint/README.md) finds a variation near 1.68 h on both WFI08 and WFI09. The exact cycle count remains sensitive to neighbor masking. The [two-source audit](PAIR_AUDIT.md) found a nearby EROS-2 variable and a plausible alias for **WFI05-83636**. Its identity remains unresolved. Neither has a secure stellar subtype. The binary search identified three systems worth checking for eclipses. No flare passed the pixel checks. None of these results establishes a new object or first publication of its variability.

[Shortlist with ICRS coordinates](shortlist.csv) · [Phase plots](phase_folds.svg) · [Sprint A4 release-gate audit](SPRINT_A4.md) · [Sprint B production replay](SPRINT_B.md) · [19-object validation replay](KNOWN_OBJECTS_PHASE_B.md)

The [15 December time-domain review](time-domain-20261215T074300Z/README.md) lists all 11 alerts and their verification receipts. Three previous decisions reproduced exactly. The other eight stopped at the provenance check. No new discovery was confirmed.

The [nonperiodic search](NONPERIODIC_SEARCH.md) screened 2,544 eligible patch-source entries for isolated symmetric brightenings and sustained flux changes. The sole two-PSF localization was a known OGLE RR Lyrae.

The [expanded search](OFFCENTER_SEARCH.md) found a single dimming event on WFI09-156699. Both PSFs support the target, but the sequence ends before recovery. Five other flux changes coincide with cataloged RR Lyrae stars.

## Which sources deserve follow-up?

A previously measured star can have previously unreported variability. The last column ranks the evidence for a potentially new variable or event, including catalog coverage, signal quality, repetition and alternative explanations. It is a qualitative judgment. There is no representative labeled sample of novel and previously reported sources from which to estimate posterior probabilities. All periods are trial periods in hours. A semiamplitude is half the peak-to-peak range of a sinusoid relative to the local baseline.

| Source | Working interpretation | Evidence and main reservation | Novelty assessment |
| --- | --- | --- | --- |
| WFI09-180283, also development 5025 | Short-period variable candidate | The [direct registration and GP checks](WFI09-180283/diagnostics/README.md) retain 1.68448 h as the leading alias. The centroid separation misses 0.10 px and the color remains inconclusive. | Priority follow-up |
| WFI05-83636 | Short-period variable candidate | 357 visits. The split halves agree in phase to 0.010 cycles. A variable 0.637″ away and PSF sensitivity to masking complicate the interpretation. | Withhold pending identity check |
| WFI04-58529 | Short-period variable, possible pulsator | 335 visits. The 4.293 h signal survives three apertures at 0.52–0.55%. The fitted phase changes by 0.129 cycles, weakening the repeat. | Tentative |
| WFI09 holdout 7613 | Short-period variable, possible pulsator | 109 visits. Both PSF models localize a 1.150 h wave. The witness fold gives 6.97%. Twenty separate visits failed to verify its period or localization. | Tentative |
| WFI02-63244 | Possible unequal eclipses | A two-cycle waveform near 11.116 h lowers BIC by 98.4 against a 5.558 h waveform. Alternating troughs differ by 2.02 percentage points. Only one set of minima was well sampled in the later half. | Tentative |
| WFI09-200137 | Repeated dip, binary hypothesis | Two dips at a trial spacing of 8.790 h. The selected dip averages 1.60% in the search extraction and 0.85–1.13% in three pixel checks. No distinct secondary established. | Low |
| WFI03-92678 | Repeated dip, binary hypothesis | Two dips at a trial spacing of 7.380 h. The selected dip averages 1.58%. The 8.4-minute box is at the shortest duration tested. No target-specific pixel check. | Low |
| WFI09-161177 | Flare-like alert | Visit `0101802001001001015`. The fitted target brightened by 2.12% on average. Its peak reached 3.83 noise units and the next two visits only about 2 each. | Rejected |
| WFI09-198776 | Flare-like alert | Visit `0101802001001003030`. Three target-fit samples reached 3.05, 1.29 and 1.45 noise units. | Rejected |
| WFI09-193764 | Flare-like alert | Visit `0101802001001003185`. The peak reached 2.88 noise units. A neighbor changed by about 46% of the target contrast. | Rejected |

**Next observation.** Obtain a new epoch with clean bright neighbors for 180283. Compare the Roman period of 83636 with the possible 3.743 h alias on disjoint data. For 63244, sample both predicted minima at least twice in new data. For 200137 and 92678, require another on-time dip, a clean pixel location and separate evidence for the secondary. The two short dips alone cannot determine an orbital period or distinguish an eclipse from a detector effect.

![Trial periods for six sources, with visits and phase-bin medians](phase_folds.svg)

## Search and controls

- **Inputs.** The scan considered 26,677 light-curve entries and retained 25,429 with 2,368,683 usable measurements. The four cutouts cover WFI01 cadence and WFI09 development, holdout and fresh patches. Longer series use 438 scheduled visits each on WFI01–06, WFI09 and WFI10. These samples share some visits and stars. Counts refer to series. No Roman images were downloaded.
- **Processing.** Each observing segment was median-normalized. A disjoint parity group supplied the exposure median correction. The noise scale uses adjacent differences with a floor of 0.1% and a guard based on the full robust scatter. At least 24 measurements and 12 short-gap differences were required. WFI01–03 also used the archived phase-corrected replay and WFI09 used the WCS-centered alternative. The second analysis revisits the same stars. The 438-visit scan had an uneven 50/388 split at its largest gap. The later 219/219 analysis changes the split and some extractions, so improvements cannot be assigned to either choice alone.
- **Periods.** Fit sine and cosine terms on the first subset and project onto the fitted waveform in the second. The lower period bound was 0.45 h, with an upper bound of 6 h or less depending on coverage. The short WFI09 patches used interleaved 12.6-minute groups. WFI01 cadence used distinct November epochs with a free phase. Peaks at the long-period boundary, especially 2.74 h, can be trends. Fifty-three selected periodic triggers received high-minus-low pixel checks. Both empirical PSFs supported the same target in 14 cases. Repeated localization on the same images cannot by itself establish an astrophysical period.
- **Independent evidence.** The test remeasured 12 WFI09 patch leads on disjoint images, using verified full-frame products, separate reference stars, neighbor subtraction and a frequency scan within half a Rayleigh interval. Each supplied 18–20 usable points. None combined significant periodic repetition with independent localization. Development 5025 had a conditional frequency-scan p-value of 0.0000265, with unresolved independent localization. Its sky location is 0.0148 arcsec from 180283. Some of those images can also enter the longer series. Count this association once.
- **Longer period tests.** At the fixed 1.677636 h frequency, the 135 WFI09 visits outside the 438 gave a free-phase block sign-flip p-value of 1/4,097. The 136 WFI08 visits gave 0.348. The previous 3.29 h test asked a different question. Fitting alternating cycles at 3.355 h worsened BIC by 20.4 and the odd/even trough difference was 0.079 percentage points. An equal-minimum binary remains possible. The 3.773 h signal in 83636 also reached the minimum sampled one-sided reference value of 1/4,097 on the second half. That star and 58529 had previously been routed for periodic review. These are exploratory follow-ups. The 4,096 sign draws flip 30-minute groups, assume exchangeability and condition on the chosen frequency. They omit the full search across stars, class choices and pipeline revisions. A small p-value cannot be converted to a novelty percentage.
- **Eclipses.** Screen 5, 9, 15, 24 and 36-visit dips against local shoulders. Fit periodic boxes on selected dips, then contrast them with smooth harmonics. For a trial period P, the alternating model adds frequencies 0.5/P and 1.5/P to 1/P and 2/P. Positive BIC gain favors the extended model under the assumed residual model. At 8.79 and 7.38 h the two-event box fits beat smooth fits, but both choose the shortest template. Of 83 cutout dip alerts, only 7613 and fresh 1717 localized with both PSFs. A smooth fit beats a box for 7613. Source 1717 has one broad excursion and a peer correlation of 0.72. The three binary leads in the table come from the separate long-series analysis. WFI01 cadence 2187 also showed alternating structure, with crowding, a phase gap and 42% flagged bright-sample neighborhoods. It is withheld.
- **Flares.** A rapid rise with two following positive samples motivated the screen, informed by [Davenport et al.](https://arxiv.org/abs/1411.3723). The four cutouts yielded 11 positive and 15 sign-reversed triggers with score at least 5. None of 51 reviewed positive alerts passed both image localizations. On the WFI09 longer series, 147 distinct native packs covered eight positive and nine reversed events. The second check required three usable event points above 2.5 noise units, a peak of at least 5, support at two aperture radii, a shift below 0.45 pixels and target contrast over three times the largest modeled neighbor change in aggregate. No event passed. These counts are consistency checks, with no estimate of survey completeness.
- **Novelty.** The final table includes 115 scored rows for 107 detector/patch labels, or 106 positions after merging the one pair within 0.5 arcsec. Direct 2-arcsecond cones completed for all 107 in Gaia DR3 plus variability summary, OGLE and SIMBAD, with 22 VSX checks including all ten listed sources. The original checks returned no variable entry for those ten. The [expanded audit](PAIR_AUDIT.md) subsequently found an EROS-2 positional match for 83636. A nearby Gaia source with an unavailable variability flag gives no evidence either way. The checks use catalog positions without universal epoch propagation and cannot establish priority. Two positive controls are holdout 8959 at 0.080 arcsec from OGLE-LMC-DSCT-08557 and development 6911 at 0.131 arcsec from OGLE-LMC-DSCT-08666. The first has a published 1.68045 h period close to the 1.689 h trial. Two RR Lyrae associations, WFI06-18389 and WFI09-223189, illustrate how an alternating waveform can mimic an eclipse. Reference tables include the [OGLE pulsators](https://ogle.astrouw.edu.pl/ogle/ogle4/OCVS/lmc/dsct/) and [OGLE eclipsing systems](https://ogle.astrouw.edu.pl/ogle/ogle4/OCVS/lmc/ecl/).

## Reproduce and audit

The local archive is `outputs/roman-lmc-class-search/20261212T112900Z/`. See `summary.json` for counts, `review.csv` for scores, `light_curves.csv` for fractional flux and hours from each series origin, `catalog.csv` and `receipts/` for matching, `repeat.json` and `alternate_visits.json` for disjoint visits, `shapes.json` for waveform comparisons, `native_apertures.json` and `pulse_pixels.json` for pixel checks. `review.csv` contains cached variable hits only. Use `catalog.csv` for the final direct queries. A blank in a measurement column indicates no applicable measurement. The compact shortlist reports trial times in hours and sky positions in ICRS degrees.

The Docker image is pinned to `sha256:9665fba5e966ddf97c20b23ab5e60f09f3c680f648aabf1b05d49bc8ec462d0c`. Limits were 1.5 CPUs, 2 GiB memory including swap, and one numerical thread per process. Science inputs were read-only and the science stages ran without network access. Only catalog requests used the network. The first scan encountered a JSON integer serialization issue. Three early review attempts failed on external-drive file operations. The original SQLite history retains those failures. The final stages ran on a Docker volume with a verified export through workspace staging. Use the closed archive ledger, which includes later retries and catalog receipts.

With the original archives mounted at `/Volumes/RomanSweep`, run from the project root. Use a fresh run ID. The named volume keeps intermediate files through the export. Online catalogs may change over time.

```bash
set -e
run=$(date -u +%Y%m%dT%H%M%SZ)
export ROMAN_CLASS_VOLUME=1
for stage in scan pixels long shape aperture_check repeat flare_check pulse_pixels catalog review supplement review report
do
  bash scripts/run_roman_lmc_class_search.sh "$stage" "$run"
done
bash scripts/archive_roman_lmc_classes.sh "$run"
cd "outputs/roman-lmc-class-search/$run"
shasum -a 256 --check --quiet SHA256SUMS
sqlite3 -readonly progress.sqlite3 'PRAGMA integrity_check'
```
