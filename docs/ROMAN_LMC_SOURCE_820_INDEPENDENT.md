# Roman LMC source 820 independent timing

This follow-up tests source 820 at ICRS `(80.3740844430°, −69.5322668474°)`. The [discovery photometry](ROMAN_LMC_SOURCE_820.md) and [Dataset Q colors](ROMAN_LMC_SOURCE_820_COLORS.md) favor a pulsation interpretation. A near-symmetric eclipsing binary remains a viable explanation.

## Visit selection and test

- Start with the [official Dataset M commissioning list](https://roman-docs.stsci.edu/roman-news-hub/roman-commissioning-datasets). Exclude all 338 Dataset M visits requested in the original cadence manifest, including those without a usable measurement for source 820.
- Use SIAF to identify candidate detector products. Read each calibrated Level 2 ASDF header and verify observation identity and WCS containment of the source-centered stamp plus its safety margin. Validate previously cached headers against the sealed sweep receipts.
- Select one detector per uninterrupted time group and thin visits with at least five minutes between sequential samples where cadence permits. Archive the list in SQLite before retrieving pixels. Require at least three cycles of the 3.18192-hour hypothesis within covered groups and at least 11 of 12 folded phase bins under all tested phase-bin origins. Read and retain only the 137 × 137 native-pixel cutouts, with the WCS, data quality flags, error planes, archive identity, and SHA-256 receipts.
- Measure three-pixel fractional-area apertures with weighted local sky and DQ filtering. Normalize with local comparison stars selected from the earlier reference image. Compare the raw aperture and 2.5- and 3.5-pixel aperture results. Check the three closest material neighbors and available comparison stars at the same locked frequency.
- Compare a model at the locked photometric period of 1.59095854 hours with a flat light curve, allowing segment offsets and fitting phase on the independent data. Test a 3.18191709-hour orbital model for alternating minima and odd orbital harmonics. Report the BIC difference with positive orbital-minus-equal values favoring the half-period waveform, the local odd-minus-even depth, and its cycle-level sensitivity. The 1.50–1.68-hour local scan checks sensitivity to the discovery period's uncertainty. This scan does not use the gap to fix phase or count absolute cycles.

## Verified cadence

The 795-visit official list left 457 unused visits after the discovery exclusion. All 457 had calibrated WFI01 footprints covering the source. November 17 contributed two short windows of 40 and 21 minutes. The longest new window on November 30 spanned 15.58 hours.

The phase-coverage check passed before acquisition. The selected 118 visits ran from 02:00:19 to 17:33:04 UTC on November 30, spanning 15.55 hours, 9.77 photometric cycles, and 4.89 orbital cycles. Median spacing was 7.82 minutes and the longest gap was 11.91 minutes. The selected visits covered all 12 bins when folded at 3.18192 hours. The source was at least 626 detector pixels from the image edge. All 118 cutouts verified. The archive transferred 1.21 GB of byte ranges and retained no full exposures.

## Independent result

The first offline pass recovered the signal in the raw aperture and found zero locally isolated comparison stars under the initial selection. The replay ranked comparison sources more than 15 pixels from the target by prior brightness, crowding and saturation history. It applied the same per-visit DQ and aperture quality cuts. Of 42 trial references, 34 passed the coverage requirement for the 3-pixel ensemble. The replay used the same 118 cutouts and retained the first-pass report.

| Check | Result |
| --- | --- |
| Usable 3-pixel measurements | 114 of 118, spanning 15.55 hours and 9.77 photometric cycles |
| Locked 1.59096-hour semi-amplitude | 4.16 ± 0.27 percentage points with the ensemble, 4.24 ± 0.26 without it |
| Independent time halves | 4.15 ± 0.38 and 4.16 ± 0.37 percentage points with the ensemble |
| Local period scan | 1.59375 hours in both 3-pixel extractions |
| Fixed-period null test | Zero of 8,192 sign-flip draws exceeded the observed statistic. The add-one p-value is 0.000122. |
| Aperture sensitivity | 4.08–4.49% semi-amplitude across the 2.5–3.5-pixel raw and ensemble apertures |
| Neighbor and comparison fits | Zero of three tested neighbors and zero of 38 usable comparisons favored the locked waveform over a flat model by BIC |
| Alternating minima at 3.18192 hours | Five even and four odd minima sampled. Odd minus even depth was −0.76 ± 0.93 percentage points with the ensemble and −0.30 ± 0.89 without it. |
| Orbital minus equal-minima model | ΔBIC +16.94 with the ensemble and +17.90 without it. Both favor repetition every 1.59 hours. |

The independent visits reproduce the 1.59-hour waveform. Allowing the waveform to repeat at the local best-fit period gives the same binary comparison. The cycle-level uncertainty and the aperture checks leave a small odd–even difference unresolved. Together with the Dataset Q colors, the evidence favors pulsation. A binary with nearly equal minima remains possible because it can produce the same half-period photometric repeat.

SQLite runs 83–86 completed under the existing limits. Across the stages, measured peak container memory was 419 MiB and peak CPU use was 1.20 cores. The final snapshot passed `PRAGMA integrity_check`, and all 246 manifest entries passed SHA-256 verification. The replay is archived under `/Volumes/RomanSweep/archives/source-820-independent/20261212T030500Z/`.

The [catalog and color assessment](ROMAN_LMC_SOURCE_820_CATALOGS.md) checked 25 catalog sources. It found no entry within 2 arcseconds and identified the nearby 72-day variable as a distinct source. The Roman colors and timing support pulsation with subtype and membership still open.

## Reproduce

```bash
run="$(date -u +%Y%m%dT%H%M%SZ)"
bash scripts/run_roman_lmc_source_820_independent.sh coverage "$run"
bash scripts/run_roman_lmc_source_820_independent.sh acquire "$run"
bash scripts/run_roman_lmc_source_820_independent.sh measure "$run"
```

The runner uses the existing certified Docker image, 1.5 CPUs, 2 GiB memory and memory plus swap, one numerical thread, and a read-only container root. The analysis runs with `--network none` on a read-only mount of retained science cutouts. The live SQLite ledger is `/Volumes/RomanSweep/work/20261211T134603Z/progress.sqlite3`. The final archive includes the report, per-visit photometry, cutouts, resource logs, SQLite snapshot and SHA-256 manifest under `/Volumes/RomanSweep/archives/source-820-independent/$run/`.
