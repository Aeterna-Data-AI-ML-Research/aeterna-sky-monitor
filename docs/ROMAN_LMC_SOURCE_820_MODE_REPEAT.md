# Source 820 replication at the locked 1.249-hour period

## Visit and cadence verification

The test uses the [official Dataset M list](https://roman-docs.stsci.edu/roman-news-hub/roman-commissioning-datasets/high-cadence-time-series-datasets#dataset-m--crowded-field-time-series-in-the-lmc) for PID 1018 in F146. From 795 visits, it excludes all 338 Dataset M visits in the original target manifest and all 118 requested in the preceding independent timing run. It verifies the checksummed calibrated WFI01 headers of all 339 remaining visits and reprojects the target, neighbor 806 and the rest of the small scene through their WCS. Both the apertures and sky annuli fit inside the source-centered stamps.

The 305 usable-footprint November 30 visits passed the pre-download cadence test. The interval from 02:02:16 through 17:35:09 UTC spans 15.55 hours and 12.45 cycles at the locked period. The median gap is 2.04 minutes and the longest gap is 11.91 minutes. Both time halves populate all 12 phase bins. The same cadence thresholds apply after data-quality cuts, with at least 220 visits, eight cycles in one continuous window, and 10 of 12 phase bins in each half. The 34 unused November 17 visits occupy two windows of less than one hour each. All 305 selected native 137 × 137 cutouts verified. The archive transferred 3.12 GB in byte ranges. No full-exposure files were retained. The two cohorts are visit-disjoint and interleaved within the same commissioning sequence.

## Photometry and test

The primary test fixes the period at 1.24890246 hours from the [previous second-mode search](ROMAN_LMC_SOURCE_820_SECOND_MODE.md). It derives a frame gain with the previous timing run's comparison-star list and excludes references within 12 nominal WFI pixels of neighbor 806. It measures weighted native-pixel apertures with local sky estimation, registration against reference stars, and data-quality cuts. An observation must have usable photometry for the target and neighbor and a valid frame gain.

The analysis first fits the primary 1.59-hour waveform and its first harmonic. It adds a sinusoid at the locked secondary period and fits the primary waveform, the frame-gain residual and the differential flux of neighbor 806 jointly as nuisance terms. The fit compares target-only, neighbor-only, gain-only and joint corrections on the same visits. The check with raw target photometry fits the gain directly. Alternative aperture sizes and separate temporal halves test sensitivity. It also compares phase with the earlier interleaved sequence and scans a small neighborhood of the locked period as a diagnostic.

The locked-frequency decision uses p ≤ 0.05 after both corrections. Significance is measured against 4,096 draws from a sign-flip null in 25-minute blocks. The sensitivity test adds random-phase sinusoids at the locked period to block-resampled residuals, retaining the observed timestamps, weights and nuisance model.

## Results

The three-pixel aperture retained 290 of 305 visits, with 33 gain references. It preserved 15.55 hours of coverage and all 12 phase bins in each half. The same 290 observations were used to isolate the effect of the extra gain and neighbor terms.

| Fit at 1.24890246 hours | Semiamplitude (%) | Formal error (percentage points) | Block-null p | Residual RMS (%) |
| --- | ---: | ---: | ---: | ---: |
| Ensemble-normalized aperture, no extra regressors | 0.129 | 0.150 | 0.488 | 1.54 |
| Neighbor 806 term | 0.142 | 0.150 | 0.409 | 1.54 |
| Frame-gain term | 0.160 | 0.150 | 0.310 | 1.42 |
| Frame gain and neighbor 806 | 0.183 | 0.151 | 0.186 | 1.42 |
| Raw aperture with both terms | 0.185 | 0.141 | 0.188 | 1.42 |

The corrected fit fell short of the fixed-period repeat criterion. The 2.5- and 3.5-pixel apertures also fell short (p = 0.202 and 0.082). With both corrections, the separate time halves gave p = 0.372 and 0.704. The earlier and new corrected fitted phases differ by 0.49 cycles at the locked period. Both amplitudes are weak and their phase estimates are imprecise. The corrected nearby-period scan peaks at 1.274 hours with a scan-adjusted p of 0.368.

The observed cadence and fitted noise recovered 803 of 1,024 injected stable sinusoids at 0.30% semiamplitude and 1,011 of 1,024 at 0.45%. The trial amplitudes refer to the target's relative flux. These sensitivities apply to a stable signal at the locked period in this observing sequence.

The run is archived at `/Volumes/RomanSweep/archives/source-820-mode-repeat/20261212T061000Z/`. SQLite runs 95–97 completed successfully, the snapshot passed `PRAGMA integrity_check`, and all 618 SHA-256 entries verified. Peak observed usage across stages was 266 MiB and 1.29 CPU cores.

## Reproduce

```bash
run="$(date -u +%Y%m%dT%H%M%SZ)"
bash scripts/run_roman_lmc_source_820_mode_repeat.sh coverage "$run"
bash scripts/run_roman_lmc_source_820_mode_repeat.sh acquire "$run"
bash scripts/run_roman_lmc_source_820_mode_repeat.sh measure "$run"
```

The existing Docker image runs with 1.5 CPUs, 2 GiB of RAM and memory plus swap, and one numerical thread. Coverage uses cached headers, and analysis runs with `--network none`. Acquisition uses the archive network and requires a matching successful SQLite cadence checkpoint. All stages use the shared SQLite ledger. The run archives the WCS and cutout receipts, native cutouts, light curve and report with SHA-256 verification.
