# Search for a second pulsation mode in Roman WFI01 source 820

## Inputs and search

The search uses the sealed F146 light curve from the original stellar run and the disjoint F146 curve from the 118-cutout timing follow-up. The primary period is 1.59095854 hours. Visit identities must be unique within each series and disjoint across them. The test excludes isolated measurements and uses time segments with at least 24 visits and at least two hours of elapsed time. [Original stellar search](ROMAN_LMC_STELLAR_SEARCH.md) · [Independent timing](ROMAN_LMC_SOURCE_820_INDEPENDENT.md)

The prewhitening model fits an offset, the primary sinusoid and its first harmonic separately in each continuous observing segment. It refits the primary frequency in a narrow discovery lobe separately for the original and independent series. The fit adds a first-order term for uncertainty in the primary frequency. The second-frequency periodogram projects each trial sinusoid against the primary model, which prevents a second period from receiving credit for structure already explained by the primary. Candidate phases can differ across epochs separated by more than a day. The sensitivity runs use the locked primary frequency, an additional primary harmonic, and the raw independent aperture measurements.

The OGLE sample places simultaneous fundamental and first-overtone periods at (P_{1O}/P_F = 0.755–0.785). If the 1.591-hour signal is the fundamental, the second period must lie at 1.201–1.249 hours. If it is the first overtone, the fundamental must lie at 2.027–2.107 hours. A separate exploratory scan covers 0.70–4.00 hours away from the primary and its first harmonic. [OGLE LMC δ Scuti sample, Sections 8–9](https://arxiv.org/pdf/2309.15147#page=13)

## Repeat and sensitivity criteria

- For each ratio window, select the strongest peak using the original visits and evaluate that frequency directly on the independent visits. Search-adjusted significance in the original sample uses the largest statistic across both ratio windows. The adjusted cutoff is 0.05 there and the locked-frequency independent cutoff is 0.025 for either of the two proposed periods.
- Check whether the best independent peak is within half of the independent frequency resolution of the transferred candidate. The original and independent bootstrap nulls flip signs of standardized residuals in 25-minute blocks. This preserves short-range structure within blocks. The separate exploratory scan uses an exploratory 0.05 cutoff in each sample with the original peak corrected over the broad range.
- Inject 512 light curves per amplitude and per period window on the observed clocks, using random periods within each window, random phases and block-resampled residuals. Fit the injected signals with the same projection and cutoffs. Report power both for the independent search and for the original-to-independent frequency transfer.
- Check the three close neighbors, ensemble gain, and registration shifts at each period transferred from the original data.

## Results

The analysis retained 241 original and 114 independent measurements. It excluded one isolated original visit. The fitted primary periods were 1.57879 hours for the original series and 1.59341 hours for the independent series. Subtracting the primary left 1.45% and 1.41% residual RMS, respectively.

| Search window | Original peak (h) | Original search-adjusted p | Independent peak (h) | Independent p at the original period |
| --- | ---: | ---: | ---: | ---: |
| Possible first overtone, 1.201–1.249 h | 1.24890 | 0.131 | 1.24890 | 0.040 |
| Possible fundamental, 2.027–2.107 h | 2.10723 | 0.212 | 2.10723 | 0.497 |
| Exploratory window | 0.97699 | 0.316 | 1.26975 | 0.063 |

The 1.24890-hour peak is pinned to the upper end of its search interval, giving a period ratio of exactly 0.785. Extending the independent scan beyond the window moves that peak to about 1.266 hours. At the locked 1.24890-hour period, the independent semiamplitude is 0.43 ± 0.23 percentage points in the differential aperture and 0.29 ± 0.21 in the raw aperture. Neighbor 806 also shows power at the locked period, with a diagnostic pointwise p of 0.002. The late original cadence has substantial spectral-window response at the frequency separation from the primary.

On 112 visits shared with the auxiliary series, the target-only semiamplitude is 0.45 ± 0.23 percentage points. Adding neighbor 806 alone gives 0.42 ± 0.24. Adding frame gain alone gives 0.25 ± 0.24. Adding both gives 0.30 ± 0.25 and pointwise p = 0.27. This quantifies the weak feature’s sensitivity to the comparison-star gain without assigning a unique cause.

| Injected semi-amplitude | Independent scan, short / long window | Original-to-independent transfer, short / long window |
| --- | ---: | ---: |
| 0.25% | 93/512 / 85/512 | 16/512 / 11/512 |
| 0.50% | 348/512 / 324/512 | 219/512 / 200/512 |
| 1.00% | 512/512 / 512/512 | 512/512 / 511/512 |

There are **zero confirmed additional periods**. The archived curves readily recover a steady 1% secondary semiamplitude in the two radial-mode windows, while recovery for a 0.5% secondary is incomplete. These are light-curve injections conditional on the measured cadence, noise and tested period ratios. The primary radial mode remains open.

The completed run is `/Volumes/RomanSweep/archives/source-820-modes/20261212T050000Z/`. SQLite runs 93–94 succeeded. The snapshot passed `PRAGMA integrity_check`, both report hashes matched the SQLite events, and all eight SHA-256 entries verified. The measured peak was 421 MiB and 0.96 CPU cores.

The [denser visit-disjoint repeat](ROMAN_LMC_SOURCE_820_MODE_REPEAT.md) used 290 usable new visits from the same November 30 observing block. The 1.24890-hour amplitude was 0.18 ± 0.15 percentage points after correction for frame gain and neighbor 806, with p = 0.186.

## Reproduce

```bash
run="$(date -u +%Y%m%dT%H%M%SZ)"
bash scripts/run_roman_lmc_source_820_modes.sh "$run"
bash scripts/run_roman_lmc_source_820_modes.sh "$run" diagnose
```

The runner uses the same certified Docker image with 1.5 CPUs, 2 GiB of RAM and memory plus swap, and one numerical thread. It runs with `--network none` and read-only source mounts. It writes to the shared sweep SQLite ledger and seals a snapshot with the periodograms, residuals, injection rates and results.
