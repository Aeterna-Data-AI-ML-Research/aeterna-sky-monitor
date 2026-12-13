# Roman LMC transit research readiness

On 12 December 2026, an offline audit replayed the frozen WFI04/WFI05 benchmark and tested a precision-based search cohort on the three development detectors. The commissioning data support transit-method research and a narrowly scoped independent follow-up. The broader planet search still needs a larger unmodified control sample and more consistent blind 1% recovery. This run acquired zero new exposures and preserved the original holdout and alert dispositions.

## Recovery on the frozen holdout

Each detector contributed 30 evaluated stars observed during the same 438-visit sequence. The injected depth was 1%. A covered trial contains at least three events with two half-exposure or better in-transit samples per event, plus at least ten other samples. All-trial recovery includes the grid points with inadequate coverage. The intervals resample entire stars within each field 10,000 times, keeping each star's phase, duration, and period trials together. They describe sampling across these stars under the observed cadence. Two detectors cannot establish uncertainty across future detectors or observing campaigns.

| Field | Covered trials | Covered recovery | Star-bootstrap 95% interval | All-trial recovery | Unmodified alerts |
| --- | ---: | ---: | ---: | ---: | ---: |
| WFI04 | 120,949 | 115,850 (95.78%) | 89.67–99.53% | 81.54% | 0/30 |
| WFI05 | 120,881 | 90,429 (74.81%) | 60.60–87.45% | 63.65% | 1/30 |
| Combined | 241,830 | 206,279 (85.30%) | 77.77–92.19% | 72.59% | 1/60 |

Both fields covered about 85.1% of the grid. Their difference in covered recovery was 20.98 percentage points, with a 95% star-bootstrap interval of 6.99–35.84 pp. The pooled point estimate exceeds the 80% benchmark, while its interval includes outcomes below 80%. Recovery with the exact ephemeris was 94.11% across covered trials. The median per-star covered recovery was 99.97% on WFI04 and 95.39% on WFI05. The tenth percentiles were 94.42% and 0.34%, respectively.

| Duration | WFI04 covered | WFI05 covered | Combined covered | Combined all trials |
| --- | ---: | ---: | ---: | ---: |
| 15 min | 92.86% | 65.35% | 79.12% | 65.32% |
| 30 min | 96.31% | 76.69% | 86.50% | 73.13% |
| 45 min | 96.93% | 78.28% | 87.61% | 75.30% |
| 60 min | 96.92% | 78.49% | 87.70% | 76.61% |

At periods of 2.5 to under 5.5 hours, over 99.6% of trials had enough samples. At 5.5–7 hours, coverage dropped to 57.90% and blind recovery fell to 48.19% over the full grid in that band. The report JSON includes all duration-by-period cells and intervals.

### Why WFI05 lost recovery

The replay used the stored corrected flux, error, and native-pixel response, the frozen period grid, and the same score and veto inputs. It first checked that each unmodified score and covered trial template matched the sealed record. The ten curves with under 80% recovery accounted for 4,170 of 5,099 WFI04 misses and 26,932 of 30,452 WFI05 misses. The table gives the first applicable reason. An injection whose highest-scoring candidate landed at a different period or failed the event-overlap test went into the ephemeris column. The last column measures the difference between the replayed pre-veto flags and archived final hits.

| Detector | Curve already alerted | Below blind threshold | Wrong ephemeris | Physical veto | Alternate fit or event veto |
| --- | ---: | ---: | ---: | ---: | ---: |
| WFI04 | 0 | 1,515 | 2,208 | 267 | 180 |
| WFI05 | 3,934 | 16,522 | 5,517 | 306 | 653 |

Source 138024 entered the preexisting-alert category because the frozen benchmark gives zero injection credit to a curve that already passes vetting. WFI05 source 84365 had 25.77% point-to-point scatter and a 5.51 pp median depth uncertainty despite passing single-image qualification. It lost all 4,053 covered trials below the blind threshold and recovered just 33 with the exact ephemeris. On WFI05 source 117934, 3,961 trials instead found the wrong ephemeris. Further loosening the alternate-fit veto would address only a small part of the WFI05 deficit in these replayed curves.

### Precision selection on development stars

The audit applied the existing 0.127 pp depth-precision target and 1% point-to-point scatter target together on WFI01–03. The depth error is the median across covered templates. Sources remained eligible regardless of their alert or injection outcome. This is a retrospective sensitivity test of a smaller search population with full light curves. Its yield and alert rates need a fresh prospective test, with precision measured on a separate set of visits before opening the search data.

| Development field | All stars | Covered recovery, all | Stars passing precision targets | Covered recovery, precision subset | Subset alerts |
| --- | ---: | ---: | ---: | ---: | ---: |
| WFI01 | 30 | 49.08% | 3 | 11,179/12,059 (92.70%) | 0 |
| WFI02 | 30 | 80.78% | 14 | 55,008/56,525 (97.32%) | 0 |
| WFI03 | 30 | 75.14% | 12 | 46,200/48,356 (95.54%) | 0 |
| Combined | 90 | 68.35% | 29 | 112,387/116,940 (96.11%) | 0 |

The cohort kept 29 of 90 stars. A future survey estimate must account for the excluded stars and the sky coverage. Keep both recovery denominators and report the number of stars rejected because of scatter or depth uncertainty.

## Alert evidence and acquisition decisions

- **Unmodified controls.** One alert among 60 held-out stars gives a one-sided exact binomial 95% upper bound of 7.66%. Under the independent-star model, zero, one, and two total alerts require at least 299, 473, and 628 total controls, respectively, to bound the rate below 1%. For the unchanged benchmark, the best case with the current alert still counted requires 413 more controls. Shared visits and calibration can correlate alerts. Spread the prospective control sample across detector fields and observing blocks and report alert counts for each group before interpreting a pooled interval.
- **Existing reserves.** The six certified detector archives contain 42 unscored frozen reserves. Among them, 16 are on WFI04/WFI05. The audit checksum-verified 2,628 retained stamp packs and found zero of the 42 reserves in them. Qualification catalogs identified larger pools, but a count from a single visit is insufficient to score another unmodified time series. The next acquisition design should predeclare the precision cohort and control count, check WCS coverage and disk costs, and reuse the existing headers before requesting pixels. A new precision-selected search defines a new population and needs its own false-alert test.
- **Independent coverage of 80941 and 138024.** Dataset M's official visit roster and Roman SIAF predict no early-block coverage on any detector for either coordinate. The 140 late visits intersect both positions. At the locked 5.375-hour period of 80941, the late subset supplies 21, 1, and 1 nominal samples in the three intersected event windows. At 2.75 hours for 138024, it supplies 14, 15, 1, 1, and 1. Both fall short of three adequately sampled independent events. These are nominal footprint and time estimates using the original visit-start clock. They do not incorporate actual WCS, pixel flags, or photometry. A targeted single-event test of 80941 could test consistency at the predicted epoch. Repeated confirmation needs additional suitable epochs. Source 138024 stays in the held-out alert count.

## Replay and checks

The run reused the certified Docker arm64 image with 1.5 CPUs, 2 GiB memory, 2 GiB memory plus swap, and one numerical thread. Science archives were mounted read-only and analysis used `--network none`. The JSON, resource log, and SQLite snapshot passed their SHA-256 manifest. SQLite run 61 succeeded and `PRAGMA integrity_check` returned `ok`. Peak sampled working set was 233 MiB and peak sampled CPU was 1.00 core.

```bash
run="$(date -u +%Y%m%dT%H%M%SZ)"
bash scripts/run_roman_lmc_research_readiness.sh "$run"
cd "/Volumes/RomanSweep/archives/research-readiness/$run"
shasum -a 256 -c SHA256SUMS
sqlite3 -readonly readiness.sqlite3 'PRAGMA integrity_check'
```

The completed run is under `/Volumes/RomanSweep/archives/research-readiness/20261212T003636Z/`. The current run shares the sweep's working SQLite ledger at `/Volumes/RomanSweep/work/20261211T134603Z/progress.sqlite3`. See the [original detector holdout](ROMAN_LMC_FROZEN_VETTING_HOLDOUT.md) for the frozen settings and [sweep procedures](ROMAN_LMC_17DET_SWEEP.md) for the APFS staging setup.
