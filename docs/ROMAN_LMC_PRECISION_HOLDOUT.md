# Prospective Roman precision holdout

This experiment applies the development thresholds of 1% point-to-point scatter and 0.127 percentage points (pp) depth uncertainty to a new Roman detector before scoring any of its search pixels. The [readiness audit](ROMAN_LMC_RESEARCH_READINESS.md) used measured precision from the same visits as the injection search. The prospective experiment instead estimates precision from separate visits and carries the remaining uncertainty into the holdout.

## Selection and visit split

- WFI06/F146 is the first detector by index outside the six completed detector cohorts and the earlier WFI09 benchmarks. Sources must also be more than 6 arcsec from the archived target and calibration rosters.
- The search uses the same 438 Dataset M visits and 2.5–7-hour period grid as the frozen WFI04/WFI05 benchmark. The candidate catalog uses the separately reserved qualification visit. Independent precision measurements use 72 of the 140 previously reserved late visits, with six chronological groups of 12 chosen for contiguous timing. The catalog, precision, and search visit lists are disjoint.
- Before collecting pixels, the header stage checks the frozen three-event geometry and projects a grid through the calibrated WCS of every planned visit. The catalog-plan stage repeats that coverage check at each star and training reference. It uses the frozen single-image clean-core, isolation, and 0.45% formal-error cuts and limits the initial precision cohort to the 40 brightest by formal precision.
- Qualification uses the pooled native-pixel calibration with a minimum of 48 accepted visits for each throughput reference. For each candidate, the scaled median absolute deviation of adjacent normalized flux differences estimates point-to-point scatter. At least 25 adjacent pairs are required. The projected depth uncertainty propagates the studentized qualification error and measured native response through the search template norms, using timestamps and geometry. It assumes full photometric coverage and a constant effective per-visit uncertainty. Actual search masks and time variability in response or scatter can change the achieved precision.
- The freeze accepts up to 30 stars that pass both precision cuts and records their coordinates, traceable acquisition receipts, the source code digest, and the exact search recipe. The test measures the usual native-pixel injection response, applies the frozen alternate-calibration and physical vetoes, and counts each unmodified scored star once for alerts. Any selected stars lost to search DQ or coverage still count in the all-trial recovery denominator.

## Coverage and qualification results

All 510 search and qualification WCS headers verified. All 49 test grid positions had common coverage, and the 21.14-hour search clock admitted 4,053 of 4,736 templates before any pixel masks. The catalog visit yielded 91 bright candidates with full verified footprints. The 40-star subset and 12 disjoint references were frozen before temporal qualification. Twenty-one targets passed both cuts. Eight failed the scatter cut, two failed the projected depth error cut after passing scatter, and nine lacked usable measurements or enough adjacent pairs to estimate precision. Among the selected stars, median qualification scatter was 0.724% and median projected depth error was 0.098 pp.

SQLite run 67 closed the selection before run 68 opened search pixels. The precision freeze SHA-256 is `04ace85b48fa5aa126b92fc7cea6a1c3a29567e7a2c7c14f16e146c844704c6b`. A connection error on the catalog exposure was resolved by verifying 50 bounded byte ranges and assembling them atomically. The original failure and retry are in the ledger.

## Held-out results

All 438 WFI06 search packs verified, and all 21 selected stars were scored. The frozen search recovered **21,185/84,686 covered 1% injections (25.02%)** and **21,185/99,456 scheduled injections (21.30%)**. The known-ephemeris test recovered **69,987/84,686 (82.64%)**. A supplied period and phase removed much of the blind-search loss.

| Duration | Recovered | Covered recovery | All-trial recovery |
| --- | ---: | ---: | ---: |
| 15 min | 1,615 | 7.85% | 6.50% |
| 30 min | 4,696 | 22.33% | 18.89% |
| 45 min | 6,912 | 32.35% | 27.80% |
| 60 min | 7,962 | 36.67% | 32.02% |

Thirteen unmodified stars raised raw alerts. Seven passed the fixed vetting, for **7/21 (33.33%)** and a one-sided 95% binomial upper bound of **53.59%** under independent stars. The seven alerted curves contribute zero blind injection credit by design. Their astrophysical dispositions remain unresolved. The benchmark counts them as review triggers. Both the 80% recovery and below-1% alert criteria failed.

The median search scatter increased to 1.178%, and median achieved depth uncertainty was 0.187 pp. The achieved depth uncertainty was a median 1.81 times each star's qualification forecast. Six stars stayed below 1% scatter, and only one star met both cuts again. The screen projected full visit support and was applied before the search. Near-identical geometric coverage and the drop in measured precision show why the development result of 96.11% recovery among retrospectively selected stars did not transfer. Further work should validate the precision forecast across multiple independent time segments and detector fields before using it to define a search population.

The verified run is `/Volumes/RomanSweep/archives/precision-holdout/20261212T013414Z/`. The archive includes the per-duration and per-star trial counts, the complete alert dispositions, the qualification roster and forecast, the resource traces, and the SQLite snapshot. The successful offline scoring run was SQLite row 69. Docker reported the requested CPU, memory and swap limits, an isolated network, and read-only science input mounts.

## Reproduce

```bash
run="$(date -u +%Y%m%dT%H%M%SZ)"
for stage in headers catalog-acquire catalog-plan qualify-acquire freeze search-acquire score; do
  bash scripts/run_roman_lmc_precision_holdout.sh "$stage" "$run" || break
done
```

The launcher reuses the certified Docker image with 1.5 CPUs, 2 GiB memory, a 2 GiB memory-plus-swap ceiling, and one numerical thread. The catalog plan, freeze, and science score run without network access. Acquisition stores checksum-verified checkpoints on the existing APFS staging volume. SQLite is shared with the original detector sweep and a read-back snapshot and SHA-256 manifest are saved with the holdout archive.
