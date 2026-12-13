# Discovery Funnel v2 Sprint A2

13 December 2026 · Roman Dataset M · Offline archive replay

## Verified result

Run `20261213T174013Z` scored 22,134 eligible unique stars. The 200-star dry run passed, including all 20 shuffled quiet controls. Every live trigger received the two-PSF audit. WFI09-180283 was the only source localized by both PSFs. None of the 21 positive flares localized and the sign-reversed search flagged 27.

| Canary class | Recovery on 50 covered trials | Gate |
| --- | ---: | --- |
| Pulsators | 46/50 (92%) | Pass at 75% |
| Eclipses | 33/50 (66%) | Fail at 70% |
| Flares | 29/50 (58%) | Fail at 60% |

WFI01-820 led the periodic ranking at 1.59626 h with holdout S/N 21.05 and exact block-sign p = 2/16,384. Its localization remained unresolved in this replay. WFI09-180283 ranked second at 1.66829 h. Its two native fits localized the contrast to the target at 4.92σ and 4.25σ. This test supplies new pixel evidence on the existing archive, conditional on the frozen frequency and the chosen contrast groups. It leaves the earlier cross-detector alias and catalog questions open.

The full three-run comparison, candidate table, JSON scores and SQLite ledger are under `outputs/roman-lmc-class-search/20261213T174013Z/`. All 48 hashes verified and SQLite returned `ok`. The staged replay took 304.68 s with peak process RSS of 526.5 MiB. The tested recovery thresholds keep Sprint B paused.

## Sprint A diagnostic before changes

Noise scales are fractional flux. The gap runs from the last discovery sample to the first holdout sample. An em dash marks an unavailable measurement.

| Benchmark | Total / discovery / holdout visits | Discovery span (h) | Gap (h) | Raw adjacent `σ_diff` | Sprint A `σ_eff` | Sprint A trial (h) | Why it missed |
| --- | ---: | ---: | ---: | ---: | ---: | ---: | --- |
| WFI01-820 | 240 / 109 / 131 | 5.767176194 | 288.686805853 | 0.013483121 | 0.093224051 | 1.605036334 | Discovery S/N 3.45 and holdout S/N 3.74 |
| WFI09-184508 | 427 / 217 / 197 | 12.675417902 | 0.517880394 | 0.010956331 | 0.023893699 | 2.170594721 | Discovery S/N 3.61 and signed holdout S/N −2.26 |
| WFI09-180283 | 493 / 278 / 202 | 12.675418115 | 0.517880403 | 0.014289937 | 0.072620680 | 1.670911720 | Discovery S/N 3.98 and holdout S/N 2.58 |
| OGLE-LMC-DSCT-08557 | 26 / 14 / 8 | 2.250320890 | 0.596923079 | — | — | — | Fewer than 12 holdout samples and zero discovery pairs within five minutes |
| OGLE-LMC-DSCT-08666 | 80 / 45 / 27 | 2.450834427 | 0.528438088 | 0.009396271 | 0.066789786 | 0.944724807 | Discovery S/N 1.59 and signed holdout S/N −0.23 |

The Sprint A exclusion ledger contains 10,909 unique sky groups. Of these, 3,453 had fewer than 24 total visits, 7,447 had fewer than 12 visits in at least one split, and 9 had a nonpositive extraction zero point.

## Replay

The periodic search uses the adjacent-difference scale at discovery. It estimates the 30-minute inflation factor from each arm’s residuals after subtracting the tested waveform. A gap above 24 hours permits free holdout phase at the frozen discovery frequency and requires the exact 30-minute block sign-flip test. Same-epoch projections retain the signed discovery phase. Both arms must beat a linear trend in BIC by more than 10. The search reports peaks within 2% of the upper period boundary. For flares, the positive and reversed scans use identical event-excluded quiet measurements and the same thresholds.

The pixel audit uses frozen held-out contrast groups. Where archived models with separate reference stars exist, the replay uses that pair. The retained-stamp route requires each PSF to be trained on disjoint discovery visits using the available clean reference roster. The target and other alerted sources are excluded from training. Every alert has a pixel disposition. Missing coverage or inadequate empirical PSF training support remains untested. A fit attempted on both PSFs can remain unresolved.

From the repository root, with the original archives mounted at `/Volumes/RomanSweep`:

```bash
set -e
run=$(date -u +%Y%m%dT%H%M%SZ)
export ROMAN_CLASS_VOLUME=1
bash scripts/run_roman_lmc_class_search.sh sprint_a2 "$run"
bash scripts/archive_roman_lmc_classes.sh "$run"
cd "outputs/roman-lmc-class-search/$run"
shasum -a 256 --check --quiet SHA256SUMS
sqlite3 -readonly progress.sqlite3 'PRAGMA integrity_check; PRAGMA foreign_key_check;'
```

The runner uses the pinned image, an offline Docker network, 1.5 CPUs, 2 GiB memory including swap, a single numerical thread, and seed 20261213. The sealed report compares all three runs and distinguishes coverage-conditioned light-curve injections from unmodified real alerts.

The seed fixes the injected periods, amplitudes, phases and placement conditional on timestamps and masks. Comparisons with Sprint A use each run's own covered denominator. The live sign-reversed scan measures the incidence of negative excursions under the same gate. It supplies an empirical check on contamination and retains the original counts for audit.
