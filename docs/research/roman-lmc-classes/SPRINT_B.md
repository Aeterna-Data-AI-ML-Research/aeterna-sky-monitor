# Discovery Funnel v2 Sprint B

13 December 2026 · Roman Dataset M · Offline production replay

Sprint B runs the A2 periodic and eclipse scorers on the checksummed A2 canonical light curves and the 100 frozen periodic and eclipse injections. The replay checks every unmodified periodic and eclipse score and every scored injection against A2. The flare branch is disabled in the survey configuration.

This page records the original Sprint B run. The later [19-object validation replay](KNOWN_OBJECTS_PHASE_B.md) documents the static Roman centering fix and the revised rival veto. WFI09-180283 passes both pixel checks under the revised rule on its archived fit statistics.

## Verified run

Run `20261213T192505Z` scored 22,134 unmodified sources and the 100 frozen injections. Every periodic and eclipse score matched Sprint A2. Both recall gates passed. The dry run took 0.45 s and reported 0/20 alerts on shuffled controls. The Flare branch reported `experimental_off`, with zero live positive and sign-reversed alerts.

| Metric | Sprint A2 | Sprint B |
|---|---:|---:|
| Periodic recovery | 46/50 (92.0%) | 46/50 (92.0%) |
| Eclipse recovery | 33/50 (66.0%) | 33/50 (66.0%) |
| Eclipse recovery at theoretical paired S/N ≥7 | 32/44 (72.7%) | 32/44 (72.7%) |

| Rank | Source | Native visits | PSF1 S/N and offset (px) | PSF2 S/N and offset (px) | Disposition |
|---:|---|---:|---|---|---|
| 1 | WFI01-820 | 240 | 5.18 (+0.242, −0.041) | 6.54 (−0.378, −0.166) | Passed both PSFs. Queued for v2026.2 verification. |
| 2 | WFI09-180283 | 480 | 17.96 (−0.073, +0.009) | 15.81 (−0.063, −0.008) | Both PSFs failed the rival-neighbor contrast gate. |
| 3 | WFI05-83636 | 346 | 0.90 (−2.791, −0.249) | 0.16 (−2.648, −4.160) | Both PSFs unresolved. EROS-2 association veto. |
| 4 | WFI04-58529 | 325 | 4.49 (+1.204, +0.100) | 1.03 (+1.755, −2.659) | Both PSFs unresolved. The cache covers 17 of the 25 catalog groups. |

WFI09-180283 combines 59 native patch visits and 421 native bright-cohort packs, with WFI09 source 5025 as the patch alias and source 5024 as the fitted neighbor. The neighbor's fitted contrast was 124% and 91% of the target contrast under PSF1 and PSF2, above the 75% gate. The neighbor amplitudes have large errors. This result withholds localization and leaves the physical origin open.

WFI01-820 and WFI09-180283 each had zero variability associations within 2″ across the frozen 25-catalog roster. The cached context outside the association cone is incomplete for both sources. The SIMBAD Be candidate is at 3.744″, and the OGLE-III long-period variable is at 2.758″. Both remain context sources. WFI04-58529's incomplete cache is flagged for a future Stage A fetch.

The two OGLE calibrators are recorded as `coverage_underpowered`. OGLE-LMC-DSCT-08557 had 10 discovery visits and 14 holdout visits before the minimum-visit cut. OGLE-LMC-DSCT-08666 had 34 discovery visits and 42 holdout visits, with 1.90 hours of holdout coverage for a 2.46-hour catalog period. Its fixed A2 holdout score also failed.

The final science run took 113.58 s and peaked at 542.1 MiB process RSS. An earlier combined-pixel attempt tripped the configured memory monitor. The final runner copies only each target cutout from its verified pack and releases the associated file cache as it streams. The 13 archived artifacts passed SHA-256 verification, and SQLite returned `ok`. The SQLite provenance records romancal 1.2.0 and CRDS roman_0104.pmap.

## Phased difference imaging

The native scene uses calibrated rate images, ERR, DQ, a constant neighboring-source model, and a per-exposure sky plane. The periodic difference fit uses every eligible native visit from the selected detector archives. Frequency stays fixed and the reference light curve determines an independent phase for each epoch separated by more than a day. For each aligned pixel, a weighted intercept accounts for each epoch's mean and the fit jointly estimates the cosine and sine amplitudes. Projecting out the intercepts yields the same covariance as fitting them explicitly. Residual variance uses the number of usable visits minus the number of fitted epoch means and two harmonic coefficients. The existing spatial registration uncertainty factor and dual-PSF thresholds still apply.

The periodic search and pixel localization are separate gates. The phased stack can use discovery and holdout visits after the frozen timing search to improve localization. Its significance measures localization. The v2026.2 handoff queues candidates for verification and carries the frozen trial periods.

## Catalog evidence

Sprint B checks verified frozen catalog receipts at a 2″ association radius and reports context out to 5″. It propagates catalog positions when both motion and a reference epoch are available. It counts Gaia variability subtables as part of Gaia DR3 and records association coverage separately from context coverage. An incomplete 25-catalog association receives `MISS_REQUIRES_STAGE_A_FETCH`. The SIMBAD regression recognizes the Be candidate and long-period variable outside WFI01-820's association radius. WFI05-83636 has a variable match to EROS-2 lm0010n24210 at 0.637″.

## Reproduce

```bash
run=$(date -u +%Y%m%dT%H%M%SZ)
export ROMAN_CLASS_VOLUME=1
bash scripts/run_roman_lmc_class_b.sh "$run" --config configs/lmc_commissioning_m.json
bash scripts/archive_roman_lmc_classes.sh "$run"
cd "outputs/roman-lmc-class-search/$run"
shasum -a 256 --check --quiet SHA256SUMS
sqlite3 -readonly progress.sqlite3 'PRAGMA integrity_check; PRAGMA foreign_key_check;'
```

The runner uses 1.5 CPUs, 2 GiB memory plus swap, one numerical thread, RNG seed `20261213`, and disabled network access. RomanSweep inputs mount read-only. The pinned science image lacks the Draft 2020-12 validator, so the runner copies the fixed validator dependency set from the existing pinned protocol image into the run's Linux volume before starting the science container. Schema checks execute inside the science container. The ledger records the schema dependency image and the calibration provenance verified against an archived Level 2 header.

`configs/roman_2027_template.json` leaves the approved MAST program IDs, calibration strings, and Stage B archive inputs to be supplied. The standalone Stage A planner accepts a pre-screened local manifest, computes byte estimates per sky tile, and fails when the configured disk cap would be exceeded. It issues zero network requests. Stage B's dry run verifies both configurations, checks the mock estimate, and exercises the cap rejection.
