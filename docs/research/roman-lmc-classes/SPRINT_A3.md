# Discovery Funnel v2 Sprint A3

13 December 2026 · Roman Dataset M · Offline archive replay

## Holdout outcome

Run `20261213T180101Z` retained the same 46/50 pulsator recoveries. The denser discovery box grid recovered 33/50 eclipses and produced no live eclipse triggers. Flare recovery was 17/50 before asymmetry, 8/50 after asymmetry, and 3/50 after the common-mode veto. The corresponding live positive/reversed counts were 12/14, 7/9, and 0/0.

The veto flagged at least one relevant detector and sign on 10/10 coincident A2 visits and flagged 22/23 associated peaks. On visit `0101802001001003064`, WFI02's one negative excess among 30 stars exceeded the percentage rule. WFI10's positive peak had zero reference-ensemble excesses among 34 stars and remained unflagged. The frozen veto was already active at 47/50 injected peak visits before the injection flux was added. The flare recovery and common-mode sanity checks leave the release gate closed.

WFI01-820 and WFI09-180283 remained ranks 1 and 2. The repaired WFI01 second PSF peaked 0.25 px from center. With 24 visits per state, 820's second-PSF dipole decreased from 2.341 to 0.265 px and both temporal halves cleared 1σ. Its full-stack contrast reached 2.95σ with the second PSF and 2.64σ with the first. Both missed 4σ. The WFI05-83636 second PSF already peaked 0.25 px from center in A2. Its large apparent dipole occurs at weak contrast, and A3 found no comparable centering defect for that detector. Source 180283 retained its two-PSF pass and was the only pixel pass among four triggers.

The archive is `outputs/roman-lmc-class-search/20261213T180101Z/`. All 30 SHA-256 checks passed and SQLite returned `ok`. The seven stages took 299.07 s with 578.4 MiB peak process RSS. The ledger marks the real-data sanity event as failed and records the completed diagnostic replay. An earlier preflight stopped at SQLite event logging and was restarted with a valid event status before the full replay.

## Changes frozen for the replay

- **Periodic.** Reuse both Sprint A2 periodic scorers. The report checks equality of all live periodic records and all 50 periodic injections against the sealed A2 run. In pixel vetting, fit the frozen frequency's phase independently in each held-out epoch separated by over 24 h. Draw balanced high and low groups within each epoch, capped at 24 visits per state across epochs. The light-curve scoring split and thresholds stay fixed.
- **Eclipses.** Fill gaps in the discovery box-width grid with all integer widths from 5 to 15 frames. The holdout bank, the 4.5 box merit floor, the depth and duration consistency limits, the combined 5.0 score, and the RR Lyrae skew penalty retain their A2 values.
- **Flares.** Each trial width represents the full candidate FWHM. The quiet mask excludes the nearest visits within 1.5 trial FWHM, up to 35% of the `>30 min`-gap-delimited holdout block. Fewer than 12 remaining visits use the lower 70% of signed flux, exactly mirrored for negative controls. The `(fall − rise)/(fall + rise) > 0.05` guard runs before the common-mode veto. Per-detector and per-visit counts use original, unmodified canonical stars, with a block median and MAD. A same-sign count of at least three stars or above 2% of support flags that detector and visit.
- **PSF support.** In A2, the WFI01 second ePSF peaked 9.45 detector pixels from nominal center while the training samples stopped at radius 8.4 pixels. Sparse single-bin support can dominate when smoothing and renormalizing wing values. A3 rebuilds the two original WFI01 training cohorts with a minimum occupancy of five samples per bin, masks the extrapolated support, and applies the same training estimator to retained-stamp PSFs. The second PSF uses its original separate reference cohort. Both localization thresholds remain fixed.
- **Pixel diagnostics.** Store signed target dipoles inferred from the PSF gradient and per-visit saturation and mask counts, including modeled neighbor cores. A signed dipole is a first-order residual diagnostic. Low-significance target contrasts can produce large ratios. The record distinguishes pixels measured in the stamp from unavailable data outside the stamp.

## Reproduce and verify

Use the existing image and read-only mounted Roman archives. The runner uses one numerical thread, 1.5 CPUs, and 2 GiB memory including swap.

```bash
set -e
run=$(date -u +%Y%m%dT%H%M%SZ)
export ROMAN_CLASS_VOLUME=1
bash scripts/run_roman_lmc_class_search.sh sprint_a3 "$run"
bash scripts/archive_roman_lmc_classes.sh "$run"
cd "outputs/roman-lmc-class-search/$run"
shasum -a 256 --check --quiet SHA256SUMS
sqlite3 -readonly progress.sqlite3 'PRAGMA integrity_check; PRAGMA foreign_key_check;'
```

The archive includes `common_mode_audit.json`, `flare_veto_counts.json`, `canary_recall.json`, `pixel_vetting.json`, and the SQLite ledger. The audit records a failed archived-data sanity check when the ten A2 timestamp coincidences do not meet the per-detector same-sign rule. That result closes the release gate and is retained alongside the diagnostic replay. In particular, simultaneous peaks across different detectors and opposite signs cannot be joined to manufacture a common-mode count.
