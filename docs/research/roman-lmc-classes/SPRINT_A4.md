# Discovery Funnel v2 Sprint A4

13 December 2026 · Roman Dataset M · Offline run `20261213T190350Z`

## Release gate

The Docker dry run blocked the full replay. The specified detector-rate veto flagged 945 of 3,815 detector-visits (24.77%, required <5%). It caught one of A2's ten shared-peak visits. Only 2 of 50 injected flare peak visits landed on flagged detector-visits, within the limit of five. On WFI02, WFI03, WFI04, WFI05 and WFI10 the median and robust MAD of the excursion fractions were zero for both signs, leaving the 2.5% cutoff in effect. The sole flagged A2 coincidence was a reversed excursion on WFI02, with one of 30 usable stars exceeding the threshold.

The 200-star dry run verified exact row-permutation invariance, disjoint and buffered visit splits, and the WFI09-180283/source-5025 merge. Two of the 20 shuffled quiet controls triggered positive flare alerts. Both used the signed 60% fallback. No shuffled control passed the periodic or eclipse gates. The periodic and eclipse scoring logic and the production pixel-vetting logic retain their earlier thresholds. A4 full-scan recall and live alerts are unmeasured.

## Read-only diagnostics

- **Eclipses.** A2 and A3 each recovered 0/1, 1/5 and 32/44 in the theoretical paired S/N bands below 5, 5–<7 and ≥7, respectively. The optimistic box S/N uses the unmodified host's discovery `sigma_diff`, the injected depth, the largest contiguous in-event sample in each arm (capped at 15) and eight ideal shoulder measurements. It uses the smaller of the two half scores, consistent with the frozen paired score. Real coverage of shoulders, correlated errors and waveform vetoes can all reduce recovery from this reference.
- **WFI01-820.** The historical A2 and A3 high/low stacks both used Nov 29–30 alone. The standalone Nov 17 check passed with PSF1 at 4.429σ and remained unresolved with PSF2 at 3.122σ. The new combined groups each contain 12 visits from Nov 17 and 12 from Nov 29–30. Epoch-mean subtraction moved PSF1 from 2.322σ to 3.198σ and PSF2 from 2.193σ to 3.187σ. The combined diagnostics fall below the 4σ localization threshold. Subtraction used the same exposures and retained the original per-frame weights, so its S/N omits covariance from the estimated epoch means. Across the audit, 96 distinct native cutouts passed checksum verification. Signed dipoles and per-visit masks are recorded in the archive.

## Reproduce

The pinned science image, 1.5 CPUs, 2 GiB memory and swap ceiling, single numerical thread and RNG seed `20261213` are set by the runner. It binds RomanSweep and the evidence inputs read-only, runs with `--network none` and writes to a named Docker volume.

```bash
run=$(date -u +%Y%m%dT%H%M%SZ)
export ROMAN_CLASS_VOLUME=1
bash scripts/run_roman_lmc_class_a4.sh dry "$run"
# On the frozen cohort, the dry command exits 1 after writing release_preflight.json.
# The next commands run the independent audits and seal the result.
bash scripts/run_roman_lmc_class_a4.sh diagnostics "$run"
bash scripts/run_roman_lmc_class_a4.sh report "$run"
bash scripts/run_roman_lmc_class_a4.sh export "$run"
cd "outputs/roman-lmc-class-search/$run"
shasum -a 256 --check --quiet SHA256SUMS
sqlite3 -readonly progress.sqlite3 'PRAGMA integrity_check; PRAGMA foreign_key_check;'
```

The archived `README.md` contains the three-sprint comparison and both diagnostic tables. `common_mode_audit.json` has per-detector and per-sign thresholds, while `release_preflight.json` and `dry_run.json` record the hard-gate results. `eclipse_audit.json` lists the 50 individual theoretical S/N values and `pixel_audit.json` records exact visit selections and both PSF measurements. All 15 SHA-256 checks passed. SQLite integrity returned `ok` with zero foreign-key violations. Aggregate in-container wall time for the dry, diagnostics and report stages was 12.28 s, with peak process RSS of 363.5 MiB.
