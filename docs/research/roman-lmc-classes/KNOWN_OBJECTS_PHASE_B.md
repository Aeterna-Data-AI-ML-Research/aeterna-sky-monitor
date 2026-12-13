# Roman known-object validation Phase B

14 December 2026 · Dataset M · PID 1018 · F146

The offline rerun improved the frozen 19-object panel from **6 to 7 full validation passes**. WFI09-180283 passed both pixel fits after the rival-neighbor rule was corrected. All five clean fresh targets passed the corrected single-PSF localization. The blind timing scores were byte-for-byte identical, and the same 20 shuffled quiet controls produced **0/20 alerts**.

## Centering and rival-neighbor checks

The native crop origins, WCS inversion, and ePSF grid centers passed the coordinate audit. The phased fit had used the catalog-projected position as the fixed Roman source center. Static fits put the five clean sources **0.39–0.94 pixels higher in detector Y**. The verifier now estimates a stable source center from direct native images in the discovery visits, then freezes that center for the phased pixel fit. The median signed Y dipole dropped from **+0.440 to +0.136 pixels**, and the median dipole radius dropped from **0.521 to 0.181 pixels**.

The rival-neighbor veto now requires both an absolute contrast greater than 75% of the fitted source contrast and an absolute neighbor S/N of at least 3.0. The target detection threshold stays at **4σ** and the dipole limit stays at **0.450 pixels**. For WFI09-180283, the archived fits on 480 native visits had rival contrast ratios of 1.240 and 0.914, with neighbor S/N of 1.91 and 0.97 respectively. The rerun verified that the archived fits matched the same light curve and score before applying the revised gate to their fit statistics. This passes the pipeline localization check. The identity and subtype of the variable remain open.

## Before and after

The offsets below are radial dipole measurements from PSF1. The complete CSV preserves signed offsets, target and neighbor S/N, and both PSFs for each applicable row.

| Target | PSF1 S/N before → after | PSF1 dipole radius before → after (px) | Result |
|---|---:|---:|---|
| OGLE-LMC-DSCT-01398 | 19.94 → 53.49 | 0.581 → 0.335 | PSF1 passes |
| OGLE-LMC-DSCT-01464 | 12.74 → 68.64 | 0.549 → 0.169 | PSF1 passes |
| OGLE-LMC-DSCT-01348 | 32.10 → 71.88 | 0.521 → 0.181 | PSF1 passes |
| OGLE-LMC-ECL-47699 | 25.15 → 38.67 | 0.483 → 0.049 | PSF1 passes |
| OGLE-LMC-ECL-48058 | 31.43 → 47.96 | 0.415 → 0.274 | PSF1 passes |
| OGLE-LMC-DSCT-08933 | 7.91 → 7.91 | 0.616 → 0.616 | Neighbor favored |
| OGLE-LMC-ECL-47843 | 1.95 → 1.42 | 1.763 → 2.400 | Below 4σ and above the dipole limit |
| WFI09-180283 | 17.96 → 17.96 | 0.074 → 0.074 | Both PSFs pass the revised veto |

The nearest detected Roman source to the DSCT-08933 projection was offset by approximately `(−1.30, −0.93)` pixels. The static target fit was ambiguous, so the pipeline kept the original target center. ECL-47843 had a stable static shift of approximately `(−0.03, +0.26)` pixels. Its variable difference fit still failed. ECL-31768 had 579 saturated native cores and no usable aperture light curve.

The seven fresh alerts were evaluated with PSF1 only because the archived 31 × 31 stamps lacked enough independent clean reference stars. They therefore remained below the full two-PSF validation gate. The seven full panel passes comprise two localized periodic signals, the expected catalog veto for WFI05-83636, and four quiet controls. The total is a validation-panel count across these distinct outcomes.

## Building independent PSFs for new patches

The [Phase A acquisition path](KNOWN_OBJECTS_PHASE_A.md) selects isolated, unsaturated reference stars in a wider same-detector calibration cutout, projects their positions across the sampled visits, and retrieves native reference stamps. Each reference star belongs to one training group. Each group needs at least five reference stars and 25 clean stamps across multiple visits. The bundle stores the ePSF arrays, hashes, reference IDs, and visit receipts. Insufficient support is recorded explicitly.

The offline WFI06 contract test used two disjoint groups of six stars. It obtained 76 and 124 clean stamps across 24 visits and produced distinct checksums. The same test recovered a synthetic `(+0.20, +0.60)` pixel shift and passed six veto-boundary checks. This test exercised the builder on archived training pixels.

## Reproduce and verify

Run from the repository root with the original Phase A bundle and pinned Docker image available locally. The runner mounts the sealed inputs read-only, generates blind scores before opening the labels, and runs both containers with `--network none`, 1.5 CPUs, 2 GiB memory including swap, and one numerical thread.

```bash
bash scripts/run_roman_lmc_class_b.sh --config configs/known_objects_19.json
```

The original Phase A bundle is `outputs/roman-known-objects-validation/20261213T205947Z/phase_a/`. The comparison baseline is `outputs/roman-known-objects-validation/20261213T222017Z/phase_b/`. The corrected rerun is `outputs/roman-known-objects-validation/20261213T223217Z/phase_b/`. Use `before_after.csv` for all 19 targets, `comparison_details.json` for fit and registration evidence, `quiet_controls.json` for the shuffled replay, and `psf_contract.json` for the WFI06 training check.

```bash
cd outputs/roman-known-objects-validation/20261213T223217Z/phase_b
shasum -a 256 --check --quiet SHA256SUMS
sqlite3 -readonly progress.sqlite3 'PRAGMA integrity_check; PRAGMA foreign_key_check;'
```
