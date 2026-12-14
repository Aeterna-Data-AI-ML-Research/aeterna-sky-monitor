# WFI09-180283 · WFI08 detector history and wing-fit follow-up

14 December 2026 · Roman Dataset M, PID 1018 · Verification protocol v2026.2.2

WFI09-180283 remains `TIER_3_EXPLORATORY`. The tests used the existing 216 WFI08 and 579 WFI09 F146 cutouts. The wing fits recovered more per-visit measurements and weakened the held-out waveform, so the verification replay retained the WFI08 aperture photometry.

## Fixed-pixel detector history

The audit mapped each usable visit's 3 px footprint to the same physical detector pixels in all scheduled Dataset M visits during the previous 30 minutes. A complete clean history required every predecessor check to pass and a verified immediate predecessor within five minutes. A single DQ-flagged pixel could invalidate a predecessor check. Every failed predecessor check on either detector contained a `JUMP_DET` flag. The audit found no saturation or persistence flags on the inspected target or predecessor pixels. Illumination from other programs remains unverified.

| Detector | Verified predecessor checks | Usable aperture visits with complete clean history |
| --- | ---: | ---: |
| WFI08 | 1,419 / 1,889 (75.1%) | 4 / 129 |
| WFI09 | 7,359 / 7,510 (98.0%) | 434 / 569 |
| Combined | 8,778 / 9,399 (93.4%) | 438 / 698 |

On WFI08, jump flags affected 470 predecessor checks across 86 earlier frames, and 284 failed checks involved a single flagged pixel. Eighty of the 216 WFI08 visits already had a jump in their own 3 px aperture and were excluded from the aperture sequence. A flagged predecessor can invalidate the history of several otherwise usable visits. `JUMP_DET` identifies flagged ramp discontinuities. These stamps do not establish the physical origin of each jump.

The WFI09 waveform repeated on 93 clean holdout visits at the fixed 1.68085 h period, with adjusted p = 0.000061. Semiamplitude changed from 2.103 to 2.106 percentage points (pp), while the leading conditional GP alias weight moved by 5.3 pp. The protocol requires at least 95% history coverage and a maximum 2 pp alias-weight shift. The four clean WFI08 visits could not support the corresponding phase test.

## Why the WFI08 leakage bound is wider

At 1.68448 h, the two WFI08 PSFs gave near-neighbor semiamplitude upper bounds of 3.76 and 7.09 pp, and far-neighbor bounds of 4.45 and 6.51 pp. The full WFI09 series gave 0.66–0.94 pp across those same checks. On the conservative PSF split, WFI08's aperture transfer coefficients were only 0.054 and 0.037 for the near and far neighbors. The wider companion-rate uncertainty dominated the WFI08 leakage bound.

We applied the actual WFI08 relative timestamps to WFI09 at one-hour intervals and matched the nearest observations within 1.25 minutes. Fifteen overlapping windows per neighbor and PSF passed the 100-visit floor. Their median upper bounds ranged from 2.28 to 2.86 pp. Shorter sampling accounts for part of the wider WFI08 bounds. The difference that remains also includes detector, PSF, and observing-epoch effects. The windows share visits and serve as a sensitivity comparison. [Cadence comparison](cadence_comparison.json)

## Joint fit and held-out waveform

We fitted the target, two principal neighbors, an outer scene component, and a tilted local sky on the native pixels. Both variants excluded pixels within 2.7 px of the two neighbor cores. The fixed target-wing variant additionally masked the target inside 1.6 px. Each independently trained WFI08 ePSF was used for fitting once and to inject the alternate ePSF once. We tested the four retained alias families at both their primary and strict-mask centers. The matched timing evaluation used 71 training visits, a 30-minute guard, and the same 52 withheld visits for every method.

| WFI08 method | Matched holdout RMS (pp) | Recovery of injected target semiamplitude |
| --- | ---: | ---: |
| Adopted 2.5 px aperture | 0.841 | Reference comparison |
| Fixed target wings | 8.231–14.516 | 29–35% |
| Target core with neighbor wings | 1.367–4.488 | 60–86% |

The 2.19 pp injection tests used the alternate PSF to probe model mismatch directly. The fitted target-wing mask retained a median 58.5–59.0% of the template's modeled signal on the measured pixels. The aperture comparison and injection recovery are separate measurements. Both joint fits returned signed fluxes on all 216 visits, but their worse held-out residuals prevented promotion.

The adopted aperture's conservative WFI08 leakage bounds were 0.381–0.382 pp for the near neighbor and 0.239–0.243 pp for the far neighbor. The leakage budget was 0.219 pp. Keeping the target core while fitting neighbor wings brought the nearer neighbor below budget across all alias and PSF combinations (0.073–0.176 pp). It cleared eight of 16 farther-neighbor tests (0.145–0.371 pp). The target amplitude loss and dependence on the fitted PSF kept the diagnostic from replacing the aperture. [Per-alias leakage limits](wing_leakage_limits.csv)

## Protocol outcome and replay

| Gate | v2026.2.2 |
| --- | --- |
| 0 · Provenance | PASS |
| 1 · Detector hygiene | WARN |
| 2 · Independent persistence | WARN |
| 3 · Localization | WARN |
| 4 · Correlated timing and aliases | WARN |
| 5 · Multiband physics | UNAVAILABLE |
| 6 · Catalog novelty | PASS |

The [schema-validated receipt](gate_receipt.json) is a copy of the original result. Its evidence paths and SQLite run IDs resolve within the local run archive. The protocol trial, native fits, and stage logs are in `outputs/roman-180283-wing/20261214T002824Z/`. Cadence sensitivity is in `outputs/roman-180283-wing/cadence-20261214T002940Z/`. The protocol run used about 230 MiB peak memory. Both bundle manifests and all SQLite integrity and foreign-key checks passed.

Run from the repository root with the original science image locally available, the sealed `outputs/roman-180283-verification/20261213T232155Z/` input, the original joint and review archives, and the verified WFI08 native stamps under `tmp/roman-lmc-phase/20261211T054459Z/micro-stamps/`. The cached `roman-known-phase-a-20261213T205947Z` volume supplies the existing schema dependencies. The runner checks the parent manifest, uses read-only inputs, runs offline with one numerical thread, 1.5 CPUs, and a 2 GiB RAM-plus-swap ceiling, and verifies the exported checksums.

```bash
bash scripts/run_roman_lmc_180283_wing.sh wing
bash scripts/run_roman_lmc_180283_wing.sh cadence
```
