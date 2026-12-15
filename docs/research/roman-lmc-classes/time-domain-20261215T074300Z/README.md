# Roman LMC time-domain search · 20261215T074300Z

No new discovery confirmed. This offline replay uses existing observations and catalog snapshots. The samples overlap. Counts below must not be added.

## Detection screens

| Search | Eligible series | Alerts | Recovery on injected signals |
|---|---:|---:|---|
| Periodic variability | 22,134 | 4 | 46/50 |
| Off-center periodic variability | 612 | 0 | 336/612 |
| Eclipse-like dips | 22,134 | 0 | 33/50 |
| Off-center eclipse-like dips | 612 | 0 | 43/500 |
| Symmetric brightenings | 2,544 | 0 of 7 initial | 14/36 at 5%, 29/36 at 10%, 28/36 at 20% |
| Brightness steps | 2,544 | 1 of 10 initial | 28/36 at 5%, 35/36 at 10%, 36/36 at 20% |
| Additional brightening and step screen | 1,151 | 6 | No separate calibration |

Shuffled quiet controls produced 0/20 alerts. Off-center timing nulls produced 0/612. These tests do not establish the real-sky false-positive rate.
Injection results measure sensitivity for each trial set only. A null screen cannot exclude missed signals. The fast-flare channel was disabled in the production configuration. Two OGLE δ Scuti controls lacked sufficient split coverage.

## Finder results

The [search receipt](search_receipt.json) lists each source’s screening results and evidence hashes. Timing refers to the held-out finder score. Event steps are signed model changes from alternating six-minute bins within one observing block. These bins cannot establish a second event. Pixels means both image fits support the target. A failed novelty check means a known variable was close enough to veto a new claim. An open check means the available catalog context is incomplete.

| Source | Measurement | Timing | Pixels | Novelty | Interpretation |
|---|---:|---|---|---|---|
| WFI01-820 | 1.59626 h trial | PASS | PASS | OPEN | Neighbor leakage remains open despite both finder fits passing. |
| WFI04-58529 | 4.06957 h trial | PASS | FAIL | OPEN | Image offsets fail. The archived repeat test lacks power. The finder catalog cache is incomplete. |
| WFI05-83636 | 3.76660 h trial | PASS | FAIL | FAIL | Image checks fail and a cataloged variable lies inside the association radius. eros2 lm0010n24210 at 0.637″. Position alone does not identify the period. |
| WFI09-156699 | -3.11% step | PASS | PASS | OPEN | No variable association in the checked tables. Coverage ended during the fade. Cause and recurrence remain open. |
| WFI09-180283 | 1.66829 h trial | PASS | PASS | OPEN | History, independent phase, localization and alias checks remain open. |
| WFI09-198770 | +11.36% step | PASS | OPEN | FAIL | Position matches OGLE-LMC-RRLYR-12360 within 0.037″. No separate pixel attribution. |
| WFI09-216152 | +39.46% step | PASS | OPEN | FAIL | Position matches OGLE-LMC-RRLYR-12456 within 0.101″. No separate pixel attribution. |
| WFI09-221094 | +44.66% step | PASS | OPEN | FAIL | Position matches OGLE-LMC-RRLYR-12433 within 0.073″. No separate pixel attribution. |
| WFI09-223189 | +59.18% step | PASS | OPEN | FAIL | Position matches OGLE-LMC-RRLYR-12442 within 0.052″. No separate pixel attribution. |
| WFI10-36928 | +51.51% step | PASS | OPEN | FAIL | Position matches OGLE-LMC-RRLYR-12498 within 0.164″. No separate pixel attribution. |
| wfi09-holdout-5440 | +48.57% step | PASS | PASS | FAIL | Known OGLE-LMC-RRLYR-12010 at 0.139″. Control replay used the byte-identical prior native screen. |

## WFI09-156699

The nearest exposure to the fitted step center was 2026-11-30T19:35:24.108 UTC. The held-out step S/N was 9.71. The two pixel fits gave S/N 4.43 and 4.42. The corrected change was -2.42 percentage points, with a leave-one-out range of -2.45 to -2.39. The nearby comparison curve changed by +0.15 percentage points.

Coverage ended at 2026-11-30T20:33:46.382 UTC with the final ten visits at a median -3.09%. There is no observed full recovery or second event here. This is insufficient to identify an eclipse, transit or other cause.

## Protocol decisions

The archived verifications for WFI01-820, WFI09-180283 and WFI04-58529 reproduced their original receipts byte for byte from sealed inputs. They cover the original follow-up for each source. The trial periods below the detection screens come from the blind search. Other alerts received retrospective provenance checks only. Their disjoint exposure lists are verified, but the full advance freeze and product histories are unavailable. The verifier stopped at Stage 0. Tier 3 in those rows carries no claim of novelty. The separate screen veto still excludes known associations.

Stage order is 0 provenance, 1 hygiene, 2 repeatability, 3 localization, 4 timing and noise, 5 multiband physics and 6 catalog novelty. WARN, UNDERPOWERED and UNAVAILABLE remain open. SKIPPED means untested. Follow the source links for exact reasons.

| Source | Version | 0 | 1 | 2 | 3 | 4 | 5 | 6 | Decision |
|---|---|---|---|---|---|---|---|---|---|
| WFI01-820 | 2026.2.1 | PASS | PASS | PASS | WARN | PASS | UNAVAILABLE | PASS | [TIER_3_EXPLORATORY](WFI01-820/gate_receipt.json) |
| WFI04-58529 | 2026.2.1 | PASS | WARN | UNDERPOWERED | WARN | WARN | UNAVAILABLE | PASS | [TIER_3_EXPLORATORY](WFI04-58529/gate_receipt.json) |
| WFI05-83636 | 2026.2.2 | WARN | SKIPPED | SKIPPED | SKIPPED | SKIPPED | SKIPPED | SKIPPED | [TIER_3_EXPLORATORY](WFI05-83636/gate_receipt.json) |
| WFI09-156699 | 2026.2.2 | WARN | SKIPPED | SKIPPED | SKIPPED | SKIPPED | SKIPPED | SKIPPED | [TIER_3_EXPLORATORY](WFI09-156699/gate_receipt.json) |
| WFI09-180283 | 2026.2.2 | PASS | WARN | WARN | WARN | WARN | UNAVAILABLE | PASS | [TIER_3_EXPLORATORY](WFI09-180283/gate_receipt.json) |
| WFI09-198770 | 2026.2.2 | WARN | SKIPPED | SKIPPED | SKIPPED | SKIPPED | SKIPPED | SKIPPED | [TIER_3_EXPLORATORY](WFI09-198770/gate_receipt.json) |
| WFI09-216152 | 2026.2.2 | WARN | SKIPPED | SKIPPED | SKIPPED | SKIPPED | SKIPPED | SKIPPED | [TIER_3_EXPLORATORY](WFI09-216152/gate_receipt.json) |
| WFI09-221094 | 2026.2.2 | WARN | SKIPPED | SKIPPED | SKIPPED | SKIPPED | SKIPPED | SKIPPED | [TIER_3_EXPLORATORY](WFI09-221094/gate_receipt.json) |
| WFI09-223189 | 2026.2.2 | WARN | SKIPPED | SKIPPED | SKIPPED | SKIPPED | SKIPPED | SKIPPED | [TIER_3_EXPLORATORY](WFI09-223189/gate_receipt.json) |
| WFI10-36928 | 2026.2.2 | WARN | SKIPPED | SKIPPED | SKIPPED | SKIPPED | SKIPPED | SKIPPED | [TIER_3_EXPLORATORY](WFI10-36928/gate_receipt.json) |
| wfi09-holdout-5440 | 2026.2.2 | WARN | SKIPPED | SKIPPED | SKIPPED | SKIPPED | SKIPPED | SKIPPED | [TIER_3_EXPLORATORY](wfi09-holdout-5440/gate_receipt.json) |

### Conditional aliases

All periods reaching the protocol disclosure threshold in any retained weighting scenario are shown. Weights and diagnostics are in the linked receipts. No unique period is inferred from the finder grid.

- WFI01-820 · 1.59982449, 1.59141584 h
- WFI04-58529 · 4.10066033, 4.08738576, 4.03127101, 3.97667615, 3.92720132 h
- WFI09-180283 · 1.68448131, 1.67513799, 1.66589776, 1.65675890 h

## Integrity and provenance

The decision links above open the original gate receipts. Use `shasum -a 256 --check SHA256SUMS` here to verify the report and receipts. The full local archive at `outputs/roman-time-domain-review/20261215T074300Z/` also contains the screen receipts, visit partitions, scripts and SQLite ledgers. Its original manifest has SHA-256 `d84736ac5c90a76d091ff1ec6670e1cdde9688e09bb7f1aa6d3b00d37842a49d`.
