# WFI09-184508

**Unverified · v2026.4** · Parked in SQLite. Stage 1 is UNAVAILABLE: full target-pixel persistence history is missing. Stage 2 is also UNAVAILABLE (no independent detector or epoch). Stage 3 WARN, Stage 4 PASS_SINGLE_EPOCH. Not a public catalog discovery. Candidate multiperiodic pulsator. Its subtype and LMC membership remain open.

| Measurement | Result |
| --- | --- |
| ICRS position | RA 80.2072814465°, Dec −69.2161415990° |
| F146 period | 2.641 and 2.310 hours in the combined fit |
| v2026.2.2 timing audit | 2.6241 h for the primary signal among the tested periods |
| Flux semi-amplitude | 0.98% and 0.89% in recentered native-scene photometry |
| Dataset Q color | F129 − F213 = −0.35 ± 0.43 AB mag |
| Catalog checks | Zero known variable matches within 2″ across 25 checks. Gaia DR3 counterpart at 0.023″. |

The second signal repeated at the predicted phase in 133 additional WFI09 visits interleaved with the original observations. A blind chronological split selected a different pair that failed to repeat. No separate epoch or detector covers the target.

The v2026.2.2 audit passed provenance and catalog checks. The detector history is incomplete, the limits on light from neighboring stars remain open, and the available colors do not establish a stellar class.

Replay the frozen catalog stages with `bash scripts/run_roman_lmc_184508_catalogs.sh query RUN`, then `assess` and `preflight`. Pass `QUERY_RUN` and `ASSESS_RUN` when those earlier stages used a different run ID. `preflight` exits 1 when the requested 12.6-day baseline is still absent.

## Files

- [Sealed v2026.2.2 verification receipt · run 20261213T230833Z](files/verification-gate-receipt.json)
- [F146 finder image and phase-folded light curves](files/card_WFI09_184508.png)
- [Source measurements and all eight Dataset Q band results](files/measurements.json)
- [F146 light curve from recentered WFI09 scene fits](files/light_curves.csv)
- [Manuscript](MANUSCRIPT.md)
- [Period and blend analysis](../PERIODS_AND_BLEND_CHECKS.md#periods-and-blend-checks)
- [Phase-transfer audit](../VALIDATION_AUDIT.md#phase-transfer-on-184508)
