# WFI01-820 · Verification v2026.2.1 replay

Run `20261212T174900Z-policy` is the newest checksummed and schema-validated WFI01-820 archive found in the receipt audit. Its exact decision is `TIER_3_EXPLORATORY`. The published receipt is byte-identical to that archive's receipt. The 646-visit replay combines 242 discovery and 404 holdout visits (114 sealed independent and 290 additional late visits). Stage 1 passed the revised detector-history rule. Archived report (`outputs/roman-820-verification/20261212T174900Z-policy/REPORT.md`, not public) · [Published receipt](discoveries/variable-stars/wfi01-820/files/verification-gate-receipt.json) · [SHA-256 checksums](discoveries/variable-stars/wfi01-820/files/verification-SHA256SUMS)

The phased difference-image centroid offset is 0.02972784 native pixels (0.030 px rounded), with 2D p = 0.92557535. The retained aliases across the roughly 12.6-day gap are 1.599824486 hr and 1.591415843 hr. Their conditional GP alias weights are 76.827151% and 23.103147% in the primary fit and 59.814818% and 40.161863% after subpixel correction.

Stage 3 blocks Tier 1A. The saturated giant OGLE-LMC-LPV-45339 lacks a leakage bound supported by both empirical PSFs. The bounds for source 931 are 0.433201 pp and 0.432001 pp, both above the 0.410668 pp budget. Sources 833, 871, and 930 also lack clearance at both aliases. Stage 5 remains unavailable for classification because of single-exposure coverage in a key band and an incomplete joint phase and scene error budget. [Neighbor catalog context](ROMAN_LMC_SOURCE_820_CATALOGS.md)

## Read-only receipt audit

| Archive run | Protocol | SHA-256 archive / receipt entries | Schema | Stages 0–6 | Exact tier |
| --- | --- | ---: | --- | --- | --- |
| roman-six-replay-20261212 (`outputs/roman-verification-replay/roman-six-replay-20261212/820/receipt/gate_receipt.json`, not public) | v2026.1 | 136 / 3 passed | Pass | PASS / UNAVAILABLE / UNAVAILABLE / UNAVAILABLE / UNAVAILABLE / UNAVAILABLE / UNAVAILABLE | `TIER_3_EXPLORATORY` |
| 20261212T163500Z (`outputs/roman-verification-followup/20261212T163500Z/820/receipt/gate_receipt.json`, not public) | v2026.2 | 228 / 3 passed | Pass | PASS / UNAVAILABLE / PASS / WARN / WARN / UNAVAILABLE / PASS | `TIER_3_EXPLORATORY` |
| 20261212T170000Z (`outputs/roman-820-verification/20261212T170000Z/receipt/gate_receipt.json`, not public) | v2026.2 | 40 / 3 passed | Pass | PASS / UNAVAILABLE / PASS / WARN / PASS / UNAVAILABLE / PASS | `TIER_3_EXPLORATORY` |
| 20261212T174900Z-policy (`outputs/roman-820-verification/20261212T174900Z-policy/receipt/gate_receipt.json`, not public) | v2026.2.1 (schema v2026.2) | 63 / 3 passed | Pass | PASS / PASS / PASS / WARN / PASS / UNAVAILABLE / PASS | `TIER_3_EXPLORATORY` |

The v2026.1 validation used the repository schema from commit `689a634`. The v2026.2 and v2026.2.1 runs used their archived schemas. The staging directory `tmp/roman-verification/` contains transit copies and intermediate outputs. The unsealed policy staging attempt `20261212-wfi01-820-policy-r1` has a valid local manifest but fails the archived policy schema because it lacks `prior_persistence_hits`. The later policy archive passes.

To reproduce the policy replay from the archived native pixels, build the validator and use the `policy` option. The science image is reused. Both measurements and finalization run offline and write SQLite logs. The evidence archive (`outputs/roman-820-verification/20261212T174900Z-policy/`, not public) includes both ledgers, the schema-validated receipt and a SHA-256 manifest.

```bash
bash scripts/run_roman_verification.sh build
bash scripts/run_roman_820_verification.sh "$(date -u +%Y%m%dT%H%M%SZ)" policy
```

## Historical v2026.2 replay

The validated report, per-stage receipt, phase predictions, PSF insertions, detector-pixel history and SQLite ledgers are in `outputs/roman-820-verification/20261212T170000Z/`. Read `REPORT.md` for results and run `shasum -a 256 --check SHA256SUMS` from the archive directory. The science modules and schema used for this run are mirrored under the archive's `scripts/` and `docs/protocols/`.

### Reproduce from archived inputs

- Keep the WFI01 cadence products and manifest under `data/roman-lmc-cadence/`, the packaged time series under `docs/dataset/zenodo_wfi01_820_v1/`, and the WFI01 source catalogue under `tmp/roman-lmc-discovery/`.
- Mount `/Volumes/RomanSweep` with the independent and mode-repeat archives. Preserve the previous v2026.2 receipt inputs under `outputs/roman-verification-followup/20261212T163500Z/820/input/` and the existing visit clock and ephemeris evidence.
- Run with a fresh UTC ID. The runner reuses the science image at 1.5 CPUs, 2 GiB including swap and one numerical thread. It mounts inputs read-only, disables networking and logs the native cutout, measurement and validation stages in SQLite.

```bash
bash scripts/run_roman_verification.sh build
bash scripts/run_roman_820_verification.sh "$(date -u +%Y%m%dT%H%M%SZ)"
```

Both timing holdouts use disjoint visits within the same late observing block. The alias weights and phase intervals characterize the archived cadence. The saturated companion's supported wing insertions measure the sensitivity to an assumed 10% modulation. The validated receipt preserves the per-stage decision.

