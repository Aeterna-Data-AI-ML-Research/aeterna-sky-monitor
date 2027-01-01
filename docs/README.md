# Roman LMC project documentation

- [Report for external review](EXTERNAL_AUDITOR_REPORT_2027_01.md) explains the project, its design, results, controls and open findings to architects and auditors.

- [Discovery verification protocol](protocols/VERIFICATION_PROTOCOL.md) defines the eight stages and the required [gate receipt schema](protocols/gate_schema.json). GitHub Actions runs those sealed-input tests in [`.github/workflows/integrity.yml`](../.github/workflows/integrity.yml).

- [Discovery records](discoveries/README.md) has source-by-source evidence, graphics, and publication drafts.
- [Project guide](PROJECT_GUIDE.md) covers the Level 2 pilot, Docker setup, and analysis replay commands.
- [Active discovery plan](ROMAN_LMC_ACTIVE_DISCOVERY_PLAN.md) and [run report](ROMAN_LMC_ACTIVE_DISCOVERY_RUN.md) cover the commissioning search.
- [Discovery engine review](ROMAN_DISCOVERY_ARCHITECTURE_REVIEW.md) covers what is unique about the engine, why new MAST releases were missed, discovery methods for one-time images, papers to implement, and the integration plan.
- [First catalog searches](research/ROMAN_CATALOG_SEARCHES_2027_01.md) reports the long-series, few-visit and moving-object searches on programs 1098, 1400 and 1083.
- [Few-visit rules](protocols/FEW_VISIT_TRACK.md) and [moving-object rules](protocols/MOVING_OBJECT_TRACK.md) define the grades for data that the main protocol cannot judge.
- [Archive watcher](ARCHIVE_WATCH.md) explains the whole-archive check, frozen exposure lists and the catalog download.
- [Bulge first-day plan](BULGE_FIRST_DAY_PLAN.md) prepares for program 1420 in February 2027.
- [Dataset M detector sweep](ROMAN_LMC_17DET_SWEEP.md) records the sealed visit split, frozen scorer audit, and WFI10 pilot commands.
- [Source 212287 WFI08 follow-up](ROMAN_WFI08_PHASE_TRANSFER.md) measures masked-core bias, calibrates PSF wings on nearby stars, and reports fixed-period injection recovery.
- [Project audit](PROJECT_AUDIT_REPORT.md) covers the photometry benchmarks, validation, and transit sensitivity.
- [Dashboard guide](DASHBOARD.md) covers the static Pages preview and the [graphic local research web server](../README.md#run-the-local-research-dashboard) at `http://127.0.0.1:8080`.
- [Check MAST for new LMC listings](../README.md#check-mast-for-new-lmc-listings) with `bash scripts/check_mast_lmc_releases.sh` (catalog/TAP only; no ASDF download).
- [Agent handoff](AGENT_HANDOFF.md) records run constraints, data prerequisites, and known results.
