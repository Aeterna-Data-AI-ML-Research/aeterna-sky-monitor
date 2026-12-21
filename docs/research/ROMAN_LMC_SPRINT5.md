# Sprint 5 · Native localization and RR Lyrae recovery

This is a retrospective scanner diagnostic. The same archived visits define
the discovery and confirmation arms as in [Sprint 4](ROMAN_LMC_SPRINT4.md).
Each target has disjoint visit IDs with at least a half-hour gap. Reusing
the same pixels to locate a signal does not provide a new timing detection.
No verification receipt, public classification or production threshold changed.

## Difference images

For each arm, form a high-minus-low image from the 12 highest and 12
lowest usable flux measurements. Use native science, ERR and DQ arrays,
the archived astrometry, a static scene and a fitted sky plane. Fit with
each of the two existing empirical PSFs and require both to support the
target in both arms. The existing fast pixel screen requires S/N ≥4, each
interleaved split ≥1, dipole displacement ≤0.450 px and no significant
rival (absolute contrast >75% of the source with |S/N| ≥3).

| Target | Discovery S/N | Held-out S/N | Held-out dipole (px) | Conclusion |
|---|---:|---:|---:|---|
| WFI09 development 4732 | 22.65 / 22.34 | 5.82 / 6.18 | 0.557 / 0.530 | Both confirmation offsets exceed the limit |
| WFI09 fresh 2986 | 19.23 / 19.61 | 17.55 / 17.84 | 0.125 / 0.124 | Both arms support the target with three neighbors modeled |
| WFI09 171961 | 14.48 / 10.69 | 14.08 / 10.53 | 0.067 / 0.165 | Both arms support the target in the archived single-source scene |
| WFI01 cadence 264 | 9.11 / 7.45 | 6.50 / 5.43 | 0.45149 / 0.19579 | PSF1 exceeds the limit. Unresolved |

Entries are PSF1 / PSF2. The archived 171961 scene has zero recorded
crowding. Its check cannot exclude an unmodeled blend. For 264 the model
included neighbor 254. The microstamp fits use per-visit field-star
registration, with neighbors 4680 and 4813 for 4732 and 3009, 2954 and 2945
for 2986. Bright-star packs use the frozen WCS. WFI01 uses registered
positions, ensemble factors and the archived support-corrected PSFs.

For 4732 also test the two frozen 15-frame troughs relative to four
measurements on each shoulder. Discovery S/N was 3.82 / 3.62, confirmation
0.68 / 0.59. Neither event passes. The 9.173 h spacing cannot establish
an eclipse period. The variability measured in the extrema test
does not validate those specific dips.

## Period experiment

The same stars, observing splits and holdout thresholds were used for all
three modes. The baseline checks every original peak and period decision
against Sprint 4 before archiving. Each alternative refits only the discovery
grid, retaining eight samples per frequency resolution element, the 0.45 h
minimum, residual noise correction and comparison against a linear trend.
The longer grid can shift other peaks slightly. No period is retuned using
confirmation data. The holdout test retains a fixed phase within an epoch,
and fits phase independently across epochs with a 30-minute block null.

| Search | Discovery maximum | Period matches | Confirmed matches | Timing passes | Quiet alerts |
|---|---|---:|---:|---:|---:|
| Baseline | min(6 h, span / 1.25) | 0/7 | 0/7 | 0/9 | 1/300 |
| Extended | min(16 h, span / 1.25) | 1/7 | 1/7 | 2/9 | 1/300 |
| Partial-cycle diagnostic | min(16 h, span / 0.75) | 2/7 | 0/7 | 2/9 | 1/300 |

The nine OGLE stars comprise the two prior validation targets and seven
additional unique positional matches in the long roster. RRLYR-11285
appears in both archives and is counted once using its validation series.
The original two-star panel alone remains 0/2. The other seven extend
the benchmark retrospectively. The two RRc stars 11717 and 11497 have local
identifications but lacked local reference periods in the checked tables.
They enter the timing denominator only. The 300 controls are the original
Sprint 4 roster. Its sole repeat remains WFI04-58529 in each mode.

- RRLYR-12360 repeated at 7.742 h. This is 8.14% below the cataloged
  8.428 h mode and passes the predefined 10% tolerance. The other catalog
  mode is 11.333 h. This is approximate recovery of one mode.
- RRLYR-11717 repeated at 8.430 h with held-out S/N 22.71. Catalog period
  agreement is unknown. The partial-cycle grid also recovered this object
  but shifted the 12360 peak just outside the tolerance.
- The more permissive discovery window placed 11285 and 12456 near their
  known periods, but neither survived the fixed holdout test. The 16 h cap
  alone left the actual maximum near 10 h for many 12.6 h discovery series.
  More cycles and an asymmetric pulsation template are worth testing on
  new validation data before adopting a production change.


No requested target passed the extended periodic screen. The discovery
peaks for 4732, 2986, 171961 and 264 were 5.060, 6.745, 6.324 and 3.824 h
respectively. These are failed trial values. Prioritize 2986 and 171961
for an independent variability audit without imposing a periodic model.

## Reproduction

Run `bash scripts/run_roman_lmc_sprint5.sh` to stage from the original
local archives or add `--reuse` to use the existing local staging archives.
Both paths check hashes and use the same pinned science image offline with
1.5 CPUs, 2 GiB memory including swap, one numerical thread and read-only
inputs. Staging and export stay under the workspace tmp directory.

The final batch is `outputs/roman-verification/20261218T104011Z-sprint5/`.
The 4,287 period rows represent three tests of 1,429 series, including
the five Sprint 4 microstamp retests. The catalog panel and the field
roster can overlap. See rr.csv for the deduplicated RR results, periods.csv
for per-series scores, groups.json for the selected visit IDs, and
localization.csv and localization.json for fit results and masks. The NPZ
files contain difference, variance and validity maps. SQLite integrity,
foreign keys and all 29 manifest entries passed. Peak process RSS was
278.34 MiB. SHA256SUMS digest
`2beadc0811c29e7ed061cf9b44cd4643feb3475d359e1dff125ea8b42492a4f0`.

The replay reproduced the localization CSV and JSON, group selection,
native input manifest, RR table and period summary byte for byte from
`20261218T103117Z-sprint5`, which preceded the additional five microstamp
period sweeps. The final analysis reads both RRd periods from the fixed
OGLE columns, at zero-based slices 37:46 and 103:112.
