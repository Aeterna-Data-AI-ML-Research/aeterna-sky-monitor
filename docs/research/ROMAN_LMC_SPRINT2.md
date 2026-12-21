# Sprint 2 · WFI09 fixed-period follow-up

Batch `20261218T095308Z-sprint2` tests the six Tier 3 entries in
`20261218T092605Z-sprint1` using policy 2026.2.3. All six failed the fixed-period
repeatability test. This rejects these specific proposed waveforms. Irregular
variability, a different period, and changes in phase or amplitude remain possible.

## Evidence and split

The earlier 60/40 splits had fewer than seven independent half-hour blocks.
The discovery search had already seen the full original light curves, so the
follow-up treats all 120 original visits (48 in the fresh patch) as discovery.
The original split diagnostics are retained under `original` in each
`measurements.json`. The primary test freezes each original search period,
fits phase and amplitude only on discovery data, and excludes all discovery
visit IDs from the comparison series. Follow-up data can be interleaved in time
and had been available for earlier analyses. The test is retrospective.

- Development 4732 and fresh 2986 use archived differential microstamp
  photometry from 438 visits, with 399 and 415 usable points respectively.
- Holdout 4447 and 4796 use the archived independent aperture curves.
- Holdout 631 uses a fixed three-pixel aperture on the 45-frame archive,
  restricted to WFI09 late-epoch visits with midpoint clock support.
  Reject flagged central pixels, require 90% aperture support and at least
  50 usable sky pixels in the 6–10 pixel annulus. Twenty disjoint visits
  remain. This aperture has no independent blend or gain calibration.
- Fresh 8649 uses the 23-visit target-plus-neighbor scene fit. A poor
  scene fit limits interpretation of the large scatter.

The one-sided signed block test uses 30-minute blocks, a single frozen mode
per source, 16,384 draws for more than 14 blocks, seed 20261212 and
strict p < 0.01. No passes occurred even before any further correction across
objects. Trial p-values are conditional on the timing and extraction model.
The chronological subset, raw aperture, and follow-up photometry can differ in
response. A low test score does not establish an instrumental cause.

Midpoints use the archived UTC midpoints and target-specific projection of
Roman ICRS/BCRS state vectors, checked against the header hashes. The
predecessor census is limited to the available native scenes. Neither full
history sensitivity nor full pointing checks were established. The formal
receipts stop at Stage 2. Supplemental GP profiles, spatial fits, photometric
quality and local cone checks are diagnostics only. None establishes novelty.

## Local reproduction

Run from the workspace root. Preparation streams the 45 existing full frames
one at a time into the pinned Docker image. Replay writes a fresh archive
and registers new run IDs in SQLite. Both commands run without network access.

```bash
bash scripts/run_roman_lmc_sprint2.sh prepare
bash scripts/run_roman_lmc_sprint2.sh replay
```

The original six-source extract SHA-256 was
`635cb4cf04ede141d7e08e482410dd11e134345829988d9d73ded4acb7a0ed6f`.
The sealed report is under `outputs/roman-verification/20261218T095308Z-sprint2/report.md`.
Its batch SHA256SUMS digest is
`c2c6be3d75e68551511b19d83d179e4b3345072c80803433a64ee7202b9bf710`.
