# Sprint 4 · Long-window variability and held-out tests

This retrospective timing benchmark uses only local data. A repeat means a
second set of visits supported the specified signal test. Sky localization,
instrument checks, catalog novelty and verification tiers are separate. No
previous receipt or pipeline threshold changed.

## Results

| Cohort | Stars | Any trigger | Periodic repeat | Dip repeat | Variability alone | Any repeat |
| --- | ---: | ---: | ---: | ---: | ---: | ---: |
| Sealed OGLE panel, usable | 11 | 8 | 7 | 1 | 0 | 7 |
| Original quiet references | 4 | 0 | 0 | 0 | 0 | 0 |
| Matched quiet candidates | 300 | 5 | 1 | 0 | 0 | 1 |
| Other long series | 1,109 | 22 | 3 | 0 | 8 | 11 |
| Five older WFI09 hypotheses with long stamp sequences | 5 | 3 | 0 | 1 | 1 | 2 |

A dip and a periodic detection may overlap. Variability alone excludes both.
Only the 300 and 1,109 rows partition the 1,409-star long roster. Other
archives can reuse these objects. Never pool the groups for a global rate.

### Known variables

| Class | Correct periodic repeats | Interpretation |
| --- | ---: | --- |
| Delta Scuti | 4/5 | 01398, 01464, 08933 and 01348 recovered. 01336 missed. |
| Eclipsing binary | 3/4 | 47843, 47699 and 48058 at half the orbital period. 47620 missed. 31768 had no visits. |
| RR Lyrae | 0/2 | 11845 and 11285 missed. The 6 h search ceiling excludes the 11.25 h fundamental of 11285. |
| Overall | 7/11 | 63.6% within 10% of catalog P, also allowing P/2 or 2P for binaries. |

The dip repeat in this panel was DSCT-01464. No catalog binary cleared
the dedicated dip test. The periodic channel recognized their harmonics.
Sprint 3's 10/11 used all data for peak selection with no independent
confirmation. That statistic cannot stand in for held-out recovery.

### Control sensitivity

The locked 300 yielded 1/300 (0.33%) after confirmation. The one-sided 95%
binomial upper limit is 1.57%, above the 1% target. The same source was
the only repeat among all 571 eligible controls (7 initial triggers, 1/571
or 0.18%, upper limit 0.83%). This second analysis includes the original
300 and is exploratory. Both limits assume independent trials. Shared
observing conditions and uncertain control labels limit that interpretation.

WFI04-58529 passed the quiet screen then showed a 3.868 h peak, with
discovery and test S/N of 10.13 and 4.96. It is a [previously flagged
lead](roman-lmc-classes/FRESH_VISIT_FOLLOWUP.md) with a different 4.293 h
estimate and unresolved localization. It stays in the denominator and
alert count. Its astrophysical status remains open.

The controls sacrifice early visits for screening. Removing the same initial
1.75 h from the known panel leaves 3/11 periodic recoveries and 5/11 repeats
in any channel. Thus the available discovery window matters substantially.
Neither short quiet windows nor the eight local OGLE tables guarantee
nonvariability. The wider test does not certify a release gate.

### Follow-up targets

- WFI09 development 4732 had two 15-frame troughs separated by 9.173 h,
  with box scores 6.05 and 14.33. The periodic fit failed. Event spacing
  does not establish an orbital period. Check the difference stamps,
  nearby sources, and other stars at the same visits.
- WFI09 fresh 2986 repeated excess correlated scatter. Its discovery peak
  hit 6 h and failed confirmation. These two series correlate at r = 0.344
  across 394 shared visits. Check for shared systematics before classification.
- Development 1041, 7751 and 9235 had no repeats. The other nine rejected
  hypotheses lack comparable long sequences in the checked archives.
- Of the eight field repeats detected only by broad variability, six have
  OGLE RR Lyrae associations within 0.30 arcsec. WFI09-171961 and WFI01
  cadence 264 merit pixel review. The latter lies 2.09 arcsec from an OGLE
  variable. No novelty inference follows from a positional screen.
- The three periodic field repeats were WFI01-820, WFI09-180283 and
  WFI05-83636. Existing [pixel and catalog concerns](roman-lmc-classes/SPRINT_B.md)
  still apply. No new confirmed discoveries are claimed.

## Design and provenance

- Long roster from class-search batch 20261213T174013Z, at least 150
  usable measurements and 12 h span. The validation archive is
  20261213T205947Z/phase_a. Canonical time is in BJD TDB hours relative
  to JD 2461374.5. The separate stamp replay uses elapsed archived UTC
  hours within the late block, 438 scheduled visits per object. It tests
  repeatability on existing series, not observations unseen in prior work.
- Disjoint visit IDs, at least 30 minutes between discovery and test.
  Use the existing split at epochs separated by over 24 h, otherwise
  chronological 60/40 with a buffer. Never retune frequency on holdout.
  Production periodic S/N thresholds are 5 and 4.5, both trend improvements
  must exceed 10 in BIC. Separate epochs permit independent phase and
  require exact 30-minute sign-flip p < 0.01. The original dip scorer
  requires box merit at least 4.5 and a paired score of at least 5.
- New exploratory broad test requires robust scatter at least 1.5 times
  adjacent-frame noise (floor 0.001 in fractional flux). Clip the standardized
  10-minute medians at ±4 and compare adjacent products to 4,095 seeded
  permutations, requiring at least 10 adjacent bin pairs and positive
  correlation with p < 0.01 on each side. This tests time structure,
  including possible red noise, and cannot establish irregularity by itself.
  It has no dedicated labeled irregular-positive benchmark or survey-wide
  multiplicity calibration.
- Quiet selection uses the first 1.25 h with at least 20 samples, robust
  scatter at most 1.5 times the adjacent noise scale, no excursion over
  five scales and a first-to-second-half median shift statistic below 3.
  Exclude OGLE and panel neighbors within 5 arcsec and other long-series
  targets within 1 arcsec. Leave 30 minutes before discovery and require
  at least 50 remaining discovery and 40 test points. Match without replacement
  by log formal fractional uncertainty and log visit counts per arm.
  The median control/reference uncertainty ratio was 0.83. Detector
  composition differs, with 180 controls on WFI09 and 80 in WFI01 cadence.
- Reproduce with `bash scripts/run_roman_lmc_sprint4.sh`. The script runs
  offline on the pinned Roman image with 1.5 CPUs, 2 GiB memory including
  swap and one numerical thread. Run logs are in progress.sqlite3.
  Primary output is `outputs/roman-verification/20261218T102319Z-sprint4/`.
  See scores.csv, controls.csv, previous.csv, diagnostics.json, inputs.json,
  counts.csv and summary.json. The companion sensitivity batch is
  `20261218T102454Z-sprint4-sensitivity`. Its sensitivity.csv and
  micro_pairs.csv cover the expanded controls and the six archived stamp
  series. Each batch has SHA256SUMS. No downloads were made.
- Replays `20261218T102609Z-sprint4` and `20261218T102645Z-sprint4-sensitivity`
  reproduced both sets of scientific CSVs and the main diagnostics byte for byte.
  All four manifests, SQLite integrity checks and foreign-key checks passed.
