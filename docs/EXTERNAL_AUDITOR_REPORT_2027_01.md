# Aeterna Sky Monitor: report for external review

| | |
| --- | --- |
| **Date** | 1 January 2027 |
| **Version reviewed** | `main` at commit `941014d`. Findings 5, 6, 8 and 11 were fixed after that version, in the same change that adds this report. |
| **Repository** | <https://github.com/Aeterna-Data-AI-ML-Research/aeterna-sky-monitor> (public, Apache 2.0) |
| **Readers** | Software architects and auditors. No astronomy background is assumed; terms are explained in [section 9](#9-terms). |
| **Written by** | The AI assistant (Claude Opus 5.6) that also wrote the January 2027 changes |

**This is not an independent audit.** It describes the project from the inside and lists the weaknesses we know of, so that an outside reviewer can start from facts and test them. Every number comes from the repository, a saved result or a check run on 1 January 2027.

## 1. Summary

**What it is.** A research tool that searches public images from NASA's Nancy Grace Roman Space Telescope for things that change or move, and keeps the evidence for and against each find. The maintainer runs it on one computer.

**What it has found.** No confirmed discovery. The strongest results are:

- One uncatalogued variable star, WFI09-2986, graded "Tier 2, verified" by the project's own rules. That grade needs an outside opinion ([finding 1](#finding-1)).
- Three moving objects that match no known asteroid. They pass the image check, but have been seen on one night only.
- Four stars in a new field whose brightness changes also appear in the images. They are exploratory.

**What works.** The tests pass on a fresh copy from GitHub. All seven January searches and image checks were repeated from the committed code and gave identical result files ([section 6](#6-how-to-check-this-yourself)).

**What needs attention first:**

1. The Tier 2 grade followed a change of the rules, made on the same day and after the star's data had been studied.
2. No review by a person outside the project is on record, for the code or the results.
3. The evidence behind the results is on one external disk. It is not in the repository, so an outsider cannot fully check it today.

## 2. What the project is about

Roman's images become public within hours of processing, in the MAST archive, as ASDF files. The project asks three questions of them:

- Does this star's brightness change?
- Does anything move across this field?
- If so, is the cause the star or object itself, a neighbour, or the camera?

The third question takes most of the work. Camera faults often look like discoveries.

**Scope.** The project is meant as a general search engine for Roman data, with MAST as its first source. It began with one field, the Large Magellanic Cloud (LMC), and most of the code was written for it. The January changes opened it to any public field.

**What it does not claim.** It has found no new planet, and no star in the top tier, "confirmed". It gives moving objects no official names; only the Minor Planet Center can. It contains no machine-learning libraries, and a project rule keeps machine learning paused.

**Size.** 268 Python modules in `src/` (about 73,000 lines), 112 files in `scripts/`, 272 test functions, 142 documents and 132 commits.

## 3. Design, for the architect

### 3.1 How data flows

```text
MAST archive
   │  catalog queries only, no images
Watcher ............. what is new, and which sky was photographed repeatedly
   │
Frozen list ......... exact exposures, with a checksum, saved in Git
   │
Fetcher ............. official source catalogs (about 3 to 4 MB each)
   │                                            network is off from here on
Searches ............ long series │ few visits │ moving objects │ LMC light curves
   │
Image check ......... small cutouts for chosen candidates only
   │
Known-object check .. star catalogs, asteroid databases
   │
Grades and receipts . the main protocol, or one of two newer rule sets
   │
Dashboard ........... starts scans and shows results, on this computer only
```

Fetching cutouts and looking up known objects also need the network. They run as separate steps, so the analysis itself never has access to it.

### 3.2 Main parts

| Part | Where | Role |
| --- | --- | --- |
| Archive watcher | [watch_mast_archive.py](../scripts/watch_mast_archive.py), [guide](ARCHIVE_WATCH.md) | Maps repeated sky in every program. The last run covered 55 programs and 410,274 files, and found 26 densely covered regions, 95 with a few visits and 144 seen once. |
| Fetcher | [fetch_roman_products.py](../scripts/fetch_roman_products.py) | Downloads the catalogs of a frozen list and records a checksum for each |
| Brightness searches | [roman_catalog_ranking.py](../src/roman_catalog_ranking.py), [roman_few_visit.py](../src/roman_few_visit.py) | Long series, and fields seen only a few times |
| Moving objects | [roman_movers.py](../src/roman_movers.py), [roman_mover_check.py](../src/roman_mover_check.py), [match_known_asteroids.py](../scripts/match_known_asteroids.py) | Links detections into tracks, tests them on unread data, compares them with known asteroids |
| Image checks | [roman_stamps.py](../src/roman_stamps.py), [roman_mover_stamps.py](../src/roman_mover_stamps.py) | Confirm in the images what the catalogs suggest |
| LMC pipeline | `src/roman_lmc_*.py` and related modules | The original search: measures light on detector pixels |
| Verification | [roman_verification.py](../src/roman_verification.py), [protocol](protocols/VERIFICATION_PROTOCOL.md), [schema](protocols/gate_schema.json) | Eight stages. Writes one JSON receipt per candidate and run. |
| Newer rule sets | [few visits](protocols/FEW_VISIT_TRACK.md), [moving objects](protocols/MOVING_OBJECT_TRACK.md) | Grades for data that the main protocol cannot judge |
| Dashboard | [web/discovery-browser](../web/discovery-browser/README.md) | Local web app. Starts only scripts on a fixed list, with checked settings. |
| Public site | `site/` | Static pages on GitHub. Pushes to `main` that touch them publish automatically. |

### 3.3 Main design choices

| Choice | Benefit | Cost |
| --- | --- | --- |
| Read official catalogs first, images only for candidates | The first search of program 1098 took 1.1 GB of catalogs and 2.2 GB of cutouts, instead of an estimated 20 to 54 GB | Cannot find what the official catalogs miss |
| Analysis runs in a container without network, at 1.5 processors and 2 GB | Predictable, and safe for a shared computer | Large fields need more planning. The biggest January search used 684 MB and 3.5 minutes. |
| Keep the old LMC code unchanged and build the general path beside it | Old results stay reproducible in principle | 211 of the 268 modules mention the LMC. There is duplication, and a newcomer faces a large code base. |
| Separate rules and grades for each kind of data | No forced fit | Three grading systems to understand |
| Keep results as files and SQLite, outside Git | Simple, no server | No shared candidate store, no off-site copy |

### 3.4 Questions for the architect

1. Is it right to leave the older LMC code as it is, or should it move to a separate archive package?
2. Each run keeps its own files. When does the project need one shared candidate store?
3. The Galactic Bulge survey is expected to start on 12 February 2027 and is far more crowded. Is the 2 GB limit still realistic there?
4. What is the simplest way to publish the container image and the sealed results, so that outsiders can repeat a run?

## 4. What it can do, and how well

"Recovery" is the share of planted test signals that the search finds again. Most signals were planted in measured brightness data, not in images, so real recovery is likely lower.

| Capability | Measured result | State |
| --- | --- | --- |
| Periodic variables, LMC | 46 of 50 planted signals recovered | Working |
| Eclipsing stars, LMC | 33 of 50 recovered | Working, moderate |
| General variability ranking, LMC | 13 of 15 known variables in the top 1%. The method was chosen using the same 15 stars. | Exploratory |
| Long series in any field | 18% of changes of 0.5–1%, 34% at 1–2%, 54% at 2–5%, 84% above 5% | Exploratory |
| Fields seen a few times | 0.4% below 1%, 3% at 1–2%, 10% at 2–4%, 18% at 4–8%, 39% above 8% | Exploratory, weak |
| Moving objects | 198 of 199 planted objects linked. Both known asteroids on the detector were found without being told. | Exploratory |
| Planet transits, Roman | Fails its release tests. One prospective test recovered 25% of 1% dips and raised alerts on 7 of 21 unaltered stars. | **Not ready** |
| Planet transits, TESS | 267 of 300 recovered, and the false-alert limit was met. The later 1,000-star search found no new planet. | Working as a control |
| Strange static objects, gravitational lenses, machine learning | — | Not built |

Sources: [Sprint B](research/roman-lmc-classes/SPRINT_B.md), [ranking](research/roman-lmc-classes/VARIABILITY_RANKING.md), [January searches](research/ROMAN_CATALOG_SEARCHES_2027_01.md), [WFI06 test](ROMAN_LMC_PRECISION_HOLDOUT.md), [TESS test](TESS_DISPOSITION.md), [TESS search](TESS_CANDIDATE_SEARCH_1000.md).

## 5. What changed, and where things stand

### 5.1 Changes from 22 December 2026 to 1 January 2027

From `48b31ed` to `941014d`: 24 commits, 72 files, 12,782 lines added and 169 removed.

| Change | Why |
| --- | --- |
| Whole-archive watcher | The old checker looked only at the LMC. It missed a 48-hour series that was public for 12 days. |
| General fetcher and frozen exposure lists | The old fetch path was tied to one program and one filter |
| Searches for long series, few visits and moving objects | To use data from any field |
| Two new rule sets with their own grades | The main protocol needs a period and many visits |
| Image checks for stars and moving objects | Catalogs alone produce false finds |
| Variability ranking and star checks for the LMC | The strict search passed none of 15 known variables |
| Dashboard starts all scans, with settings | It could start only one before |
| Tests for the new code, run on GitHub at every code change | The suite now has 80 science tests and 174 web and protocol tests |

An AI review agent, separate from the one that wrote the code, checked the new searches on 1 January. It found real faults, including one star counted as two in 416 cases and a recovery figure that was too good. They were fixed and the searches repeated. A further fault, a flickering pixel that passed as a star, was found by looking at the images. All are listed in [section 5 of the results](research/ROMAN_CATALOG_SEARCHES_2027_01.md#5-what-the-review-corrected).

### 5.2 Results in new fields

All of these are exploratory. None has a tier in the main protocol.

| Search | Result |
| --- | --- |
| Program 1098, 48-hour series, 3,707 sources | 12 stars on the review list, against 0.64 expected by chance. In the images: 4 changes sit on their star, 1 is too weak to place, 6 are rejected, 1 could not be checked. |
| Program 1400, deep field, 2,472 sources | Nothing found. The search was nearly blind here: of the largest planted changes, 1 in 44 was recovered. |
| Program 1083, moving objects | 6 tracks. 5 were seen again in data the search had not read, and 1 failed that test. 2 of the 5 are known asteroids. The other 3 match nothing known and pass the image check. |

The three unmatched objects are not discoveries. That takes a second night, and every public Roman image within 3° of them comes from the same 14 hours. They may also be known to the team that took the images.

### 5.3 Candidates in the LMC

| Star | Grade | Main open point |
| --- | --- | --- |
| [WFI09-2986](discoveries/variable-stars/wfi09-2986/README.md) | Tier 2, rules v2026.4 | One observing season. Period 4.20 hours, or possibly 8.40. See [finding 1](#finding-1). |
| [WFI01-820](discoveries/variable-stars/wfi01-820/README.md) | Tier 3, rules v2026.2.1 | Light from a very bright neighbour is not ruled out |
| [WFI09-180283](discoveries/variable-stars/wfi09-180283/README.md) | Unverified | Detector history is incomplete |
| [WFI09-184508](discoveries/variable-stars/wfi09-184508/README.md) | Unverified | Detector history is incomplete, and there is no second detector or date |
| [WFI09-212287](discoveries/variable-stars/wfi09-212287/README.md) | No tier on its page | Type, distance and timing across detectors are open |
| [LMC-1272](discoveries/variable-stars/lmc-1272/README.md) | No tier on its page | No period yet |

One further candidate, B1-81101, was [rejected](../site/notes/b1-81101/gate_receipt.json) because a comparison star showed the same signal.

## 6. How to check this yourself

### 6.1 With only the public repository

These steps need `git`, `uv` and an internet connection. They were run on a fresh copy of `941014d` on 1 January 2027, and all passed.

```sh
git clone https://github.com/Aeterna-Data-AI-ML-Research/aeterna-sky-monitor.git
cd aeterna-sky-monitor
git checkout 941014d
```

Science tests (80, about 30 seconds):

```sh
PYTHONPATH=src uv run --isolated --no-project --python 3.12 --with-requirements requirements.txt --with jsonschema==4.25.1 python -m unittest tests.test_science_gates tests.test_roman_bjd_tdb tests.test_variability_ranking tests.test_star_checks tests.test_catalog_search tests.test_roman_movers tests.test_roman_stamps tests.test_roman_mover_stamps
```

Protocol, integrity and dashboard tests (174, one skipped, about 20 seconds):

```sh
PYTHONPATH=src:web/discovery-browser uv run --isolated --no-project --python 3.12 --with-requirements docs/protocols/requirements.txt --with-requirements web/discovery-browser/requirements.txt --with httpx==0.28.1 python -m unittest tests.test_open_leads_screen tests.test_roman_verification tests.test_roman_bjd_tdb tests.test_integrity tests.test_discovery_browser tests.test_check_mast_lmc_releases tests.test_watch_mast_archive tests.test_fetch_roman_products tests.test_match_known_asteroids
```

Checksums of a published record:

```sh
(cd docs/discoveries/variable-stars/wfi09-2986/files && shasum -a 256 -c SHA256SUMS)
```

In this version the last command covers only 6 of the 12 files in that folder. In the version that contains this report it covers all 12 ([finding 6](#finding-6)), and the second test group has 179 tests.

### 6.2 With the archives and the container image

These are not public. Ask the maintainer for the `outputs/` folders and the image. The commands are in [section 7 of the results](research/ROMAN_CATALOG_SEARCHES_2027_01.md#7-reproduce).

Six of the seven January runs started before their code was committed. To close that gap, all seven were repeated on 1 January with the code of `941014d`. The result tables and light curves or cutouts were the same, byte for byte:

| Result | Reported run | Repeat |
| --- | --- | --- |
| Ranking and few-visit test, program 1098 | `20270101T102518Z` | `20270101T141004Z` |
| Deep field, program 1400 | `20270101T102451Z` | `20270101T140943Z` |
| Moving objects, program 1083 | `20270101T102913Z` | `20270101T140738Z` |
| Prediction test, program 1083 | `20270101T103050Z` | `20270101T140905Z` |
| Image check, first ten stars | `20270101T103645Z` | `20270101T141242Z` |
| Image check, two added stars | `20270101T103706Z` | `20270101T141323Z` |
| Image check, moving objects | `20270101T110306Z` | `20270101T140733Z` |

The repeats used the catalogs and cutouts already on disk. They show that the code gives these results from this data, not that the data or the method is right. The lookup of known asteroids was not repeated.

### 6.3 Where to look for each claim

| Claim | Evidence | Public? |
| --- | --- | --- |
| Rules existed before the search | Commits `e44f401` to `54f05a9` (few visits), `243683a` (moving objects), `dc04147` (the six tracks) | Yes, with the limits in [finding 4](#finding-4) |
| Each run used the stated data, rules and image | `summary.json` or `few_visit_receipt.json` in each result folder | No |
| How WFI09-2986 was graded | [Old receipt](discoveries/variable-stars/wfi09-2986/files/gate_receipt.json), [new receipt](discoveries/variable-stars/wfi09-2986/files/v2026.4-gate-receipt.json), commits `cd52df0` and `6c903cc` | Yes |
| GitHub checks | [Workflow runs](https://github.com/Aeterna-Data-AI-ML-Research/aeterna-sky-monitor/actions/workflows/integrity.yml) | Yes |

## 7. Findings, for the auditor

### 7.1 Controls that are in place

| Control | How it works | Limit |
| --- | --- | --- |
| Data integrity | Downloads are compared with the archive's checksum when one is supplied. Result folders carry checksums. The nine folders behind the January report were re-verified for this one. | Finding 9 |
| Rules before results | Thresholds, lists and predictions are committed before the data is read | Finding 4 |
| Isolation | Analysis containers have no network, read-only inputs, no extra privileges, and fixed processor and memory limits | The January searches follow this. Older scripts were not rechecked one by one. |
| Fixed environment | The image is named by digest and the Python packages by version. The package versions in the image match `requirements.txt`. | Finding 3 |
| Honest failures | Failed gates, null results and rejected candidates stay in the documents | — |
| Automatic checks | GitHub runs lint and three test groups when code changes | Finding 10 |
| Dashboard safety | Listens on this computer only. Starts only listed scripts, never through a shell. Blocks ordinary cross-site requests, and requests for other host names. | No login, by design |

### 7.2 Findings

Ratings are the author's own. An auditor may rate them differently. Seven findings are open. Four are fixed, and no outsider has reviewed the fixes.

| # | Finding | Rating | State |
| ---: | --- | --- | --- |
| [1](#finding-1) | The Tier 2 grade followed a rule change, not new data | **High** | Open |
| [2](#finding-2) | No independent human review | **High** | Open |
| [3](#finding-3) | Evidence and images exist in one place only | **High** | Open |
| [4](#finding-4) | Outsiders cannot prove that rules came before results | Medium | Open |
| [5](#finding-5) | New runs do not record which code produced them | Medium | Fixed |
| [6](#finding-6) | The checksum list of WFI09-2986 misses its key files | Medium | Fixed |
| [7](#finding-7) | Sensitivity is low in some searches | Medium | Open |
| [8](#finding-8) | The dashboard accepts requests addressed to any host name | Low | Fixed |
| [9](#finding-9) | Some older code checks less than it should | Low | Open |
| [10](#finding-10) | GitHub's safety features are mostly off | Low | Open |
| [11](#finding-11) | Some documents contradict each other | Low | Fixed |

#### Finding 1

**The Tier 2 grade followed a rule change, not new data.** This is the order of events on 19 December 2026 (UTC):

| Time | Event |
| --- | --- |
| 09:21, 09:27, 10:09 | Three receipts under rules v2026.2.3. All say Tier 3, "exploratory". |
| 10:28 | The star is graded under new rules, v2026.4: Tier 2, "verified" |
| 10:32 | The new rules are committed (`cd52df0`) |
| 13:03, 13:11 | Two more runs under v2026.4 give Tier 2 again |
| 13:15 | The rules for three stages are changed once more, in the same commit that publishes the Tier 2 result (`6c903cc`) |

*Against the grade:* the new rules were written after the star had been studied, and no new observation came between the last Tier 3 and the first Tier 2. They added a passing grade for data from one observing season. The protocol itself says that a revision "applies prospectively".

*For the grade:* separating "is it real?" from "what type is it?" is reasonable. Two tests of whether the signal repeats were fixed in advance. The star passed the first clearly (adjusted p = 0.0001), though on images from the same season. The second used other dates. On all six of them the brightness moved in the predicted direction, but the rule asks for seven dates, so it could not decide.

The old receipts were kept unchanged, and the star's page names the rules version. The public site shows the star as Tier 2.

*Suggested:* an outside reviewer decides whether the grade stands. Until then, show it as "Tier 2 under rules revised after the data was seen". A new observation in 2027 would settle it.

#### Finding 2

**No independent human review.** GitHub shows three merged pull requests and no review on any of them. Later work was merged directly. `main` is not protected. At least 30 of the 132 commits name an AI tool as author or co-author, and the January review was done by another AI agent. The rules require human approval before a public release, but the repository keeps no record of such approvals.

*Suggested:* protect `main`, require one human review, and log each approval.

#### Finding 3

**Evidence and images exist in one place only.** The sealed results (4.1 GB) and the data (41 GB) are on one external USB disk. The repository mentions no backup. The container image was built locally and is in no registry, so nobody else can download it. Sixteen of the 85 shell scripts need a container image that is no longer on the project's computer and offer no way to choose another, so those older studies cannot be repeated as written.

*Suggested:* copy `outputs/` to a second place, publish the image, and deposit the sealed results behind each published claim.

#### Finding 4

**Outsiders cannot prove that rules came before results.** The times in Git come from the project's own computer, and none of the commits that fix rules is signed. On 1 January the rules and the first results reached GitHub together, at 10:19 UTC. The strongest case is the moving-object prediction: the tracks were committed at 10:06:37, and the oldest file of the test data dates from 10:06:51, but both clocks are local. The weakest is the image check of moving objects. Its limits were written before the run, and the run recorded their checksum, but they were committed almost three hours after it.

*Suggested:* push every rule file to GitHub, or use a timestamp service, before the data is read.

#### Finding 5

**New runs did not record which code produced them. Fixed.** They recorded checksums of the exposure list and the rules, and the image digest, but not the version of the code. Six of the seven final January runs started before their code was committed. The repeat in [section 6.2](#62-with-the-archives-and-the-container-image) closes this for the January results.

*Fix:* the catalog searches, the image checks, the LMC ranking and the LMC star checks now save the commit and a checksum of every project file they loaded. They refuse to run when the code, rules or lists differ from the last commit. A trial run is still possible with a switch, and its result then says that the code was not committed. All seven January results, the LMC ranking and the LMC star checks were run again with this change. The result tables, light curves and cutouts are identical to the reported ones.

*Limit:* the archive watcher, the asteroid lookup and the older LMC scripts do not do this yet. And a commit that exists only on the maintainer's computer proves nothing to an outsider until it is pushed ([finding 4](#finding-4)).

#### Finding 6

**The checksum list of WFI09-2986 missed its key files. Fixed.** It covered 6 of the 12 files. The three receipts that support Tier 2, and their summaries, were missing, although the protocol asks for every delivered file to be listed.

*Fix:* the list now covers all 12 files. Before they were added, the three receipts were compared with the sealed archives and are identical. So are the summaries of the regrade and of Sprint 17. The Sprint 16 summary is the full report of the same run. One file was also missing from the list of WFI09-180283 and was added. A new test fails on GitHub when one of these two folders has an unlisted or changed file.

*Limit:* a checksum added later shows that a file has not changed since then. It does not show when the file was made. The other four candidate folders have no such list, or one in another form, and the test does not cover them.

#### Finding 7

**Sensitivity is low in some searches.** An empty result often says little. This holds most for fields seen a few times and for planet transits in Roman data ([section 4](#4-what-it-can-do-and-how-well)). Each January search also covers only a small patch of sky: one detector of 18, or one position.

*Suggested:* always publish recovery figures beside an empty result, as the January report does.

#### Finding 8

**The dashboard accepted requests addressed to any host name. Fixed.** It has no login, which is normal for a tool on one's own computer. But a hostile website could have used a known trick (DNS rebinding) to reach it while it ran in the background, and then read results, or started or stopped the listed scans. It could not run other commands. A test confirmed that the server answered requests for a foreign host name. No attack was tried.

*Fix:* the server now answers only to `127.0.0.1` and `localhost`. It refuses every other name before the request reaches the dashboard's own code. A new test covers pages, data and the start of a scan.

#### Finding 9

**Some older code checks less than it should.** If the archive supplies only an MD5 checksum, two older download paths accept the file without comparing it. And 51 source files check their data with `assert`, which Python skips when started with `-O`.

*Suggested:* compare the MD5, and replace `assert` where it guards a result.

#### Finding 10

**GitHub's safety features are mostly off.** Secret scanning and automatic security updates are disabled. Build steps are named by version tag, which can move, and not by commit. GitHub does not run the science container. Between 17 and 20 December the integrity checks failed on all 20 runs on `main`, also while the Tier 2 result was published. The main cause was tests that needed a container image present only on the maintainer's computer. All five runs since 21 December passed.

*Suggested:* turn on both features, name build steps by commit, and block merging when checks fail.

#### Finding 11

**Some documents contradicted each other. Fixed.**

- The README spoke of five candidates and the discoveries index listed four. Both now list all six. The dashboard guide also named five, and called them verified.
- The architecture review said that images were read for ten candidates (1.8 GB). It now gives twelve stars and 2.2 GB, as the results report does.
- Eleven links pointed into `outputs/`, which is not public. They are now plain paths marked "not public".
- The watcher guide linked to a section that had been renumbered.

## 8. Current status and open decisions

| Area | Status on 1 January 2027 |
| --- | --- |
| Code | The January work is merged to `main`, and its tests and GitHub checks pass. The fixes for findings 5, 6, 8 and 11 came afterwards. They pass the tests on the maintainer's computer. |
| Discoveries | None confirmed |
| Next data | A third series of program 1098 began on 31 December. The Bulge survey is expected on 12 February. |
| Published | The [public site](https://aeterna-data-ai-ml-research.github.io/aeterna-sky-monitor/site/) and the repository. No DOI or journal submission is recorded. |

**Waiting for the owner:**

1. Run the watcher every day, and subscribe to the archive's e-mail alerts?
2. Lift the pause on machine learning?
3. How should WFI09-2986 be shown until an outsider has reviewed it?

**Planned next, in order:** look for a second night of the three moving objects, follow the third 1098 series, search the remaining long series, and repeat the deep-field search when more visits exist. The full plan is in the [architecture review](ROMAN_DISCOVERY_ARCHITECTURE_REVIEW.md#7-next-steps).

## 9. Terms

| Term | Meaning |
| --- | --- |
| ASDF | The file format of Roman images |
| Catalog | A list of the sources in an image, made by the telescope's own processing |
| Detector | One of the 18 camera chips. WFI09 is number 9. |
| Exposure, visit | One photo; a short group of photos taken together |
| Few-visit field | Sky that was photographed only a handful of times |
| Frozen | Written down and committed before the data is read |
| LMC | Large Magellanic Cloud, a nearby galaxy and the project's first field |
| MAST | NASA's public archive for space telescope data |
| Program | A numbered observing project, such as 1098 |
| Receipt | A JSON file that records each check of one candidate and its result |
| Sigma | How far a signal stands above the noise. 5 is strong, below 3 is weak. |
| Tier 1 to 4 | The project's own grades: confirmed, verified in one season, exploratory, rejected. "Unverified" means too little data. |
