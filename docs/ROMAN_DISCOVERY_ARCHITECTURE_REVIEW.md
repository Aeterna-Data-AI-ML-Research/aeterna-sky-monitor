# Discovery engine review: uniqueness, missed releases, and discovery from one-time images

**Date:** 1 January 2027 · **Status:** reviewed, and most of the plan has been carried out. [Section 7](#7-next-steps) shows the state of each step, and the results are in [First searches of official catalogs](research/ROMAN_CATALOG_SEARCHES_2027_01.md). Sections 1 to 6 describe the situation before that work, with corrections marked. The draft was checked by an independent astronomy and ML review and a reference check ([Section 10](#10-review-record)).

**Scope used in this review:** the project is a general engine for making new discoveries in Roman ASDF data, with MAST as its first source. The Large Magellanic Cloud (LMC) was the first campaign, and the LMC-only parts of the code are treated here as design gaps.

## Contents

1. [Summary](#1-summary)
2. [What is unique about this engine](#2-what-is-unique-about-this-engine)
3. [Why the new releases were missed](#3-why-the-new-releases-were-missed)
4. [Discovery from one-time and few-visit images](#4-discovery-from-one-time-and-few-visit-images)
5. [Papers and theories worth implementing](#5-papers-and-theories-worth-implementing)
6. [Integration work and the revised trial plan](#6-integration-work-and-the-revised-trial-plan)
7. [Next steps](#7-next-steps)
8. [What was not confirmed](#8-what-was-not-confirmed)
9. [Sources](#9-sources)
10. [Review record](#10-review-record)

## 1. Summary

- **Uniqueness.** The maths is standard. The edge is that the engine is early, independent, cheap to run and strict about evidence, and that it can work on data no funded time-domain team is assigned to. That edge narrows during 2027 as official alert and survey teams start delivering, so the project should move toward overlooked datasets, cross-archive comparisons and searches for unknown kinds of objects.
- **Missed releases.** The release checker asks one question: is there anything new in the LMC? Program 1098 was public for 12 days and passed three checks unnoticed. The deeper cause is that new data was judged by place and filter, when the useful test is whether the same sky was imaged repeatedly.
- **The archive holds more repeats than we knew.** One grouped catalog query found 199 repeated spots in 28 programs. They include two 17-hour runs on M13 with over 700 exposures each, of which the project has used 52. The finished watcher sorts the archive into 26 dense, 94 few-visit and 143 one-pass regions.
- **A correction.** I said earlier that the wide-survey field (program 1400) was mostly photographed once. That was wrong. Each point in its deep field has about 31 exposures in five filters over five days, grouped into about 12 separate epochs. I had compared pointing centres, which misses overlapping, shifted exposures.
- **One-time images can still yield discoveries.** Section 4 gives eleven methods. The cheapest ones need only the official per-exposure source catalogs, which are 4 to 49 MB each, against 213 MB for an image.
- **The biggest risk.** The top-ranked methods rest on official catalog photometry that nobody had tested for this use, and the current verification protocol cannot grade their candidates. *Since tested: the catalogs are steady to 0.3–0.7% between magnitudes 19 and 22, and two new tracks now exist.*
- **Integration.** The largest piece of shared work is a fetch and search path that is not tied to the LMC. The trial on program 1098 already needs it.
- **The trial gets cheaper.** A first pass on program 1098 using official catalogs needs about 1.1 GB, against 20 to 54 GB for the image route planned earlier.

## 2. What is unique about this engine

### 2.1 Who else is looking

NASA's 7 December release showed known kinds of variable stars (eclipsing binaries, RR Lyrae, Cepheids) in repeated LMC images taken for calibration. It was a showcase of commissioning data. The search for changing objects in Roman data belongs to funded teams, listed on the official [community data products page](https://roman-docs.ipac.caltech.edu/data-handbook/roman-community-data-products-and-software):

| Team | What it does | Overlap with this project |
| --- | --- | --- |
| RAPID (Roman Alerts Promptly from Image Differencing) | Subtracts a reference image from every new image, aims to send alerts within an hour, and plans light curves for every source seen more than once in a filter | High, once it runs. It needs reference images first. |
| Microlensing pipelines (MSOS) and the Galactic Exoplanet Survey team | Light curves and microlensing events in the Galactic Bulge survey | High in the Bulge from 12 February |
| TRExS | Transit search in the Bulge survey. Software promised by September 2027 | High for transits in the Bulge |
| Supernova team and RISE | Supernovae and distant transients in the time-domain survey | Low today |
| Roman Galactic Variability Project | Matching ground-based alerts to Roman images, and image subtraction for crowded fields. Deliveries in spring 2027 and spring 2028 | Medium |
| crowdphot, DeepDISC-Roman, Stellar Classification, Spots/Faculae/Ages | Crowded-field photometry, deep-learning detection, star classification, rotation periods | Tools we could reuse |
| Other observatories: Rubin, Gaia, Euclid | Optical alerts (Rubin), brightness histories (Gaia), sharp visible and near-infrared images with lens and anomaly searches (Euclid) | Their catalogs are both competition and a truth set |

Uniform data releases with higher-level products are expected no earlier than late 2027. Until then MAST serves only prompt products.

### 2.2 What this project has that they do not

| Strength | Why it matters |
| --- | --- |
| **It works now, on prompt public data** | Official time-domain products are not yet available for most fields. |
| **It can look where nobody is funded to** | Commissioning data, coronagraph parallel fields (program 1098), calibration monitors and gap fillers have no funded time-domain science team. Calibration teams do analyse them, for other purposes. |
| **Strict evidence trail** | Frozen thresholds, held-out visits, sealed archives with checksums, separate trial counts, fake-signal tests and an eight-stage verification protocol with receipts. Most independent projects have none of this. |
| **Per-candidate pixel attribution with a published trail** | Every candidate gets a light-centre offset, a limit on leakage from neighbours and a detector-history check. Alert streams do locate the change, but they do not publish these tests or their failure rates. |
| **Low cost** | Byte-range reads fetch only the rows around chosen stars. Analysis runs in a container with 1.5 CPUs and 2 GiB. |
| **Honest sensitivity record** | The handoff records failures as carefully as successes. Blind recovery of planted 1% dips ranges from zero on some fields to 85% on others, and each figure is kept. |

### 2.3 What is not unique, and the limits

- Aperture and PSF photometry, Lomb-Scargle periodograms, box searches and ridge regression are textbook methods.
- The LMC bar is among the most studied variable-star fields. OGLE, Gaia and VMC have catalogued most variables with amplitudes above a few percent. Roman's real gain there is small amplitudes, short periods, faint stars and near-infrared colours.
- If the program 1400 deep field is XMM-LSS (Section 8), it is among the most monitored extragalactic fields. New optically bright variables are unlikely there. Roman's gain is depth, sharpness and the near-infrared. The same surveys are a ready truth set for testing methods.
- Commissioning data were taken while focus, temperature and calibration files were still changing. The official advice against using most of them is also a warning of more false alarms.
- The project cannot obtain spectra. Methods whose candidates need spectra to confirm (lenses, rare colours, part of the anomaly search) end at a candidate list.
- The official teams have simulators, detector experts and far more computing power.

### 2.4 Results so far

The [candidate folders](discoveries/variable-stars/) hold six variable-star records:

| Candidate | Status |
| --- | --- |
| WFI09-2986 | **Tier 2 (verified, single epoch)** under protocol v2026.4. Uncatalogued star of about magnitude 22.5 with a 4.20-hour cycle, possibly an 8.40-hour binary. Tier 1 needs a further observing season; a 2027 revisit is preregistered. |
| WFI01-820 | Tier 3 (exploratory). Uncatalogued blue variable with a 1.591-hour cycle that repeated on unused visits. A saturated neighbour and gaps in detector history remain open. |
| WFI09-180283, WFI09-184508 | Unverified and parked. Detector-history checks are unavailable. |
| WFI09-212287, LMC-1272 | Candidates with subtype, period or membership still open. |

So the engine has produced one verified new variable and several leads from a single field and a single filter. The [discoveries index](discoveries/README.md) lists four of the six and omits WFI09-2986, the strongest.

### 2.5 The position worth defending

> An independent, auditable discovery engine for public Roman data that gets to overlooked datasets first, tests every claim against the pixels, and publishes candidates with their evidence and their failure rates.

Three consequences follow:

1. Compete on **coverage of overlooked data** and **quality of evidence**. Speed on the core surveys belongs to RAPID.
2. Add **searches for unknown kinds of objects** (Sections 4 and 5). Alert streams find things that change. They do not look for strange static objects.
3. Plan to **consume official products** (alerts, catalogs) as inputs once they exist.

## 3. Why the new releases were missed

### 3.1 Timeline

| Date | Event |
| --- | --- |
| 16 Dec | Baseline inventory saved in `configs/mast_lmc_inventory.json` |
| 18–20 Dec | Program 1098, first spot: 254 exposures over 48 hours, public within hours |
| 22 Dec | Release check run. It reported LMC items only. |
| 23 Dec | Wide-area survey (program 1400) starts |
| 28 Dec | Release check run again. Same outcome. |
| 29–31 Dec | Program 1098, second spot: 227 exposures over 49 hours |
| 1 Jan, morning | A mission-wide listing by program and filter concluded the new files "don't suit the LMC engines". I agreed without checking where the telescope had pointed. |
| 1 Jan, later | A query grouped by sky position found both two-day series. |

### 3.2 Root causes

1. **The checker's scope is one sky box.** `scripts/check_mast_lmc_releases.py` looks at RA 75–90°, Dec −70.5° to −68°, plus F146 files in two known programs. Everything else is invisible by design.
2. **The wrong test was applied.** New data was judged by whether it matched the LMC setup (place, filter). What matters for a time-domain engine is repetition: how many times the same sky was imaged, over what span, and at what spacing. A listing by program and filter hides that.
3. **Nothing runs on a schedule.** The three checks were manual. There is no scheduled job and no notification. MAST's per-program email subscription is not used.
4. **Stale "new" flags.** Listings stay "new" until accepted, so each run repeated the same 540 frames. Repeated identical warnings get ignored.
5. **The main discovery path could not have used the data anyway.** It is fixed to program 1018, filter F146 and exposure number 1. Of 258 modules in `src/`, 206 mention the LMC, 74 mention F146 and 47 mention program 1018. Separate paths exist for M13, Kepler and TESS.
6. **Review error.** I accepted the verdict on 1 January without a pointing check. My first repeat count for program 1400 was also wrong (Section 3.4).

### 3.3 What was sitting in the archive

One grouped query over the whole archive (55 programs, 407,545 Level 2 detector files; an earlier version said 68, which counted title variants) lists every spot where detector WFI09 took at least 12 exposures in one filter. It found 199 spots in 28 programs. The sky-image ones of most interest:

| Program | What | Where (RA, Dec) | Exposures per spot | Span | Used by the project? |
| --- | --- | --- | ---: | --- | --- |
| 1055 | M13 time series, F146, 66 s | 250.9°, +36.8° | 734 and 722 | 17 h each, 2 Oct and 4–5 Nov | 52 exposures |
| 1018 | LMC time series, F146, 66 s | 80.2°, −69.2° | 648 and 216 | 21 h and 7 h | Yes |
| 1098 | Coronagraph parallels, F129, 285 s | 135.9°, −69.8° and 84.1°, −33.6° | 254 and 227 | 48 h each | No |
| 1092 | Coronagraph parallel, F184, 307 s | 136.9°, −70.4° | 104 | 16 h, 12–13 Nov | No |
| 1028 | F129, 601 s | 229.6°, +72.1° | 72 | 14 h, 20–21 Oct | No |
| 1096 | Cooldown monitor, F184 and F087, 60 s | 268.6°, +65.1° and 340.6°, +11.6° | 52 and 60 | 17 h and 4 h | No |
| 1083 | Ecliptic field, F106/F146/F158, 294 s | 303.5°, −19.8° | 48 | 4 h per filter | No |
| 1035, 1084, 1037 | Deep field near 265°, +73°, several filters and grism | — | up to 68 | 24 to 45 days, sparse | No |
| 1043 | NGC 6811 (Kepler field), 8 filters | 294.3°, +46.4° | up to 37 | 28 days, revisited every 5–6 days (the footprint map later found up to 883 exposures at one point in all filters, over 99 days) | 80 exposures |
| 1054 | Early Bulge fields | 267.9°, −29.3° | up to 45 | 14 days | No |

Program 1092 lies 0.7° from the first 1098 spot, so some stars have a one-month baseline. The watcher has since confirmed that the two programs share sky.

This query bins pointing centres for one detector. It is a fast first pass and it misses mosaics, as the next section shows.

### 3.4 Correction: the wide-survey deep field is a short time series

For 400 random sky points in the deep field of program 1400 (RA 34.3–36.9°, Dec −6.2° to −3.5°), I counted the 294-second exposures whose footprint covers each point. An epoch here means a group of exposures separated from the next by more than 30 minutes.

| Filter | Dates | Exposures taken | Exposures covering a sky point (min / median / max) | Separate epochs (min / median / max) | Median span |
| --- | --- | ---: | --- | --- | ---: |
| F087 | 23–24 Dec | 192 | 2 / 5 / 7 | 2 / 2 / 4 | 19 h |
| F146 | 23–27 Dec | 288 | 4 / 8 / 11 | 3 / 3 / 6 | 98 h |
| F129 | 24–25 Dec | 192 | 3 / 5 / 8 | 2 / 2 / 4 | 19 h |
| F106 | 25–26 Dec | 192 | 3 / 5 / 8 | 2 / 2 / 4 | 19 h |
| F213 | 26–27 Dec | 288 | 3 / 8 / 13 | 2 / 3 / 6 | 19 h |
| All five | 23–27 Dec | — | 17 / 31 / 42 | 8 / 12 / 22 | about 5 days |

So a typical point has 31 exposures, arranged as about 12 separate epochs. Exposures inside an epoch are about 6 to 11 minutes apart. Two thirds of all gaps are under 30 minutes.

The official survey page says the Deep tier's dense time sampling supports Solar System and time-domain science, and that the tier is observed within about a year, so more passes are expected.

The truly one-pass data is the survey's Wide and Medium tiers: three shifted exposures a few minutes apart, in one to three filters.

### 3.5 The fix: a whole-archive opportunity watcher

Replace the LMC checker with a watcher that asks the right question of every program:

1. **List** all programs with new files since the last run (one grouped query).
2. **Map repeats by footprint.** Sample the sky on a fixed grid and count, for each grid point and filter, the exposures whose footprint covers it, using all 18 detectors (the Section 3.4 method). Record the count, span, number of separate epochs, longest gap and exposure time. The Section 3.3 query serves only as a fast first pass.
3. **Classify** each dataset by what it supports: dense time series, few-visit multi-filter, one-pass, spectra, or calibration.
4. **Score** it: repeats, epochs, span, star density from Gaia, filters, bright-star risk, distance from the ecliptic, overlap with heavily monitored fields, download size.
5. **Report** a short digest of what changed, with items marked seen so nothing repeats.
6. **Run daily** on a schedule, and subscribe to MAST's program emails as a second line.

The LMC check becomes one saved view of this watcher.

**Built.** See the [watcher guide](ARCHIVE_WATCH.md). Star density, bright-star risk and download size are not part of its score yet, and it runs by hand.

## 4. Discovery from one-time and few-visit images

### 4.1 What "one-time" data really is

| Kind | Example at MAST now | What repeats |
| --- | --- | --- |
| **Few-visit, multi-filter** | Program 1400 deep field | About 12 epochs in five filters over five days, with 2–3 exposures per epoch |
| **True one-pass** | Program 1400 Wide and Medium tiers | Three shifted exposures minutes apart |
| **Inside one exposure** | Every image | The detector is read about every 3 seconds and the reads are averaged on board into groups. A 66-second exposure keeps 6 groups in its Level 1 file. A 285-second one keeps about 14 (inferred from file size). That is a light curve of 5 to 13 steps, 10 to 20 seconds apart. |

Every Level 2 image also has an official source catalog (`_cat.parquet`) and a segmentation map (`_segm.asdf`). Measured sizes: the catalog is 4.4 MB for a sparse field and 48.7 MB for an LMC image. The segmentation map is about 70 MB. The Level 1 file is 206 MB for a 66-second exposure and 479 MB for a 285-second one.

### 4.2 Rules for testing every method

All methods below are proposals. Each is tested before any real candidate is looked at, as the project already does for time series:

- **Plant signals as early in the chain as possible.** A plant in the catalog tests only the statistic and gives an upper limit. A plant in the pixels tests the whole chain.
- **Tune on one sky patch or detector and score on another.** Never split random rows.
- **Keep known objects hidden until after scoring.** Recovering known variables or known asteroids is then a free check of efficiency.
- **Measure the chance rate on a scrambled control:** shuffled epochs for variability, a catalog shifted by 30 arcseconds for cross-matching, reversed time order for moving objects.
- **For anomaly lists,** plant whole objects in the pixels, keep one planted kind out of tuning, and report how many land in the top N that a person will actually review.

### 4.3 Artefacts that imitate discoveries

These apply to every method, and each needs a named test:

- **Afterimages (persistence).** A bright star leaves a fading ghost on the same pixels. After each shift of the telescope that ghost lands on new sky, so it looks like a source that appears once, and a series of them forms a straight, evenly spaced false track.
- **Particle hits.** Level 2 images already have most of them removed. What remains are large round events ("snowballs") that can look star-shaped.
- **Jump rejection.** The pipeline flags sudden changes within an exposure. A fast mover crosses a pixel in 10 to 20 seconds, so part of a bright trail can be removed from the image and the catalog.
- **Detector quirks.** Crosstalk between readout channels, optical ghosts, guide-window rows, and pixels that flicker between two levels.
- **Coarse sampling.** Roman's pixels (0.11 arcseconds) are large compared with the star image, most of all in F087 and F106. A star's measured brightness depends on where it falls within a pixel.
- **Different pixels every time.** In a mosaic each exposure puts a star on a different detector and pixel, so calibration errors between detectors look like brightness changes.

One rule covers most of these: **a candidate must appear at the same sky position in at least two exposures that put it on different pixels.**

### 4.4 Methods

**A. Few-visit variability from official catalogs.** Match each star across its exposures and ask whether its brightness changes more than similar stars do.
- *Before scoring:* solve one brightness offset per exposure and detector from the stars themselves (the "ubercalibration" idea, Padmanabhan et al. 2008). Then model the remaining scatter as a correction to the catalog's own error bars, by brightness, detector, position, pixel phase, crowding and flags, using robust medians. Fit on half the patch and confirm on the other half that the resulting p-values are evenly spread.
- *ML:* the learned noise model above, and a colour model that lets visits in different filters support each other (see the cross-filter note below).
- *Threshold:* taken from shuffled epochs and from the bulk of the population (Efron 2004). Any exposure that supplies the largest deviation for many candidates is dropped.
- *Power:* with about 12 epochs, roughly 7 independent comparisons remain once each filter's own average is removed. A star then needs real changes of about 1.5 times its per-epoch noise to reach p = 0.001.
- *Which brightness column:* PSF or small fixed-aperture flux, chosen on a development patch and then frozen.
- *Finds:* short-period eclipsing binaries, RR Lyrae and similar pulsators, rotating cool dwarfs. Unlikely from catalogs: flares (weak in the near-infrared, and one high point cannot be told from an artefact), active galaxies (a few percent in five days is below the scatter of galaxy photometry), supernovae (better found as new sources, method C).
- *Risk:* official catalog photometry is untested for this use. The handful of epochs cannot give a period alone.
- *Cross-filter note:* the wide F146 filter (0.93–2.00 µm) overlaps F106, F129, F158 and F184. A colour model can turn each narrow-filter visit into an extra point on the F146 light curve. In the deep field F158 and F184 have not been taken, so the red half of F146 is unconstrained and the model's own scatter sets the floor. This is a feature inside method A, not a method of its own.

**C. The archive as the second epoch.** Compare one Roman image with older surveys of the same sky taken 5 to 25 years ago.
- *ML:* learn the brightness conversion between surveys from ordinary stars, as a function of brightness, then flag sources that moved, appeared or changed strongly. A real-or-bogus filter trims the list.
- *Finds:* fast-moving nearby brown dwarfs and white dwarfs, supernovae, long-term variables.
- *Data:* by its coordinates the program 1400 deep field matches the XMM-LSS deep field, which has deep optical and infrared catalogs. The LMC has VMC, Gaia and Hubble.
- *Risk:* it works only to the depth of the older survey. Differences in sharpness create false changes in crowded areas. "Vanished" and "appeared" sources are the class most prone to artefacts (Villarroel et al. 2020).

**D. Inside the exposure.** Use the groups of reads within one exposure as a very short light curve.
- *ML:* a likelihood test for a change of slope across a star's whole image (Brandt 2024), comparing each star with others of the same brightness in the same exposure.
- *Best use:* checking single-exposure outliers from method A. Read only the Level 1 rows around that star, and test whether the brightening is star-shaped and lasts several groups. The whole 479 MB file is above the project's 300 MiB transfer limit.
- *Cheap first step:* measure how often the Level 2 jump flag falls on stars, by brightness, detector and pixel phase, using files already on disk. This sets the control rate. It yields no candidates, because the flag carries no time, sign or size.
- *Risk:* high. Level 1 is raw counts and needs linearity, dark and gain corrections. Bright-star ramps bend for detector reasons. The project already traced 470 failed checks on one WFI08 star to jump flags, and its flare search is switched off after recovering 3 of 50 planted flares.

**E. Anomaly search in images.** Cut out every extended object, describe it with numbers, and rank the most unusual for human review. Feedback from the reviewer re-ranks the list (active learning).
- *ML, level 1:* hand-made shape measures (concentration, asymmetry, clumpiness, colour gradients) with an isolation forest.
- *ML, level 2:* embeddings from a frozen pretrained galaxy model, used for nearest-neighbour search ("find more like this"). Inference only. Training a network is outside the compute limit.
- *Finds:* gravitational lenses, mergers, rings, tidal streams, and objects nobody has a name for.
- *Risk:* the top of any anomaly list is mostly artefacts. The artefact tests of Section 4.3 come first.

**F. Strong-lens finder.** Paint simulated lensed arcs onto real Roman galaxy cutouts, train a classifier to find them, then run it on the real galaxies.
- *ML:* boosted trees on features, or a small frozen network with a trained final layer.
- *Risk:* large effort. Survey teams will also do this. Candidates need spectra.

**G. Moving objects.** In a 294-second exposure a main-belt asteroid moves roughly 1.5 to 3 arcseconds, which is 15 to 30 pixels, so it appears as a short streak. Between epochs it moves arcminutes.
- *Catalog-only version:* find sources present in one exposure and absent in the others of the same sky, then link them along straight lines in position and time. "Absent" counts only where footprint and flags show the spot was observed.
- *ML:* real-or-bogus filter on measured features; streak detection in the pixels as a second stage (Nir, Zackay & Ofek 2018).
- *First pilot:* program 1083. It lies on the ecliptic, where asteroids are most numerous, with 48 exposures of 294 seconds per filter over 4 hours. The deep field is about 18° off the ecliptic.
- *Finds:* faint asteroids, possibly distant slow movers.
- *Risk:* afterimages follow the telescope's shift pattern and link into straight false tracks, so any detection whose detector position held a bright source in earlier exposures is vetoed. Each streak's length and angle must match the linked motion. Predicted positions of known objects must be computed for Roman's own location, which differs from Earth's by a few tenths of a degree on the sky for main-belt objects. A designation needs positions from several nights.

**H. Rare colours.** Compare each source's brightness in all filters, plus older optical and infrared surveys, against models of ordinary stars and galaxies.
- *ML:* Bayesian comparison between "ordinary" and "rare" populations (Mortlock et al. 2012).
- *Finds:* very cool brown dwarfs, very distant quasars, extremely red galaxies.
- *Risk:* candidates need spectra. Professional teams will compete.

**I. Odd point sources.** Subtract the fitted star shape from every star and study what is left.
- *ML:* principal components of the leftover stamps, with outlier scoring.
- *Finds:* close pairs, lensed quasar pairs, stars with faint companions.
- *Risk:* crowding and star-shape errors dominate in dense fields.

**J. Faint diffuse light.** Mask all sources, smooth, and look for large faint structures such as tidal streams and very diffuse galaxies. It needs mosaics and careful background handling, and scattered light imitates real structure.

**K. Slitless spectra.** Anomaly search in grism and prism images (programs 1084, 1042, 1088). This needs spectral extraction the project does not have. Later.

**L. AI-assisted triage.** Give a multimodal model a candidate card (cutouts in all filters, leftovers, catalog matches) and ask it to label likely artefacts and draft review notes. Such models were not trained on Roman artefacts, so the step needs scoring on a labelled set. It stays advisory and outside the sealed science path. It sends images to an outside service, which needs your decision.

### 4.5 Ranking

| Rank | Method | Real detections | New to science | Can we confirm it alone? | Work | Pilot download |
| ---: | --- | --- | --- | --- | --- | --- |
| 1 | A. Few-visit variability | High | Low to medium in the deep field, higher in the unmonitored parallel fields | Yes, on a later pass | Medium | About 0.5 GB |
| 2 | G. Moving objects (program 1083) | Medium | Medium | Only with positions from several nights | Medium | Catalogs, size to measure |
| 3 | C. Archive as second epoch | Medium | Low to medium | Partly | Medium | Catalog queries only |
| 4 | E. Image anomalies, level 1 | Medium | Medium | Needs spectra or deeper images | Medium | A few GB |
| 5 | H. Rare colours | Low to medium | Low to medium | Needs spectra | Medium | Catalog queries only |
| 6 | I. Odd point sources | Low to medium | Low to medium | Partly | Medium | Shared with E |
| 7 | D. Jump-flag rates | None expected (characterisation) | — | — | Small | None |
| 8 | F, J, K, E level 2, D full | Medium, long-term | Medium | Mostly needs follow-up | Large | Tens of GB |

The ratings are judgement. None is measured.

## 5. Papers and theories worth implementing

"In code?" records whether the idea exists in `src/` today. References are listed in full in Section 9.

### 5.1 Finding unknown kinds of objects

| Paper | Idea | Feature to build | In code? |
| --- | --- | --- | --- |
| Lochner & Bassett 2021, *Astronomaly* | Anomaly ranking that learns from a person's ratings | Review page in the dashboard with ratings that re-rank the list | No |
| Baron & Poznanski 2017 | Unsupervised random forest finds the "weirdest" objects (shown on galaxy spectra) | The same scoring applied to catalog and shape features | No |
| Liu, Ting & Zhou 2008, *Isolation Forest* | Unusual items are isolated by few random cuts | Default outlier scorer for methods E and H. Not for A, which is a test against a noise model. | No |
| Storey-Fisher et al. 2021 | A generative model flags images it cannot reproduce | Reference only: training one is outside the compute limit | No |
| Hayat et al. 2021; Stein et al. 2022 | Self-supervised learning gives image embeddings without labels, and finds lenses by similarity | "Find more like this" search, with a pretrained model | No |
| Walmsley et al. 2022 and 2023, *Zoobot* | Pretrained galaxy model that adapts with few labels | Source of frozen embeddings | No |
| Giles & Walkowicz 2019 | Clustering recovers known oddities in Kepler | Sanity test: the method must rediscover planted oddities | No |

### 5.2 Variability from few measurements

| Paper | Idea | Feature to build | In code? |
| --- | --- | --- | --- |
| Bonanos et al. 2019, *Hubble Catalog of Variables* | Variables found from five or more archival Hubble visits, with measured artefact rates | The closest precedent for method A. Copy its quality cuts and expert-check design. | No |
| Padmanabhan et al. 2008 | Solve brightness offsets per exposure and detector from repeat observations | Calibration step that method A needs first | No |
| Welch & Stetson 1993; Stetson 1996 | Real changes show in pairs of measurements taken close in time | Index built on the 2–3 exposures inside each epoch | Partly (2 modules) |
| Sokolovsky et al. 2017 | Compared 18 variability indices on real data | Pick the best indices for 5–30 points | Partly |
| VanderPlas & Ivezić 2015 | One periodogram across several filters | Period search on the deep field. Each narrow filter sits in one pass on one day, so periods longer than a pass are absorbed unless colours are fixed first. Usable window roughly 5 to 19 hours. | No (single-band only) |
| Belokurov et al. 2017 | Variability amplitude recovered from the published mean-brightness error and the number of observations, with no light curve (Gaia DR1) | With only three exposures minutes apart this is a quality feature that flags movers, eclipse edges and artefacts. It is not a variable finder here. | No |
| Graham et al. 2013 | Conditional entropy finds periods in irregular sampling | Second period finder as a cross-check on dense series | No |
| Richards et al. 2011 | Classifying variables from sparse, noisy light curves | Needs a training set with Roman's cadence and noise, built by resampling published light curves. With few points expect only coarse classes. | No |

### 5.3 Removing shared detector effects

These matter now. The ranking run found that 25% of star pairs on the WFI09 patch vary together, and the telescope drifts slowly during long series. (An earlier version said program 1098 drifted 9 pixels in two days. The measured drift is about 0.1 pixel on the first spot and under 0.5 pixel on the second.) Three earlier learned corrections in this project lost on held-out data, so each method below must pass the protocol's held-out check, with planted signals to measure how much real signal it removes.

| Paper | Idea | Feature to build | In code? |
| --- | --- | --- | --- |
| Tamuz, Mazeh & Zucker 2005, *SysRem* | Remove trends shared by many stars | Shared-trend removal before ranking | No |
| Kovács, Bakos & Noyes 2005, *TFA* | Model each star with a set of template stars | Alternative to the current frame gain | Partly (1 module) |
| Wang et al. 2016, *Causal Pixel Model* | Predict a star's pixels from other stars' pixels, which cannot know its true changes | Pixel-level detrending | No |
| Deming et al. 2015; Luger et al. 2016 | Use a star's own pixel fractions to remove small pointing motion | Works while the motion stays under half a pixel. That holds for the whole of both program 1098 series. | No |

### 5.4 Comparing images and filtering detections

| Paper | Idea | Feature to build | In code? |
| --- | --- | --- | --- |
| Alard & Lupton 1998 | Match two images' sharpness, then subtract | Difference images within a visit set | Partly (high-minus-low stamps) |
| Zackay, Ofek & Gal-Yam 2016, *ZOGY* | Statistically optimal subtraction with a proper significance | Detection score for new sources | No |
| Brink et al. 2013; Goldstein et al. 2015 | Random forest on measured features, trained on planted fakes against random detections | Real-or-bogus filter that runs on a CPU, for methods A, C and G | No |
| Villarroel et al. 2020 | Searching a century of sky surveys for vanished and appeared sources | Cautionary design for method C: what artefacts dominate | No |
| Rest et al. 2005 | Light echoes of ancient LMC supernovae found by differencing | Unlikely to pay off here: echoes are scattered light, far fainter in the near-infrared, and need baselines of years | No |

### 5.5 Inside the exposure

| Paper | Idea | Feature to build | In code? |
| --- | --- | --- | --- |
| Brandt 2024 (two papers) | Optimal fits and likelihood jump tests for detectors read several times per exposure | Slope-change test across a star's whole image (method D) | No |
| Deming et al. 2013 | Differences between successive reads used as a time series on Hubble's infrared camera | Precedent for method D | No |

### 5.6 Moving objects

| Paper | Idea | Feature to build | In code? |
| --- | --- | --- | --- |
| Nir, Zackay & Ofek 2018 | Fast, optimal detection of streaks in single images | Streak finder for 15–30 pixel trails, with numpy alone | No |
| Bernstein et al. 2004; Heinze et al. 2015 | Shift images along trial paths and add them to reveal faint movers | Shift-and-stack on program 1083 | No |
| Whidden et al. 2019, *KBMOD* | Fast search over many trial paths | Engine for the above | No |
| Holman et al. 2018, *HelioLinC* | Link detections by assuming a distance from the Sun | Linking across filter passes | No |
| Kruk et al. 2022 | Asteroid trails in archival Hubble images by citizen science and deep learning | Precedent and expected trail shapes | No |
| Holler et al. 2018 | What Roman can do for Solar System science | Expected rates and limits | — |

### 5.7 Rare objects and lenses

| Paper | Idea | Feature to build | In code? |
| --- | --- | --- | --- |
| Mortlock et al. 2012 | Bayesian comparison of "rare" against "ordinary" models, with population counts as the prior | Scoring for method H | No |
| Skrzypek et al. 2015 | Classify brown dwarfs from colours alone | Brown-dwarf typing | No |
| Lanusse et al. 2018 | Neural network trained on simulated lenses | Method F, training stage | No |
| Euclid Collaboration: Walmsley et al. 2026 | Deep-learning sweep (best model a fine-tuned Zoobot), then volunteer and expert review. It reported 497 candidates in 63 square degrees. | Method F, review stage | No |
| Weiner, Serjeant & Sedgwick 2020; Wedig et al. 2025 | Forecasts for Roman's wide survey: about 17,000 detectable strong lenses in 2,000 square degrees in the first, about 160,000 in the second | Rough yield by scaling with area. The two differ tenfold, so treat any figure as an order of magnitude. | — |
| Hwang et al. 2020, *varstrometry* | A variable member of an unresolved pair makes the light centre move in step with brightness | Reuse the existing centroid test as a finder for hidden pairs | Partly (centroid checks) |

### 5.8 Statistics and training data

| Paper | Idea | Feature to build | In code? |
| --- | --- | --- | --- |
| Benjamini & Hochberg 1995; Miller et al. 2001 | Control the share of false discoveries across many tests | One rule for thresholds in every search that produces p-values | Partly (5 modules) |
| Efron 2004 | Estimate the "nothing is happening" distribution from the bulk of the data itself | Makes "learn the scatter from the population" valid when all stars share systematics | No |
| Bates et al. 2023 | Turn any anomaly score into a valid p-value using a held-out set of ordinary objects | Lets the same false-discovery rule cover anomaly scores | No |
| OpenUniverse collaboration 2025; Troxel et al. 2023 | Simulated Roman skies with known truth | Test truth only. Simulations lack real detector artefacts. | No |

### 5.9 Physical ideas behind the methods

- **Readout statistics.** After linearity correction a steady source gives a straight ramp of counts. Bends come mostly from particle hits and detector effects (charge spreading in bright cores, fading afterimages, jitter moving a star between pixels, saturation part-way), and rarely from the source (method D).
- **Orbital motion.** Solar System bodies follow predictable paths, so faint detections can be linked or stacked along them (method G).
- **Lensing geometry.** A massive galaxy bends light into arcs and rings with known shapes and colours (method F).
- **Spectral shapes.** Ordinary stars and galaxies fill a thin surface in colour space. Whatever lies off it is rare or has changed (methods A and H).
- **Pulsation and the period–luminosity relation.** Already used for source 820. It applies only where a unique period exists, so few-visit candidates need more epochs first.
- **Light-centre shifts.** When one star of a blended pair varies, the centre of light moves (varstrometry).

## 6. Integration work and the revised trial plan

### 6.1 What exists today

| Part | State |
| --- | --- |
| Code | 258 modules in `src/` (about 71,000 lines), 106 scripts, 9 test files, 102 documents |
| Photometry | Aperture and ePSF fitting (63 modules), byte-range cutouts, frame gain |
| Search | Lomb-Scargle (10 modules), box search (7), fake-signal injection (84) |
| Verification | Protocol v2026.4, stages 0–7, receipts, integrity checks in CI. Its "single-epoch" pass means one observing season of a long series, not a single image. |
| Catalog checks | 25 catalogs. Readers for official Level 4 catalogs exist in two modules. |
| Dashboard | Four scans, each an allow-listed script with settings |
| ML libraries | None. The container has numpy, scipy, astropy, photutils and pyarrow. There is no scikit-learn and no neural-network library. |
| Standing rules | The handoff says "Keep ML paused" and caps any single transfer at 300 MiB. |
| Computer | Apple M3 Pro, 18 GB. Project rule: 1.5 CPUs and 2 GiB per container, no network during analysis. |

### 6.2 Gaps

1. **LMC assumptions in the main fetch and search path** (program, filter, exposure number, public-bucket path).
2. **No single description of a dataset.** Each study builds its own manifest.
3. **No whole-archive view** (Section 3.5).
4. **"Keep ML paused" is a standing rule.** You need to decide whether it covers these new searches. Methods A, C and G need only numpy and scipy. scikit-learn is first needed for method E and the real-or-bogus filter, which means a new image and a download.
5. **The protocol assumes a period and many visits.** It requires an actual period and at least eight occupied time blocks. Few-visit variables, moving objects and static objects have no attainable tier today. Each needs its own track, frozen before its search runs.
6. **No shared candidate store.** Each run keeps its own ledger.
7. **No relative calibration across a mosaic** (Section 4.4, method A).

### 6.3 Target design

```text
Sources        MAST (first) · later: other ASDF archives, simulations
   │
Watcher        all programs → footprint repeat map → dataset type → score → daily digest
   │
Dataset        one descriptor: program, filters, detectors, exposures, times,
               footprints, product kinds, checksums (frozen before analysis)
   │
Products       official catalogs · image cutouts · segmentation maps ·
               read groups inside the exposure · mosaics
   │
Engines        time series (existing) · few-visit · one-pass · cross-archive ·
               moving objects · image anomalies
   │
Candidates     one store for every kind, with evidence and trial counts
   │
Verification   time-domain (existing)
               few-visit (new): freeze the candidate now, confirm on a later pass
               moving-object (new): orbit fit over several nights, blind known-object check
               static (new): same sky position on different pixels in two exposures
                             and two filters, detector-history check, older-survey counterpart
   │
Dashboard      scans, review page with ratings, digest
```

Principles:

- **Engines declare what data shape they need.** The watcher's classification decides which engines can run on a dataset.
- **Catalogs first, pixels second.** Run on official catalogs, then fetch pixels only for candidates.
- **A separate ML image.** Keep the sealed science image unchanged so old results still reproduce. Add a second pinned image only when method E is approved.
- **Old results stay frozen.** New searches get new trial counts and new thresholds.
- **A new parallel fetcher.** The 206 LMC modules stay as they are. Rewriting them is not proposed.

### 6.4 Work estimate

Sizes are my judgement: **S** is one new module with tests that reuses existing readers (about one working session). **M** is two to four modules, or a new data path or image (two to four sessions). **L** is a training pipeline or tens of GB (five sessions or more).

| Item | Reuses | New | Size |
| --- | --- | --- | --- |
| Whole-archive watcher and digest | Catalog query helper, dashboard job list, test pattern with a fake archive | Footprint repeat map, epochs, classification, score, seen-state | M |
| Dataset descriptor and general fetcher | Byte-range reader, checksum and seal code | Program, filter and exposure as settings; fresh signed link per file | M |
| Official catalog reader, matcher and relative calibration | Two Level 4 reader modules, scipy | Column-only reads, matching, per-exposure offsets, noise model | M |
| A. Few-visit variability | Injection harness, ranking report | Multi-filter scores, shuffled-epoch control, planted signals | M |
| Few-visit verification track | Protocol, receipt schema, CI | New stages and schema version | M |
| G. Moving objects, catalog version | Matcher from the row above | Leftover sources, afterimage veto, linking, known-object check | M |
| Moving-object verification track | Protocol, receipt schema | New stages | M |
| C. Archive as second epoch | 25-catalog client, proper-motion fields | Cross-survey conversion, change detection | M |
| D. Jump-flag rates | Quality-flag handling in 5 modules, local files | Rate table by brightness and detector | S |
| ML image with scikit-learn | Existing Dockerfile pattern | New pinned image | S, plus a download |
| E. Image anomalies, level 1 | Cutout code, photutils | Shape features, artefact tests, isolation forest | M |
| Static-object verification track | Protocol, receipt schema | New stages | M |
| Review page with ratings | Dashboard, results reader | Candidate cards, ratings store, re-ranking | M |
| H. Rare colours | Catalog clients | Population models | M |
| I. Odd point sources | ePSF code | Leftover analysis | M |
| E level 2, F, J, K, D full | Little | Pretrained models, simulations, big downloads | L each |

The core path is the first five rows: roughly 11 to 17 sessions. It delivers the watcher, a general fetcher and one new candidate generator with a way to grade what it finds. Vetting its candidates still needs pixel cutouts.

### 6.5 Revised trial plan for program 1098

The trial keeps its purpose and gains a cheaper first pass. It also becomes the test bed for few-visit methods, because its 254 exposures supply the truth about which stars really vary.

| Step | What | Download |
| ---: | --- | ---: |
| 0 | Build the watcher. It freezes the list of 254 exposures as a by-product. | None |
| 1 | **New: pre-check.** Fetch 3 to 5 official catalogs to confirm columns, flags and matching. | About 20 MB |
| 2 | **New: catalog-first pass.** Fetch the 254 official catalogs for WFI09 and build a light curve for every catalogued star. | About 1.1 GB |
| 3 | Decision point: if catalog light curves are steady to about 1–2% for stars that do not saturate, search them directly. If not, go to the image route. | — |
| 4 | Fetch one image. Check quality and how the file is packed. | 213 MB |
| 5 | Generalise the fetcher (shared with Section 6.4, row 2). | None |
| 6 | Fetch pixels for candidates only, or for a star list if step 3 failed. | A few GB, or 20–54 GB |
| 7 | Plant fake signals, then run the ranking. Add shared-trend removal (Section 5.3). | None |
| 8 | **New: score the few-visit method against the truth.** Draw test exposures that mimic the deep-field pattern. Build the truth only from the other exposures, after shared-trend removal, plus outside catalogs. Report the gain over a baseline that uses only brightness, crowding and detector position. Train nothing on these stars. | None |
| 9 | Report, labelled exploratory, with its own trial count. | None |

The 1.1 GB figure is 254 times the one catalog size measured (4.4 MB).

**Outcome.** Steps 0 to 9 are done, except step 4, which was not needed. The decision at step 3 was to search the catalogs directly. Pixels were read for ten candidates only (1.8 GB).

### 6.6 Rules that stay, and three that are added

- Docker limits, pinned images, read-only inputs, no network during analysis.
- Frozen LMC thresholds, holdouts and sealed archives are untouched.
- Every new search declares its settings and pass marks before looking at results, and keeps its own trial count.
- Data files stay out of Git.
- **Added:** each search states in advance how many false candidates it expects at its threshold, measured on its scrambled control.
- **Added:** a candidate found by two methods that read the same measurements counts once.
- **Added:** nothing is called a discovery without data that played no part in finding it.

## 7. Next steps

State on 1 January 2027, after the plan was carried out.

| # | Step | State |
| ---: | --- | --- |
| 1 | Commit the earlier work | **Done** |
| 2 | Whole-archive watcher with repeat map, digest and dashboard card | **Done.** [Guide](ARCHIVE_WATCH.md) |
| 3 | Run the watcher daily, and subscribe to MAST emails for programs 1098, 1400, 1410 and 1420 | **Waiting for your decision.** It creates a standing job and needs your email address. |
| 4 | Few-visit verification track | **Done.** [Rules](protocols/FEW_VISIT_TRACK.md), frozen before use |
| 5 | Pre-check of official catalogs | **Done, passed** (21.8 MB) |
| 6 | Catalog-first pass on program 1098 | **Done** (1.1 GB). Twelve entries on the review list, 0.64 expected by chance. In the pixels, four changes sit on their star and six are rejected. |
| 7 | Deep-field pilot, program 1400 | **Done** (129 MB). No candidate. The field has too few epochs so far for a blind search of 2,500 sources. |
| 8 | Moving-object pilot, program 1083 | **Done** (450 MB). [Rules](protocols/MOVING_OBJECT_TRACK.md) frozen first. Six tracks. Five were seen again in unread data: two are known asteroids, three match nothing and passed the image check. The sixth failed the repeat test. |
| 9 | General fetcher, and the end of the 1098 trial | **Done.** `scripts/fetch_roman_products.py` and `scripts/run_roman_stamp_checks.sh` |
| 10 | Bulge first-day plan | **Done.** [Plan](BULGE_FIRST_DAY_PLAN.md) |
| 11 | Decide on "Keep ML paused" | **Waiting for your decision.** The rule still stands and no ML was added. |
| 12 | Jump-flag rates on files on disk | **Not started.** Lowest priority |

What the results suggest doing next, in order:

1. **Find a second night for the three unmatched moving objects.** All three passed the image check. Roman's public archive has no other night within 3° of them, so the second night must come from another telescope's archive or from new Roman data. The other 17 detectors of the same night have not been searched and may hold more objects.
2. **Follow the third 1098 series as it arrives.** The watcher found it on 1 January, hours after it began (31 December 23:24 UTC, near 52.97°, −8.65°). Freeze its list when the series ends, and keep the second half unread for confirmation.
3. **Search the second 1098 spot** (227 exposures when frozen; a few more have arrived since), and the M13 and NGC 6811 series, with the catalog ranking. They are long, and the method is now tested.
4. **Repeat the deep-field search after its next pass.** Lower the minimum number of reference stars per exposure from 30 to 15 in version 1.1 of the rules, before the new data is read.
5. **Add a blend check and a faulty-pixel check to the few-visit rules** in the same version. Most unexplained finds in the test came from close pairs. The catalog's own size column separates faulty pixels from stars.

## 8. What was not confirmed

- **RAPID's current state.** I found plans and did not find out whether alerts are flowing yet.
- **The deep field's identity.** It matches XMM-LSS by coordinates. I did not find the field named on the Roman pages I read.
- **Official catalog quality in very crowded fields.** It is measured for program 1098 only. The Bulge is far more crowded.
- **Catalog sizes** are now measured: about 4.4 MB for program 1098, 2.7 MB for 1400 and 3.5 to 4.3 MB for 1083.
- **Read groups per exposure** for the 285- and 294-second exposures. The 66-second LMC exposures have 6. The figure of about 14 is inferred from file size.
- **Star counts** come from Gaia, which is shallower than Roman.
- **Whether Gaia's newer brightness histories are published**, which would add a truth set.
- **Reviewer estimates I did not verify:** how much rarer asteroids are 18° off the ecliptic, and how many halo RR Lyrae the deep field holds.
- **Ratings and work sizes** are judgement.
- **Repeat counts in Section 3.3** use detector WFI09 and 0.1° bins, so they undercount.

## 9. Sources

### Official pages

- [Roman Data Access FAQ](https://roman-docs.stsci.edu/roman-news-hub/roman-data-access-faq)
- [Roman Community Data Products and Software](https://roman-docs.ipac.caltech.edu/data-handbook/roman-community-data-products-and-software)
- [High-Latitude Wide-Area Survey](https://roman-docs.stsci.edu/roman-community-defined-surveys/high-latitude-wide-area-survey)
- [WFI Data Levels and Products](https://roman-docs.stsci.edu/data-handbook/wfi-data-levels-and-products)
- [High-Cadence Time Series Datasets](https://roman-docs.stsci.edu/roman-news-hub/roman-commissioning-datasets/high-cadence-time-series-datasets)
- [Roman observations in the first two years](https://roman-docs.stsci.edu/roman-community-defined-surveys/roman-observations-in-the-first-two-years-of-science-operations)
- [NASA: Roman captures stars blinking in the Large Magellanic Cloud](https://science.nasa.gov/missions/roman-space-telescope/nasas-roman-captures-oddball-stars-blinking-in-large-magellanic-cloud/)
- [RAPID project site](https://rapid.ipac.caltech.edu/)

### Archive queries

All numbers in Sections 3 and 4.1 come from the MAST catalog service (`https://mast.stsci.edu/vo-tap/api/v0.1/caom/sync`, table `dbo.obspointing`) on 1 January 2027, and from one-byte size requests. No image was downloaded.

### Papers

- Alard & Lupton 1998, "A Method for Optimal Image Subtraction", ApJ 503, 325.
- Baron & Poznanski 2017, "The weirdest SDSS galaxies: results from an outlier detection algorithm", MNRAS 465, 4530.
- Bates et al. 2023, "Testing for outliers with conformal p-values", Annals of Statistics 51, 149.
- Belokurov et al. 2017, "Clouds, Streams and Bridges. Redrawing the blueprint of the Magellanic System with Gaia DR1", MNRAS 466, 4711.
- Benjamini & Hochberg 1995, "Controlling the False Discovery Rate: A Practical and Powerful Approach to Multiple Testing", J. R. Stat. Soc. B 57, 289.
- Bernstein et al. 2004, "The Size Distribution of Trans-Neptunian Bodies", AJ 128, 1364.
- Bonanos et al. 2019, "The Hubble Catalog of Variables (HCV)", A&A 630, A92.
- Brandt 2024, "Optimal Fitting and Debiasing for Detectors Read Out Up-the-Ramp", PASP 136, 045004.
- Brandt 2024, "Likelihood-Based Jump Detection and Cosmic Ray Rejection for Detectors Read Out Up-the-Ramp", PASP 136, 045005.
- Brink et al. 2013, "Using machine learning for discovery in synoptic survey imaging data", MNRAS 435, 1047.
- Deming et al. 2013, "Infrared Transmission Spectroscopy of the Exoplanets HD 209458b and XO-1b Using the Wide Field Camera-3 on the Hubble Space Telescope", ApJ 774, 95.
- Deming et al. 2015, "Spitzer Secondary Eclipses of the Dense, Modestly-irradiated, Giant Exoplanet HAT-P-20b Using Pixel-level Decorrelation", ApJ 805, 132.
- Efron 2004, "Large-Scale Simultaneous Hypothesis Testing: The Choice of a Null Hypothesis", J. Am. Stat. Assoc. 99, 96.
- Euclid Collaboration: Walmsley et al. 2026, "Euclid Quick Data Release (Q1). XXVI. The Strong Lensing Discovery Engine A – System overview and first lens sample", A&A 711, A26 (arXiv:2503.15324).
- Giles & Walkowicz 2019, "Systematic serendipity: a test of unsupervised machine learning as a method for anomaly detection", MNRAS 484, 834.
- Goldstein et al. 2015, "Automated Transient Identification in the Dark Energy Survey", AJ 150, 82.
- Graham et al. 2013, "Using conditional entropy to identify periodicity", MNRAS 434, 2629.
- Hayat et al. 2021, "Self-supervised Representation Learning for Astronomical Images", ApJL 911, L33.
- Heinze, Metchev & Trollo 2015, "Digital Tracking Observations Can Discover Asteroids 10 Times Fainter Than Conventional Searches", AJ 150, 125.
- Holler et al. 2018, "Solar system science with the Wide-Field Infrared Survey Telescope", JATIS 4, 034003.
- Holman et al. 2018, "HelioLinC: A Novel Approach to the Minor Planet Linking Problem", AJ 156, 135.
- Hwang et al. 2020, "Varstrometry for Off-nucleus and Dual Subkiloparsec AGN (VODKA): Methodology and Initial Results with Gaia DR2", ApJ 888, 73.
- Kovács, Bakos & Noyes 2005, "A trend filtering algorithm for wide-field variability surveys", MNRAS 356, 557.
- Kruk et al. 2022, "Hubble Asteroid Hunter. I. Identifying asteroid trails in Hubble Space Telescope images", A&A 661, A85.
- Lanusse et al. 2018, "CMU DeepLens: deep learning for automatic image-based galaxy–galaxy strong lens finding", MNRAS 473, 3895.
- Liu, Ting & Zhou 2008, "Isolation Forest", IEEE International Conference on Data Mining, 413.
- Lochner & Bassett 2021, "Astronomaly: Personalised active anomaly detection in astronomical data", Astronomy and Computing 36, 100481.
- Luger et al. 2016, "EVEREST: Pixel Level Decorrelation of K2 Light Curves", AJ 152, 100.
- Miller et al. 2001, "Controlling the False-Discovery Rate in Astrophysical Data Analysis", AJ 122, 3492.
- Mortlock et al. 2012, "Probabilistic selection of high-redshift quasars", MNRAS 419, 390.
- Nir, Zackay & Ofek 2018, "Optimal and Efficient Streak Detection in Astronomical Images", AJ 156, 229.
- OpenUniverse collaboration 2025, "OpenUniverse2024: A shared, simulated view of the sky for the next generation of cosmological surveys", MNRAS 544, 3799 (arXiv:2501.05632).
- Padmanabhan et al. 2008, "An Improved Photometric Calibration of the Sloan Digital Sky Survey Imaging Data", ApJ 674, 1217.
- Rest et al. 2005, "Light echoes from ancient supernovae in the Large Magellanic Cloud", Nature 438, 1132.
- Richards et al. 2011, "On Machine-learned Classification of Variable Stars with Sparse and Noisy Time-series Data", ApJ 733, 10.
- Skrzypek et al. 2015, "Photometric brown-dwarf classification. I.", A&A 574, A78.
- Sokolovsky et al. 2017, "Comparative performance of selected variability detection techniques in photometric time series data", MNRAS 464, 274.
- Stein et al. 2022, "Mining for Strong Gravitational Lenses with Self-supervised Learning", ApJ 932, 107.
- Stetson 1996, "On the Automatic Determination of Light-Curve Parameters for Cepheid Variables", PASP 108, 851.
- Storey-Fisher et al. 2021, "Anomaly detection in Hyper Suprime-Cam galaxy images with generative adversarial networks", MNRAS 508, 2946.
- Tamuz, Mazeh & Zucker 2005, "Correcting systematic effects in a large set of photometric light curves", MNRAS 356, 1466.
- Troxel et al. 2023, "A joint Roman Space Telescope and Rubin Observatory synthetic wide-field imaging survey", MNRAS 522, 2801.
- VanderPlas & Ivezić 2015, "Periodograms for Multiband Astronomical Time Series", ApJ 812, 18.
- Villarroel et al. 2020, "The Vanishing and Appearing Sources during a Century of Observations Project. I. USNO Objects Missing in Modern Sky Surveys and Follow-up Observations of a 'Missing Star'", AJ 159, 8.
- Walmsley et al. 2022, "Practical galaxy morphology tools from deep supervised representation learning", MNRAS 513, 1581.
- Walmsley et al. 2023, "Zoobot: Adaptable Deep Learning Models for Galaxy Morphology", Journal of Open Source Software 8, 5312.
- Wang et al. 2016, "A Causal, Data-driven Approach to Modeling the Kepler Data", PASP 128, 094503.
- Wedig et al. 2025, "The Roman View of Strong Gravitational Lenses", arXiv:2506.03390.
- Weiner, Serjeant & Sedgwick 2020, "Predictions for Strong-lens Detections with the Nancy Grace Roman Space Telescope", RNAAS 4, 190.
- Welch & Stetson 1993, "Robust variable star detection techniques suitable for automated searches: new results for NGC 1866", AJ 105, 1813.
- Whidden et al. 2019, "Fast Algorithms for Slow Moving Asteroids: Constraints on the Distribution of Kuiper Belt Objects", AJ 157, 119.
- Zackay, Ofek & Gal-Yam 2016, "Proper Image Subtraction—Optimal Transient Detection, Photometry, and Hypothesis Testing", ApJ 830, 27.

## 10. Review record

The first draft was reviewed on 1 January 2027 in two independent passes, and the file was revised.

**Reference check.** All 43 references in the first draft were checked against journal and preprint records. One carried the title of a different paper (Belokurov et al. 2017) and was corrected. Two preprints now have journal references. Ten references added during revision were checked the same way. The Bonanos et al. volume and page, and the Wedig et al. entry, rest on a single lookup each.

**Astronomy and ML review.** Eighteen findings, all accepted. The main changes:

| Change | Why |
| --- | --- |
| The watcher maps repeats by footprint | The first design reused the pointing-centre query that caused the miss |
| "31 visits" became "31 exposures in about 12 epochs" | Exposures come in groups minutes apart; checked against exposure times |
| Method A gained a calibration step, a shuffled-epoch control and a power estimate | In a mosaic every exposure puts a star on different pixels |
| Colour consistency became a feature inside method A | No dataset fits it as a method of its own |
| The jump-flag search became a rate measurement | The flag has no time, sign or size, so it cannot produce candidates |
| The moving-object pilot moved to program 1083 | It lies on the ecliptic; the deep field is 18° away |
| Afterimages, snowballs and other detector artefacts are named, with a two-exposure rule | They imitate single-appearance sources and moving objects |
| Three new verification tracks instead of one | The current protocol needs a period and eight time blocks |
| Neural-network training was removed; two papers were replaced | It does not fit 1.5 CPUs and 2 GiB, and no labelled Roman data exists |
| Three papers were re-scoped and six added | Several were applied beyond what they support |
| Work sizes and the order of next steps were revised | Sizes contradicted their own definitions; cheap checks now come before downloads |
