# Roman LMC search for isolated brightenings and flux-state changes

14 December 2026 · Dataset M, PID 1018 · F146

The search localized one apparent flux-state change on WFI09 source 5440. It is the rise of the previously cataloged RRab star **OGLE-LMC-RRLYR-12010**. No isolated symmetric brightening passed the full photometric screen. The search produced **zero novel candidates**. The localized RR Lyrae is a useful control for distinguishing a sharp pulsation from a one-off change.

The separate [WFI08 wing-fit study of WFI09-180283](WFI09-180283/wing-followup/README.md) remains at `TIER_3_EXPLORATORY`. It attributes all 470 failed WFI08 predecessor checks to ramp-jump flags and retains the aperture because the wing fits attenuated injections and worsened the held-out RMS. Source 180283 did not enter the new nonperiodic shortlist.

## Search scope and disposition

We scanned stored light curves from WFI01 cadence and the WFI09 development, holdout, and fresh patches. The photometry inputs are from the checksummed archive at `outputs/roman-lmc-class-search/20261212T112900Z/`. We used the matching native-pixel archive to vet the strongest signal. No Roman exposures were downloaded.

| Patch | Stored patch-source entries | Eligible in at least one window | Discovery triggers across both classes |
| --- | ---: | ---: | ---: |
| WFI01 cadence | 1,783 | 168 | 5 |
| WFI09 development | 8,047 | 735 | 6 |
| WFI09 holdout | 8,189 | 756 | 6 |
| WFI09 fresh | 8,017 | 885 | 0 |
| Total | 26,036 | 2,544 | 17 |

| Search class | Discovery triggers | Passed the other time bins and rival-model checks | Localized with both PSFs | Novel |
| --- | ---: | ---: | ---: | ---: |
| Isolated symmetric brightening | 7 | 0 | 0 | 0 |
| Sustained brightening or fading within a window | 10 | 1 | 1 | 0 |

Six triggers lacked adequate validation coverage. Ten lost to a periodic rival. Counts refer to fits by class and observing window, so one star can contribute multiple triggers.

### Frozen method

- Split windows at gaps longer than 12 minutes. Require at least 15 six-minute bins, valid DQ on the target, an unsaturated source, sufficient cadence coverage, and exclude frames where 20% or more of the comparison stars show a same-sign excursion. The input contains a common-mode corrected light curve. We used the larger of its formal bin error and the robust adjacent-difference error with a 0.3% floor.
- Search point-source/point-lens peak shapes with fixed impact parameter and 12–49 minute FWHM. The peak amplitude is free. This is a template for short symmetric brightenings in one band. Physical microlensing classification needs stronger evidence, including extended baseline and checks against chromatic and recurrent variability. [Point-lens model and classification](https://iopscience.iop.org/article/10.3847/1538-3881/abd6cc) · [Multi-year LMC microlensing survey](https://iopscience.iop.org/article/10.3847/1538-4365/ad452e)
- Search smooth step templates with 0.18 and 0.32 hour transition-width parameters, with data on both sides of the change. Interleaved six-minute bins use disjoint visits. A discovery score requires S/N of at least 7 and validation requires at least 5, with amplitude agreement within a factor of two. Fit a linear baseline and periodic rivals on discovery bins and require the event to reduce validation χ² by at least 10 and 4, respectively.
- Use the existing two-PSF high-minus-low pixel vetting and a 0.45 px apparent dipole limit. This checks the origin on the detector. Temporally adjacent bins, shared pixels, and the single F146 band limit independent physical classification.

## Localized RR Lyrae control

WFI09 holdout source **5440** (ICRS 80.13034856°, −69.18723273°) brightened during the 30 November window. The step yielded a **48.57%** validation flux change and an apparent dipole of **0.054–0.060 px** across two PSFs. Target contrast S/N was **52.3 and 57.7** in separate PSF reductions of the same 14 low and 14 high visits. The midpoint of the nearest Roman visit was **03:54:24 UTC**.

The archived catalog association puts OGLE-LMC-RRLYR-12010 **0.139″** away and Gaia DR3 variable `4658274288944576128` **0.077″** away. The OGLE RRab table gives **0.4138985 days (9.933564 h)**. A six-harmonic I-band template from 723 OGLE measurements, evaluated at the published period, improved χ² from **299.30** for the step to **135.03** on the same **19 withheld Roman bins**. The scale, local trend, and phase offset were fitted on the other 20 Roman bins. The result supports the cataloged pulsation. The F146 window spans about **41% of one published cycle**, and the optical waveform leaves measurable residuals in F146. [OGLE RR Lyrae catalog](https://ogle.astrouw.edu.pl/ogle/ogle4/OCVS/lmc/rrlyr/) · [OGLE I-band time series](https://ogle.astrouw.edu.pl/ogle/ogle4/OCVS/lmc/rrlyr/phot/I/OGLE-LMC-RRLYR-12010.dat)

## Injection and null diagnostics

These are **light-curve injections into archived measurements** on WFI09 development stars. They test the photometric screen. Native-pixel sensitivity, survey completeness, and the population false-alert rate remain uncalibrated. Rise times and host stars vary between depth groups, so the counts do not establish a monotonic recovery curve.

| Search class | 5% recovery | 10% recovery | 20% recovery | Block-permuted passes |
| --- | ---: | ---: | ---: | ---: |
| Symmetric brightening | 14 / 36 | 29 / 36 | 28 / 36 | 0 / 36 |
| Flux-state change | 28 / 36 | 35 / 36 | 36 / 36 | 0 / 36 |

The known RRab demonstrates why a sinusoid-only periodic veto is insufficient when a window covers a fraction of an asymmetric stellar cycle. Stronger vetting would require a catalog and asymmetric periodic templates. These controls support the pilot and its observed no-discovery result.

## Reproduction and audit

The scan archive is `outputs/roman-lmc-nonperiodic/20261214T093621Z/`. It contains `search_plan.json`, `summary.json`, `alerts.json`, `native_vetting.json`, `injection_and_null_trials.csv`, and `progress.sqlite3`. Use `outputs/roman-lmc-nonperiodic/ogle-control-20261214T093921Z/` for the catalog receipt, held-out model comparison and its SQLite log. Both manifests and ledgers passed integrity checks.

The Docker runner uses the existing pinned science image with 1.5 CPUs, a 2 GiB memory and swap ceiling, one numerical thread, read-only archive mounts and no network. The control replay uses the named scan above and the pre-staged OGLE catalog files under `tmp/roman-lmc-nonperiodic/ogle-12010/` with their SHA-256 manifest. Only public optical catalog and time-series records were retrieved for that control.

```bash
bash scripts/run_roman_lmc_nonperiodic.sh scan
bash scripts/run_roman_lmc_nonperiodic.sh control
```
