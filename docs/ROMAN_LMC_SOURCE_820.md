# WFI01 source 820 classification follow-up

Source 820 is at ICRS `(80.37408444°, −69.53226685°)` in the WFI01 cadence patch. The [stellar search](ROMAN_LMC_STELLAR_SEARCH.md) measured a 1.59096-hour photometric period and found similar amplitudes in separate November observing blocks. This follow-up used only cached Roman data.

## Dataset Q coverage

The offline inventory checked 203 cached science cutout files from 67 distinct official Dataset Q products. The WCS and retained array bounds put source 820 inside 21 distinct F146 exposures, represented by 63 copies across the cadence and repeat archives. The seven other filters have cached pixels for other targets. None has retained pixels at source 820. The 21 F146 cutouts omit the absolute photometric conversion fields in their cutout provenance. No two-band color was available from the cached data.

## Timing test

The test fixed the photometric period at 1.59096 hours, corresponding to 3.18192 hours for a binary with alternating minima. The two useful Dataset M blocks had 110 and 61 archived weighted-aperture measurements. Each block has its own phase zero because the intervening gap leaves the absolute cycle count uncertain.

The equal-minima model uses the photometric fundamental and its first harmonic. The longer-period fit adds the orbital fundamental and third harmonic, which can distinguish consecutive minima and other differences between the two halves. Both models use the same time-segment offsets and robust point-to-point noise floor. Positive `ΔBIC` (orbital minus equal-minima model) favors the simpler waveform. The localized depth test permits the minima to differ within a Gaussian profile centered on the fitted trough. Errors include residual variance inflation. Each block contains very few independent minima, so the visit-level errors and the dependence on leaving out one whole cycle are more informative than interpreting a small-cluster residual resample literally.

| Block | Aperture visits | Sampled even / odd minima | Odd minus even depth (pp) | Orbital minus equal-minima ΔBIC |
| --- | ---: | ---: | ---: | ---: |
| Nov 17 | 110 | 2 / 2 | +0.95 ± 0.66 | +15.12 |
| Nov 29–30 | 61 | 1 / 1 | +0.56 ± 1.18 | +15.03 |

The extraction that fits the full native PSF scene yielded median reduced χ² of roughly 341 and 337 in the two blocks. Its scatter and odd–even uncertainty were far larger than those of the archived weighted aperture. It supplies a check on the limitations of the crowded-field scene fit.

Allowing the archived aperture periods to vary to the previous per-block estimates of 1.611 and 1.556 hours gave differences of **+0.98 ± 0.66 pp** and **+0.49 ± 1.15 pp**. The BIC differences remained positive at +13.77 and +15.55. The aperture results therefore favor the shorter repeating waveform for both period choices.

The second offline extraction fitted three nearby stars at 8.83–12.55 pixels and measured a neighbor-subtracted weighted aperture. It retained 103 and 60 visits, with residual point-to-point scatter of 15.0% and 17.2%. At the locked period its local odd–even contrasts were +10.79 ± 8.53 pp and −9.38 ± 9.90 pp. The sign labels are local to each epoch. These noisy measurements provide no repeatable confirmation of alternating minima. The stable archived aperture is the more precise test for this source.

The result supports a short-period variable with a nearly repeating 1.59-hour waveform. Pulsation remains plausible and a binary with two similar minima remains viable. The available single-filter pixels and six well-sampled minima across both blocks leave the physical class open.

The [later Dataset Q color run](ROMAN_LMC_SOURCE_820_COLORS.md) confirmed all eight footprints and obtained qualified photometry in four bands. The blue slope disfavors a cool eclipsing pair. Pulsation remains the leading interpretation, with a warmer binary still possible.

An [independent Dataset M timing run](ROMAN_LMC_SOURCE_820_INDEPENDENT.md) measured the same signal with 114 new usable WFI01 visits spanning 15.55 hours. The 1.59-hour semi-amplitude was 4.16 ± 0.27 percentage points. At twice the period, the odd–even depth difference was −0.76 ± 0.93 percentage points and the extra orbital terms were disfavored by ΔBIC of +16.94.

## Reproduce

```bash
first="$(date -u +%Y%m%dT%H%M%SZ)"
bash scripts/run_roman_lmc_source_820.sh "$first"
second="$(date -u +%Y%m%dT%H%M%SZ)"
bash scripts/run_roman_lmc_source_820.sh "$second" aperture-check "$first"
```

The runner uses the certified image, 1.5 CPUs, 2 GiB memory and memory plus swap, one numerical thread, read-only science mounts, and `--network none`. Both stages append to the sweep SQLite ledger. SQLite runs 75 and 76 succeeded. Their archives are in `/Volumes/RomanSweep/archives/source-820/20261212T023721Z/` and `/Volumes/RomanSweep/archives/source-820/20261212T024207Z/`. The reports, per-visit measurements, and SQLite snapshots passed their SHA-256 manifests, and both database snapshots passed `PRAGMA integrity_check`.
