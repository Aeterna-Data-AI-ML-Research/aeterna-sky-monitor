# A Short Brightness Cycle on Two Roman Detectors

**Moran Zavdi** · Independent Researcher, Tel Aviv, Israel · ORCID [0009-0006-0494-9741](https://orcid.org/0009-0006-0494-9741)

**Keywords** · Variable stars — Large Magellanic Cloud — Space telescopes — Time series analysis — Photometry

## Abstract

WFI09-180283 brightens and fades by about 2.2% on either side of its mean flux. Roman recorded similar cycles on WFI08 and WFI09 about twelve days apart. The later observations place the changing light close to the target. Gaps in the earlier detector history, uncertainty about light from neighboring stars and several possible cycle counts leave this source Unverified under v2026.4, parked in SQLite.

## 1. What repeated?

Roman observed this field through the F146 filter during commissioning program 1018. The two detectors sampled the field at different times. Separate fits give the following periods and semiamplitudes, the size of the change from the mean to the peak.

| Detector | Usable visits | Period (hours) | Semiamplitude |
| --- | ---: | ---: | ---: |
| WFI08 | 129 of 216 | 1.6922 ± 0.0195 | 2.32 ± 0.12% |
| WFI09 | 569 of 579 | 1.6814 ± 0.0031 | 2.19 ± 0.10% |

Of the 569 WFI09 measurements, 434 belonged to the initial search and 135 were held out. These sets interleave within the same observing window. The fixed waveform repeated on 93 held-out visits with clean histories at a trial period of 1.68085 hours (adjusted p = 0.000061). WFI08 offers a separate epoch, but too few visits there pass the same history check.

## 2. Where did the light change?

Subtracting the faint phases from the bright phases placed the changing light 0.033 ± 0.034 pixels from the target on WFI09. The WFI08 offset was 0.188 ± 0.082 pixels. Neither measurement showed a significant displacement toward a bright neighbor. The WFI08 result depends on how the center is measured, and a comparison against matched stars remains open.

The team also fitted the outer light of the target and its neighbors to test contamination. Using only the target’s wings recovered just 29–35% of an injected signal. The adopted aperture gave a smaller error on the same 52 withheld WFI08 measurements. Both neighbors’ conservative leakage limits still exceed the 0.219 percentage-point allowance on that detector.

## 3. Why the detector history matters

A jump in the sequence of detector reads can leave an exposure flagged for review. One flagged earlier exposure can affect several later measurements because the audit looks back 30 minutes at the same pixels. All 470 failed WFI08 predecessor checks included a ramp-jump flag. The audit found no saturation or persistence flags on the inspected pixels.

| Detector | Verified earlier checks | Visits with complete clean history |
| --- | ---: | ---: |
| WFI08 | 1,419 / 1,889 | 4 / 129 |
| WFI09 | 7,359 / 7,510 | 434 / 569 |
| Combined | 8,778 / 9,399 | 438 / 698 |

Combined coverage was 93.4%, below the required 95%. Restricting the WFI09 test to clean histories moved the leading period’s weight by 5.3 percentage points, above the 2-point limit. The flags alone do not establish what caused the brightness cycle.

## 4. Which period connects the two epochs?

Several whole numbers of cycles fit the gap. Each row below is a possible period, or alias, that received at least 10% weight in one of the tests. The Gaussian-process weights are conditional on the tested periods, noise model and pixel selection. They do not measure the probability of discovery.

| Alias center (hours) | Primary weight | Strict pixel mask |
| --- | ---: | ---: |
| 1.68448 | 85.21% | 9.45% |
| 1.67514 | 14.12% | 30.34% |
| 1.66590 | 0.01% | 39.43% |
| 1.65676 | <0.01% | 19.24% |

The leading period changes when more pixels near the neighbors are masked. A third observing window could distinguish these possibilities by testing the [frozen phase predictions](../../../research/roman-lmc-classes/WFI09-180283/review/preregistration/WFI09-180283_20261212T142034Z.json) without refitting them.

## 5. Catalogs and interpretation

Across 25 checks, no known variable lay within 2 arcseconds. A general catalog source is 0.847 arcseconds away. The wider 5-arcsecond search found no match at the trial period or twice that period. Catalog coverage alone cannot establish novelty.

The [alternating-cycle and color tests](../../../research/roman-lmc-classes/WFI09-180283/README.md) disfavor strongly unequal alternating minima. Pulsation, rotation and a binary with nearly equal minima remain possible. The measured F062 − F184 color of −0.529 ± 0.426 AB magnitudes does not distinguish them.

## 6. Verification record

The v2026.4 regrade (`20261219T131127Z-v20264-regrade-WFI09-180283`) records **UNVERIFIED**, parked in SQLite until core stages 1–4 have sufficient data. Stage 1 is UNAVAILABLE because archived predecessor checks do not establish 30-minute clean history, especially on WFI08. Stage 2 is PASS_SINGLE_EPOCH. Stages 3 and 4 WARN. Stage 6 PASS. Classification remains UNCLASSIFIED. The archived [v2026.2.2 receipt](files/gate_receipt.json) for run `20261214T002824Z` is retained and was not rewritten. The [wing-fit follow-up](../../../research/roman-lmc-classes/WFI09-180283/wing-followup/README.md) explains why aperture measurements were retained.
