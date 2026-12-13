"""Sprint A4 flare estimator and unmodified-detector rate veto."""
import numpy as np

from roman_lmc_class_a2 import (
    FLARE_HALF_WIDTHS, binned_scatter, continuous_groups, quiet_flare_noise,
)
from roman_lmc_class_a3 import Ensemble as A3Ensemble
from roman_lmc_class_scoring import mad


def quiet_noise(t, flux, peak, width):
    distance = abs(t - t[peak])
    outside = distance > 2.5 * width
    if outside.sum() >= 12:
        primary = quiet_flare_noise(t, flux, t[peak], width)
        return (*primary, 'a2_out_of_window') if primary is not None else None
    # Width is a half-width. Work in signed flux so reverse uses the original upper tail.
    core = np.flatnonzero(distance <= 2 * width)
    core = core[np.argsort(distance[core], kind='stable')[:int(.35 * len(t))]]
    remaining = np.setdiff1d(np.arange(len(t)), core)
    ranked = np.argsort(flux[remaining], kind='stable')
    selected = np.sort(remaining[ranked[:int(.60 * len(remaining))]])
    if len(selected) < 3:
        return None
    binned = binned_scatter(t[selected], flux[selected])
    sigma = mad(flux[selected])
    if binned is None or sigma <= 0:
        return None
    return float(np.median(flux[selected])), sigma, binned[0], 'signed_60pct_fallback'


def rate_veto(counts):
    totals, positive, negative = counts
    usable = totals > 0
    rates = np.divide([positive, negative], totals, out=np.zeros((2, *totals.shape)), where=usable)
    flags = np.zeros_like(rates, dtype=bool)
    calibration = []
    for detector, covered in enumerate(usable):
        for sign in range(2):
            sample = rates[sign, detector, covered]
            median = float(np.median(sample))
            robust_mad = float(1.4826 * np.median(abs(sample - median)))
            threshold = max(median + 5.0 * robust_mad, .025)
            flags[sign, detector] = covered & (rates[sign, detector] > threshold)
            calibration.append(dict(detector_index=detector, sign=('positive', 'reversed')[sign],
                                    median=median, mad=robust_mad, threshold=threshold))
    return flags, calibration


class Ensemble(A3Ensemble):
    def __init__(self, archive):
        super().__init__(archive)
        self.flags, self.calibration = rate_veto(self.counts)

    def audit(self):
        previous = super().audit()
        visits = (self.counts[0] > 0).sum(axis=1)
        flagged = self.flags.any(axis=0).sum(axis=1)
        previous.update(
            unique_detector_visits=int(visits.sum()),
            unique_flagged_detector_visits=int(flagged.sum()),
            flagged_visits_fraction=float(flagged.sum() / visits.sum()),
            rates_by_detector={str(d): dict(usable_visits=int(visits[i]), flagged=int(flagged[i]),
                                           fraction=float(flagged[i] / visits[i]),
                                           calibration=[r for r in self.calibration if r['detector_index'] == i])
                               for i, d in enumerate(self.detectors)},
        )
        return previous


def flare_screen(t, visits, flux, flags):
    best = dict(pre_common_mode=None, post_common_mode=None)
    maximum = np.flatnonzero((flux[1:-1] >= flux[:-2]) & (flux[1:-1] >= flux[2:])) + 1
    for peak in maximum[flux[maximum] > np.median(flux)]:
        for width in FLARE_HALF_WIDTHS:
            near = abs(t - t[peak]) <= width
            if near.sum() < 4:
                continue
            quiet = quiet_noise(t, flux, peak, width)
            if quiet is None:
                continue
            center, sigma, scatter, estimator = quiet
            contrast = flux[peak] - center
            if contrast <= max(4.5 * sigma, 3 * scatter):
                continue
            for group in continuous_groups(t, visits, near & (flux - center > 2.5 * sigma)):
                if len(group) < 4 or peak not in group:
                    continue
                score = float(np.partition((flux[group] - center) / sigma, -2)[-2])
                if score <= 4.5:
                    continue
                event = dict(start=int(group[0]), stop=int(group[-1] + 1), peak_index=int(peak),
                             peak_time=float(t[peak]), peak_snr=contrast / sigma, lofo_peak_snr=score,
                             contiguous_frames=len(group), sigma_quiet=sigma, quiet_binned_scatter=scatter,
                             window_half_width_h=width, score=score, passed=True, quiet_estimator=estimator)
                for stage in ('pre_common_mode', 'post_common_mode'):
                    if stage == 'post_common_mode' and flags[peak]:
                        continue
                    if best[stage] is None or score > best[stage]['score']:
                        best[stage] = event
    return best
