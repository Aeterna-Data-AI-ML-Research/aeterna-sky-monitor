"""Harness fixes from the 30c34c4 forensic audit. Synthetic series only."""
import inspect

import numpy as np
import pytest

import roman_calibration as cal


def _series(period=4.2, amp=0.22, n=200, span=20.0):
    t = np.linspace(0.0, span, n)
    y = 1.0 + amp * np.sin(2 * np.pi * t / period)
    return t, y


def test_detect_blind_is_train_only():
    t, y = _series()
    train = cal.chronological_split(t)
    poisoned = y.copy()
    poisoned[~train] = 99.0
    a = cal.detect_blind(t[train], y[train])
    b = cal.detect_blind(t[train], poisoned[train])
    assert len(t[train]) == int(train.sum())
    assert abs(a["period_hr"] - b["period_hr"]) < 1e-9
    with pytest.raises(RuntimeError, match="train occupied_blocks"):
        short_t = np.linspace(0, 2, 20)
        cal.stage2_from_extracted(short_t, np.sin(short_t))


def test_stage2_never_searches_holdout():
    t, y = _series()
    train = cal.chronological_split(t)
    n_train, n_hold = cal.split_occupied_blocks(t, train)
    assert n_train >= 8 and n_hold >= 8
    detected = cal.stage2_from_extracted(t, y)
    assert "train_mask" in detected
    assert int(detected["train_mask"].sum()) == int(train.sum())
    names = set(inspect.signature(cal.detect_blind).parameters)
    assert names.isdisjoint(cal.FORBIDDEN_DETECT_ARGS)


def test_periodogram_alias_weights_are_not_stubs():
    t, y = _series(period=4.2, amp=0.22)
    train = cal.chronological_split(t)
    rows = cal.periodogram_alias_hypotheses(t[train], y[train], 4.2)
    assert abs(sum(r["primary_weight"] for r in rows) - 1.0) <= 1e-6
    primary = max(r["primary_weight"] for r in rows)
    assert primary != 0.96 and primary != 0.55
    best = min(rows, key=lambda r: abs(r["period_hr"] - 4.2))
    assert abs(best["period_hr"] - 4.2) / 4.2 < 0.05
    assert primary >= 0.95


def test_measure_localization_uses_aperture_flux_weights():
    psf = cal.gaussian_psf(21)
    stamps = np.tile(100.0 * psf, (32, 1, 1))
    t = np.linspace(0, 16, 32)
    signal = 0.2 * np.sin(2 * np.pi * t / 4.2)
    for i, s in enumerate(signal):
        stamps[i] = stamps[i] + (s * 100.0) * psf
    dq = np.zeros(stamps.shape, np.uint32)
    loc = cal.measure_localization(stamps, dq)
    assert loc["offset_px"] < 0.10
    src = inspect.getsource(cal.measure_localization)
    assert "extract_series" in src
    assert "nansum(np.clip(frame, 0, None))" not in src


def test_null_trial_rejects_missing_stamps():
    rng = np.random.default_rng(0)
    host = dict(name="no-stamp", t=np.linspace(0, 16, 40), y=np.ones(40), stamp=None, dq=None)
    with pytest.raises(RuntimeError, match="stamp cube"):
        cal.run_null_trial(host, rng, cal.trial_dir("null-missing"))


def test_detect_blind_window_is_point_four_to_min_16_or_0p9_span():
    t = np.linspace(0.0, 20.0, 120)
    pmin, pmax = cal.period_search_window(t)
    assert pmin == 0.4
    assert abs(pmax - min(16.0, 0.9 * 20.0)) < 1e-12
    t_short = np.linspace(0.0, 10.0, 80)
    _, pmax_short = cal.period_search_window(t_short)
    assert abs(pmax_short - 9.0) < 1e-12
    src = inspect.getsource(cal.sine_search) + inspect.getsource(cal.detect_blind)
    assert "period_search_window" in src
    assert "0.8 *" not in inspect.getsource(cal.sine_search)


def test_waveforms_split_contact_and_detached():
    t = np.linspace(0, 16, 200)
    rng = np.random.default_rng(1)
    contact = cal.waveform("EB_contact", t, 4.2, 0.22, 0.0, rng)
    detached = cal.waveform("EB_detached", t, 2.0, 0.22, 0.0, rng)
    assert contact.min() < -0.1
    assert float(np.mean(contact < -0.05)) > 0.3
    assert float(np.mean(detached < -0.05)) < 0.3
    assert cal.family_periods("EB_contact") == cal.EB_CONTACT_PERIOD_HR
    assert cal.family_periods("EB_detached") == cal.EB_DETACHED_PERIOD_HR
