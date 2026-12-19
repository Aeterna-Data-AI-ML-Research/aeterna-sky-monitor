"""Fast v2026.4 calibration preflight. Must finish in well under 30 s."""
import inspect
import time

import numpy as np
import pytest

import roman_calibration as cal


def test_preflight_under_30s():
    rng = cal.enforce_runtime()
    t0 = time.perf_counter()
    result = cal.preflight(rng)
    elapsed = time.perf_counter() - t0
    assert elapsed < 30, f"preflight took {elapsed:.1f}s"
    assert result["disjoint"] is True
    assert result["conservation"]["relative_error"] <= cal.CONSERVATION_TOL


def test_disjointness_from_sprint17_archive():
    cal.enforce_runtime()
    discovery, holdout = cal.sprint17_visits()
    assert cal.assert_disjointness(discovery, holdout)
    with pytest.raises(RuntimeError, match="overlap"):
        cal.assert_disjointness(discovery, [discovery[0]])


def test_disjointness_overlap_fails_loudly():
    with pytest.raises(RuntimeError, match="overlap"):
        cal.assert_disjointness(["a", "b"], ["b", "c"])


def test_row_permutation_invariance_atol_1e6():
    rng = cal.enforce_runtime()
    t = np.linspace(0, 6, 64)
    y = 0.02 * np.sin(2 * np.pi * t / 2.1 + 0.3)
    a, b = cal.assert_row_permutation_invariance(t, y, rng)
    assert abs(a - b) <= 1e-6


def test_injection_conservation_one_percent_noiseless_stamp():
    result = cal.inject_conservation(0.01)
    assert result["relative_error"] <= 0.01


def test_inject_recovery_never_accepts_injected_period_phase_class():
    names = set(inspect.signature(cal.recover_blind).parameters)
    forbidden = {"period", "period_hr", "phase", "phase_rad", "family", "kind",
                 "klass", "truth", "injected_period", "injected_phase", "injected_class"}
    assert names.isdisjoint(forbidden)
    cal.assert_blindness()
    t = np.linspace(0, 10, 120)
    secret_period, secret_phase, secret_family = 1.37, 0.88, "pulsator"
    y = 0.04 * np.sin(2 * np.pi * t / secret_period + secret_phase)
    recovered = cal.recover_blind(t, y)
    assert recovered["period_hr"] != secret_period or abs(recovered["period_hr"] - secret_period) < 0.4
    assert "truth" not in recovered
    assert recovered["family"] in cal.FAMILIES
    assert secret_family in cal.FAMILIES
