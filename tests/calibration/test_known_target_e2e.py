"""True pixel-to-identification canary for OGLE-LMC-RRLYR-12010 / wfi09-holdout-5440."""
import inspect

import numpy as np
import pytest

import roman_calibration as cal
import roman_known_target_e2e as e2e
from roman_verification import STAGES

PASSING = {"PASS", "PASS_SINGLE_EPOCH"}


def test_e2e_never_uses_passing_package_or_stub_weights():
    src = inspect.getsource(e2e)
    assert "passing_v20264_package(" not in src
    assert "primary_weight=.96" not in src
    assert "primary_weight=0.96" not in src
    names = set(inspect.signature(e2e.extract_target).parameters)
    assert names.isdisjoint(cal.FORBIDDEN_DETECT_ARGS)
    names = set(inspect.signature(e2e.search_and_stage2).parameters)
    assert names.isdisjoint(cal.FORBIDDEN_DETECT_ARGS)
    names = set(inspect.signature(e2e.measure_stage3).parameters)
    assert names.isdisjoint(cal.FORBIDDEN_DETECT_ARGS)
    e2e.assert_blind_signatures()
    src_search = inspect.getsource(e2e.search_and_stage2)
    assert "ogle" not in src_search.lower()
    assert "published" not in src_search.lower()


def test_period_match_allows_p_half_and_double():
    published = 9.933564
    assert e2e.period_family_match(published, published)["matched"]
    assert e2e.period_family_match(published / 2, published)["family"] == "P/2"
    assert e2e.period_family_match(2 * published, published)["family"] == "2P"
    assert e2e.period_family_match(published * 1.009, published)["matched"]
    assert not e2e.period_family_match(published * 1.02, published)["matched"]


def test_ogle_period_is_loaded_only_after_verify_helper():
    names = set(inspect.signature(e2e.ogle_period_after_verify).parameters)
    assert "detected" not in names
    src = inspect.getsource(e2e.verify_main)
    assert src.index("run_verify_path") < src.index("ogle_period_after_verify")


def test_inventory_crashes_if_snapshot_missing(tmp_path, monkeypatch):
    monkeypatch.setattr(e2e, "SNAPSHOT", tmp_path / "missing.npz")
    with pytest.raises(RuntimeError, match="missing 8-frame snapshot"):
        e2e.inventory()


def test_discovery_period_window_uses_span():
    t = np.linspace(0, 20, 40)
    pmin, pmax, span = e2e.discovery_period_window(t)
    assert pmin == 0.4
    assert span == pytest.approx(20.0)
    assert pmax == pytest.approx(min(24.0, 0.9 * 20.0))


def test_cutouts_occupancy_and_receipt():
    path = e2e.CUTOUTS_NPZ
    assert path.is_file(), "run scripts/run_known_target_e2e.sh acquire before this test"
    assert path.stat().st_size <= e2e.RETAIN_BYTES
    with np.load(path) as blob:
        t = np.asarray(blob["t"], float)
        data = np.asarray(blob["data"])
        dq = np.asarray(blob["dq"])
    assert data.ndim == 3 and data.shape[1:] == (21, 21)
    assert dq.shape == data.shape
    train, n_disc, n_hold = e2e.occupancy_split(t)
    assert n_disc >= 12 and n_hold >= 12
    assert int(train.sum()) >= 12 and int((~train).sum()) >= 12
    pmin, pmax, span = e2e.discovery_period_window(t[train])
    assert pmin == 0.4
    assert pmax == min(24.0, 0.9 * span)
    receipt = e2e.OUT / "verified" / "gate_receipt.json"
    assert receipt.is_file(), "run scripts/run_known_target_e2e.sh verify before this test"
    payload = cal.load(receipt)
    got = {k: payload[k]["status"] for k in STAGES}
    assert all(got[k] in PASSING for k in STAGES[:6])
    assert got["stage_6_catalog_novelty"] == "FAIL"
    assert payload["candidate_id"] == "OGLE-LMC-RRLYR-12010"
    assert payload["stage_7_decision"]["tier"] == "TIER_4_REJECTED"
    result = cal.load(e2e.OUT / "e2e.json")
    assert result["period"]["matched"]
    assert result["period"]["family"] in {"P", "P/2", "2P"}
    loc = result["loc"]
    assert not (loc["dx_px"] == 0.0 and loc["dy_px"] == 0.0 and loc["p_2d"] == 1.0)
