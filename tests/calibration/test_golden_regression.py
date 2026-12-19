"""Replay the real v2026.4 verifier on Campaign 1 sealed archives."""
import sqlite3
from contextlib import closing

import roman_calibration as cal
from roman_verification import STAGES


PASSING = {"PASS", "PASS_SINGLE_EPOCH"}


def test_wfi09_2986_sprint17_receipt_and_replay(tmp_path):
    archived = cal.inspect_receipt(cal.SPRINT17 / "verified/gate_receipt.json")
    decision = archived["stage_7_decision"]
    assert archived["candidate_id"] == "WFI09-2986"
    assert decision["tier"] == "TIER_2_VERIFIED"
    assert decision["publication_ready"] is True
    assert decision["classification_status"] == "OPEN_DEGENERATE"
    got = {k: archived[k]["status"] for k in STAGES}
    assert got["stage_1_hygiene"] == "PASS"
    assert got["stage_3_localization"] == "PASS"
    assert got["stage_6_catalog_novelty"] == "PASS"
    assert got["stage_0_provenance"] == "PASS_SINGLE_EPOCH"
    assert got["stage_2_persistence"] == "PASS_SINGLE_EPOCH"
    assert got["stage_4_timing_gp"] == "PASS_SINGLE_EPOCH"
    assert got["stage_5_multiband_physics"] == "PASS_SINGLE_EPOCH"
    assert cal.warn_fail_count(archived) == 0
    replayed = cal.replay_sealed(
        cal.SPRINT17 / "input", tmp_path / "WFI09-2986",
        run_id="pytest-WFI09-2986", candidate_id="WFI09-2986")
    assert replayed["stage_7_decision"]["tier"] == "TIER_2_VERIFIED"
    assert replayed["stage_7_decision"]["publication_ready"] is True
    assert replayed["stage_7_decision"]["classification_status"] == "OPEN_DEGENERATE"
    assert {k: replayed[k]["status"] for k in STAGES} == got
    assert (tmp_path / "WFI09-2986/verification/gate_receipt.json").is_file()
    assert (tmp_path / "WFI09-2986/verification/progress.sqlite3").is_file()


def test_ogle_lmc_rrlyr_12010_known_variable_is_tier4(tmp_path):
    control, archived, known = cal.ogle_control()
    assert control["identity"] == "OGLE-LMC-RRLYR-12010"
    assert archived["candidate_id"] == "wfi09-holdout-5440"
    assert known
    receipt, _, _ = cal.replay_ogle(tmp_path / "ogle")
    status = {k: receipt[k]["status"] for k in STAGES}
    assert receipt["candidate_id"] == "OGLE-LMC-RRLYR-12010"
    assert all(status[k] in PASSING for k in STAGES[:6])
    assert status["stage_6_catalog_novelty"] == "FAIL"
    assert receipt["stage_7_decision"]["tier"] == "TIER_4_REJECTED"
    out = tmp_path / "ogle/verification"
    replayed = cal.inspect_receipt(out / "gate_receipt.json")
    assert replayed["stage_7_decision"]["tier"] == "TIER_4_REJECTED"
    with closing(sqlite3.connect(out.joinpath("progress.sqlite3").as_uri() + "?mode=ro", uri=True)) as db:
        stages = {row[0] for row in db.execute("SELECT stage FROM events")}
    assert "receipt_validated" in stages


def test_b1_81101_stage1_fail_shared_3794h(tmp_path):
    archived = cal.inspect_receipt(cal.REGRADE / "B1-81101/gate_receipt.json")
    hygiene = cal.load(cal.B1_HYGIENE)
    assert archived["candidate_id"] == "B1-81101"
    assert archived["stage_1_hygiene"]["status"] == "FAIL"
    assert archived["stage_7_decision"]["tier"] == "TIER_4_REJECTED"
    assert archived["stage_1_hygiene"]["comparison_stars_shared_power_count"] >= 1
    assert any(abs(float(p) - 3.794) < 5e-3 for p in hygiene["periods_h"])
    replayed = cal.replay_sealed(
        cal.B1_INPUT, tmp_path / "B1-81101",
        run_id="pytest-B1-81101", candidate_id="B1-81101")
    assert replayed["stage_1_hygiene"]["status"] == "FAIL"
    assert replayed["stage_7_decision"]["tier"] == "TIER_4_REJECTED"
    assert replayed["stage_1_hygiene"]["comparison_stars_shared_power_count"] >= 1


def test_fourteen_wfi09_leads_rejected_or_parked():
    parked = []
    with closing(sqlite3.connect(cal.SPRINT1.joinpath("progress.sqlite3").as_uri() + "?mode=ro",
                                 uri=True)) as db:
        parked = db.execute(
            "SELECT lead_id FROM possible_leads_needs_data ORDER BY lead_id").fetchall()
    assert len(parked) == 6
    parked_ids = {row[0] for row in parked}
    rejected, unverified, promoted = [], [], []
    period_fail = {"1.205": [], "2.049": []}
    for key in cal.LEAD_IDS:
        receipt = cal.inspect_receipt(cal.REGRADE / key / "gate_receipt.json")
        tier = receipt["stage_7_decision"]["tier"]
        assert tier not in {"TIER_2_VERIFIED", "TIER_3_EXPLORATORY"}
        if tier == "TIER_4_REJECTED":
            rejected.append(key)
            reason = receipt["stage_1_hygiene"].get("reason") or ""
            for tag in period_fail:
                if f"{tag} h" in reason:
                    period_fail[tag].append(key)
        elif tier == "UNVERIFIED":
            unverified.append(key)
        else:
            promoted.append(key)
    assert len(rejected) == 8
    assert len(unverified) == 6
    assert promoted == []
    assert len(period_fail["2.049"]) == 5
    assert len(period_fail["1.205"]) == 3
    assert parked_ids == set(unverified)


def test_fourteen_wfi09_leads_replay_matches_archive(tmp_path):
    key = "wfi09-development-3359"
    archived = cal.inspect_receipt(cal.REGRADE / key / "gate_receipt.json")
    replayed = cal.replay_sealed(
        cal.SPRINT1 / key / "input", tmp_path / key,
        run_id=f"pytest-{key}", candidate_id=key)
    assert replayed["stage_7_decision"]["tier"] == archived["stage_7_decision"]["tier"] == "TIER_4_REJECTED"
    assert "2.049 h" in replayed["stage_1_hygiene"]["reason"]
    with closing(sqlite3.connect((tmp_path / key / "verification/progress.sqlite3").as_uri()
                                 + "?mode=ro", uri=True)) as db:
        assert db.execute("PRAGMA integrity_check").fetchone() == ("ok",)
