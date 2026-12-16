"""Read-only Aeterna Sky Monitor against a fixture ledger."""
import csv
import json
import os
import sqlite3
import sys
import tempfile
import unittest
from pathlib import Path

import numpy as np

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / "web/discovery-browser"))
import browser  # noqa: E402


class DiscoveryBrowser(unittest.TestCase):
    def setUp(self):
        self.tmp = tempfile.TemporaryDirectory()
        self.root = Path(self.tmp.name)
        self.disc = self.root / "discovery"
        self.ver = self.root / "verification" / "run1"
        curves = self.disc / "candidate_light_curves"
        stamps = self.disc / "candidate_native_stamps"
        curves.mkdir(parents=True)
        stamps.mkdir(parents=True)
        self.ver.mkdir(parents=True)
        with sqlite3.connect(self.disc / "progress.sqlite3") as db:
            db.executescript(
                """
                CREATE TABLE possible_leads_needs_data (
                    lead_id TEXT PRIMARY KEY, ra_deg REAL, dec_deg REAL,
                    visits_available INTEGER, visits_needed INTEGER, updated_utc TEXT
                );
                CREATE TABLE receipts (
                    lead_id TEXT, run_id TEXT, receipt_path TEXT, receipt_sha256 TEXT,
                    PRIMARY KEY (lead_id, run_id)
                );
                CREATE TABLE sources (
                    patch TEXT, source INTEGER, ra REAL, dec REAL, snr REAL,
                    crowding REAL, cohort INTEGER, eligibility TEXT, PRIMARY KEY (patch, source)
                );
                CREATE TABLE runs (
                    id INTEGER PRIMARY KEY, job TEXT, status TEXT,
                    started_at TEXT, finished_at TEXT
                );
                INSERT INTO runs VALUES
                    (1, 'lmc_m_search', 'succeeded', '2020-01-01T00:00:00Z', '2020-01-01T00:01:00Z'),
                    (2, 'lmc_m_search', 'succeeded', '2026-12-16T13:55:39Z', '2026-12-16T13:57:06Z');
                INSERT INTO possible_leads_needs_data VALUES
                    ('wfi09-development-4732', 80.2, -69.2, 4, 7, '2026-12-16T15:57:40Z');
                INSERT INTO receipts VALUES
                    ('wfi09-development-4732', 'run-a', '/tmp/SHA256SUMS', 'abc');
                INSERT INTO sources VALUES
                    ('wfi09-development', 4732, 80.2, -69.2, 12.0, 0.1, 0, 'eligible');
                """
            )
        (self.disc / "candidate_summary.csv").write_text(
            "patch,source,ra_deg,dec_deg,detector,score,disposition,evidence,native_stamps\n"
            "wfi09-development,4732,80.2,-69.2,variability,14.7,PENDING,c.csv,s.npz\n"
            "wfi01-cadence,820,80.37,-69.53,periodic,10.7,UNRESOLVED_LOCALIZATION,c.csv,s.npz\n"
        )
        (self.disc / "candidate_vetting.json").write_text(json.dumps(dict(candidates=[dict(
            patch="wfi09-development", source=4732, ra_deg=80.2, dec_deg=-69.2,
            period_hours=1.863, score=14.7, disposition="PENDING",
            catalogs=dict(coverage={"ogle_iv_rrlyr-ident": "queried", "gaia_dr3_sources": "queried"},
                          matches=[dict(catalog="gaia_dr3_sources", identifier="1",
                                        separation_arcsec=0.8, variable_catalog=False)]),
        )])))
        with (curves / "wfi09-development_4732.csv").open("w", newline="") as handle:
            writer = csv.DictWriter(handle, ["visit", "utc_epoch_seconds", "flux", "error"])
            writer.writeheader()
            writer.writerow(dict(visit="a", utc_epoch_seconds=1, flux=100, error=1))
            writer.writerow(dict(visit="b", utc_epoch_seconds=2, flux=110, error=1))
        np.savez(stamps / "wfi09-development_4732.npz",
                 visit=np.array(["a"]),
                 native_center=np.zeros((1, 2)),
                 native_origin=np.zeros((1, 2), dtype=int),
                 background_subtracted_rate=np.ones((1, 21, 21)),
                 err=np.ones((1, 21, 21)),
                 dq=np.zeros((1, 21, 21), dtype=np.uint32))
        (self.ver / "screening.json").write_text(json.dumps(dict(
            title_field="Roman WFI09 in the Large Magellanic Cloud (LMC)",
            scanned=14, confirmed=[], real_leads=[], parked=6,
            rejected_groups=[dict(count=8, reason="shared patch periods", ids=[])],
            sqlite=str(self.disc / "progress.sqlite3"),
        )))
        (self.ver / "producer_summary.json").write_text(json.dumps([dict(
            candidate_id="wfi09-development-4732", bucket="parked", why="need_more_photos",
            period_hours=1.863, patch="wfi09-development",
        )]))
        os.environ["ROMAN_DISCOVERY_ROOT"] = str(self.disc)
        os.environ["ROMAN_VERIFICATION_ROOT"] = str(self.ver.parent)
        browser.vetting_by_id.cache_clear() if hasattr(browser.vetting_by_id, "cache_clear") else None
        browser._vetting.cache_clear()

    def tearDown(self):
        self.tmp.cleanup()

    def test_scoreboard_and_parked_search(self):
        board = browser.scoreboard()
        self.assertEqual(board["scanned"], 14)
        self.assertEqual(board["parked"], 6)
        self.assertEqual(board["rejected"], 8)
        hits = browser.search("4732", "parked")
        self.assertEqual(hits[0]["candidate_id"], "wfi09-development-4732")
        star = browser.star_record("wfi09-development-4732")
        self.assertEqual(star["bucket"], "parked")
        self.assertTrue(star["catalog"]["uncataloged"])
        self.assertGreaterEqual(star["curve"]["n"], 2)
        self.assertEqual(star["stamp"]["width"], 21)
        self.assertEqual(star["receipt"]["receipt_path"], "/tmp/SHA256SUMS")
        self.assertNotIn("receipt_sha256", star["receipt"])

    def test_rejects_path_escape(self):
        with self.assertRaises(ValueError):
            browser.star_record("../secret")
        with self.assertRaises(ValueError):
            browser.table_rows("sqlite_master")

    def test_star_without_curve_does_not_crash(self):
        star = browser.star_record("wfi09-holdout-9999")
        self.assertEqual(star["curve"]["points"], [])
        self.assertIsNone(star["curve"]["peak_to_peak_pct"])
        self.assertIsNone(star["stamp"])

    def test_pre_park_sqlite_search_and_tables(self):
        with sqlite3.connect(self.disc / "progress.sqlite3") as db:
            db.execute("DROP TABLE possible_leads_needs_data")
            db.execute("DROP TABLE receipts")
            db.commit()
        hits = browser.search("4732", "parked")
        self.assertEqual(hits[0]["candidate_id"], "wfi09-development-4732")
        star = browser.star_record("wfi09-development-4732")
        self.assertEqual(star["bucket"], "parked")
        self.assertIsNone(star["receipt"])
        empty = browser.table_rows("receipts")
        self.assertEqual(empty["total"], 0)
        self.assertEqual(empty["rows"], [])

    def test_missing_sqlite_degrades(self):
        (self.disc / "progress.sqlite3").unlink()
        self.assertEqual(browser.parked_rows(), [])
        self.assertIsNone(browser.receipt_for("wfi09-development-4732"))
        self.assertEqual(browser.table_rows("sources")["rows"], [])
        star = browser.star_record("wfi09-development-4732")
        self.assertEqual(star["candidate_id"], "wfi09-development-4732")
        self.assertEqual(browser.search("4732", "parked")[0]["candidate_id"], "wfi09-development-4732")

    def test_http_routes(self):
        try:
            from fastapi.testclient import TestClient
            import app as webapp
        except ImportError:
            self.skipTest("fastapi TestClient unavailable")
        client = TestClient(webapp.app)
        score = client.get("/api/scoreboard")
        self.assertEqual(score.status_code, 200)
        self.assertEqual(score.json()["parked"], 6)
        bad = client.get("/api/star/../secret")
        self.assertEqual(bad.status_code, 400)
        missing = client.get("/api/star/wfi09-holdout-9999")
        self.assertEqual(missing.status_code, 200)
        self.assertEqual(missing.json()["curve"]["n"], 0)
        dash = client.get("/api/dashboard?preset=all")
        self.assertEqual(dash.status_code, 200)
        self.assertGreaterEqual(dash.json()["scans_ran"], 1)

    def test_dashboard_summarizes_scans_and_time_filter(self):
        board = browser.dashboard(preset="all")
        self.assertEqual(board["scans_ran"], 2)
        self.assertEqual(board["findings_total"], 2)
        self.assertEqual(board["last_scan"]["parked"], 6)
        self.assertEqual(board["top_findings"][0]["candidate_id"], "wfi09-development-4732")
        self.assertEqual(board["top_findings"][1]["candidate_id"], "wfi01-cadence-820")
        self.assertEqual(board["top_findings"][1]["display_name"], "WFI01-820")
        recent = browser.dashboard(preset="7d")
        self.assertEqual(recent["scans_ran"], 1)
        self.assertEqual(recent["recent_scans"][0]["job"], "lmc_m_search")
        mix = {row["key"]: row["count"] for row in board["outcome_mix"]}
        self.assertEqual(mix["parked"], 6)
        self.assertEqual(mix["rejected"], 8)
        self.assertEqual(board["failed_scans"], 0)
        self.assertEqual(board["run_status"]["succeeded"], 2)
        self.assertEqual(board["parked_progress"][0]["lead_id"], "wfi09-development-4732")
        self.assertEqual(board["parked_progress"][0]["have"], 4)
        self.assertEqual(board["parked_progress"][0]["needed"], 7)
        self.assertEqual(sum(bin["count"] for bin in board["score_histogram"]["bins"]), 2)
        self.assertEqual(len(board["scan_activity"]), 2)
        self.assertIn("Waiting for more photos", [row["label"] for row in board["outcome_mix"]])


if __name__ == "__main__":
    unittest.main()
