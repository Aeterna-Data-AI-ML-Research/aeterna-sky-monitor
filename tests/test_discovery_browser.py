"""Read-only discovery browser against a fixture ledger."""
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


if __name__ == "__main__":
    unittest.main()
