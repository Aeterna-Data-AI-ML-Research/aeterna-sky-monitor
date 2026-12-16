"""Local screening: shared periods, parking, and the tiny human report."""
import csv
import json
import sqlite3
import tempfile
import unittest
from pathlib import Path

import numpy as np

import roman_lmc_open_leads_verify as screen


def write_curve(path, n_disc=20, n_hold=20, span_h=0.6):
    path.parent.mkdir(parents=True, exist_ok=True)
    with path.open("w", newline="") as handle:
        writer = csv.DictWriter(handle, ["visit", "utc_epoch_seconds", "flux", "error"])
        writer.writeheader()
        t0 = 1_700_000_000.0
        for i in range(n_disc):
            writer.writerow(dict(
                visit=f"d{i:04d}", utc_epoch_seconds=t0 + i * 60,
                flux=1.0 + 0.01 * np.sin(i / 3), error=0.01,
            ))
        hold0 = t0 + 3600
        dt = (span_h * 3600) / max(n_hold - 1, 1)
        for i in range(n_hold):
            writer.writerow(dict(
                visit=f"h{i:04d}", utc_epoch_seconds=hold0 + i * dt,
                flux=1.0 + 0.01 * np.sin(i / 3), error=0.01,
            ))


def write_stamp(path, dx=0.01, dy=-0.02):
    path.parent.mkdir(parents=True, exist_ok=True)
    img = np.zeros((2, 21, 21))
    cy, cx = 10 + dy, 10 + dx
    yy, xx = np.indices((21, 21))
    img[0] = np.exp(-((xx - cx) ** 2 + (yy - cy) ** 2) / 4)
    img[1] = img[0]
    np.savez(
        path,
        visit=np.array(["d0000", "h0000"]),
        native_center=np.zeros((2, 2)),
        native_origin=np.zeros((2, 2), dtype=int),
        background_subtracted_rate=img,
        err=np.ones_like(img),
        dq=np.zeros_like(img, dtype=np.uint32),
    )


def lead(name, patch, source, period, ra=80.0, dec=-69.0):
    return dict(
        candidate_id=name,
        patch=patch,
        source=source,
        period_hours=period,
        ra_deg=ra,
        dec_deg=dec,
        epoch_year=2026.9,
        discovery_visit_ids=[f"d{i:04d}" for i in range(20)],
        holdout_visit_ids=[f"h{i:04d}" for i in range(20)],
    )


def candidate(period, known=False):
    matches = []
    if known:
        matches.append(dict(variable_catalog=True, separation_arcsec=0.4))
    return dict(
        period_hours=period,
        centroid=dict(
            status="centroid_consistent",
            shift_xy_px=[0.01, -0.02],
            shift_toward_neighbor_px=0.01,
        ),
        catalogs=dict(coverage={"ogle": "queried", "gaia": "queried"}, matches=matches),
    )


class SharedPeriodAndParking(unittest.TestCase):
    def setUp(self):
        self.tmp = tempfile.TemporaryDirectory()
        self.root = Path(self.tmp.name)
        self.disc = self.root / "discovery"
        self.work = self.root / "work"
        (self.disc / "candidate_light_curves").mkdir(parents=True)
        (self.disc / "candidate_native_stamps").mkdir(parents=True)
        screen.DISCOVERY = self.disc
        screen.WORK = self.work

    def tearDown(self):
        self.tmp.cleanup()

    def test_shared_patch_period_is_rejected_not_a_lead(self):
        leads = [
            lead("wfi09-development-1", "wfi09-development", 1, 2.049167),
            lead("wfi09-development-2", "wfi09-development", 2, 2.049167),
            lead("wfi09-holdout-3", "wfi09-holdout", 3, 1.366),
        ]
        by_id = {
            "wfi09-development-1": candidate(2.049167),
            "wfi09-development-2": candidate(2.049167),
            "wfi09-holdout-3": candidate(1.366),
        }
        for row in leads:
            write_curve(self.disc / "candidate_light_curves" / f"{row['patch']}_{row['source']}.csv")
            write_stamp(self.disc / "candidate_native_stamps" / f"{row['patch']}_{row['source']}.npz")
        doc, rows = screen.screen_leads(leads, by_id, "abc", self.work, self.work / "park.sqlite3")
        buckets = {r["candidate_id"]: r["bucket"] for r in rows}
        self.assertEqual(buckets["wfi09-development-1"], "rejected")
        self.assertEqual(buckets["wfi09-development-2"], "rejected")
        self.assertEqual(buckets["wfi09-holdout-3"], "parked")
        self.assertEqual(doc["real_leads"], [])
        self.assertEqual(doc["parked"], 1)
        self.assertEqual(doc["rejected_groups"][0]["count"], 2)
        self.assertTrue(doc["rejected_groups"][0]["reason"].startswith("shared patch periods (2.049 h"))
        text = screen.render_screening(doc)
        self.assertNotIn("UNAVAILABLE", text)
        self.assertNotIn("UNDERPOWERED", text)
        self.assertNotIn("Good lead", text)
        self.assertIn("Parked in SQLite (not enough photos): 1", text)
        with sqlite3.connect(self.work / "park.sqlite3") as db:
            parked = db.execute("SELECT lead_id, visits_needed FROM possible_leads_needs_data").fetchall()
            receipts = db.execute(
                "SELECT lead_id, run_id, receipt_path, receipt_sha256 FROM receipts ORDER BY lead_id"
            ).fetchall()
        self.assertEqual(parked, [("wfi09-holdout-3", 7)])
        self.assertEqual(len(receipts), 3)
        for lead_id, run_id, path, sha in receipts:
            self.assertEqual(run_id, lead_id)
            self.assertTrue(Path(path).is_file())
            self.assertRegex(sha, r"^[a-f0-9]{64}$")
            self.assertNotIn(sha, text)
        self.assertNotIn("Receipt files", text)
        self.assertNotIn("Integrity", text)

    def test_report_scoreboard_and_none_leads(self):
        doc = dict(
            title_field="Roman WFI09 in the Large Magellanic Cloud (LMC)",
            scanned=14,
            confirmed=[],
            real_leads=[],
            rejected_groups=[dict(count=8, reason="shared patch periods (2.049 h, 1.205 h)", ids=[])],
            parked=6,
            sqlite="/tmp/progress.sqlite3",
            blocked_checks=[],
        )
        text = screen.render_screening(doc)
        first = text.splitlines()[2]
        self.assertEqual(
            first,
            "Scanned 14 · Confirmed 0 · Real Leads 0 · Rejected 8 · Parked in SQLite (need more photos) 6",
        )
        self.assertIn("None", text)
        self.assertIn("8 rejected — shared patch periods (2.049 h, 1.205 h)", text)
        self.assertNotIn("gate_receipt", text)
        self.assertNotIn("Receipt files", text)
        self.assertNotIn("Integrity", text)
        self.assertNotIn("UNAVAILABLE", text)
        self.assertIn("SQLite: `/tmp/progress.sqlite3`", text)
        self.assertEqual(text.strip().splitlines()[-1], "SQLite: `/tmp/progress.sqlite3`")


if __name__ == "__main__":
    unittest.main()
