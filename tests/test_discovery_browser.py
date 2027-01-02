"""Read-only Aeterna Sky Monitor against a fixture ledger."""
import csv
import json
import os
import signal
import sqlite3
import subprocess
import sys
import tempfile
import threading
import time
import unittest
from pathlib import Path
from unittest.mock import Mock, patch

import numpy as np

ROOT = Path(__file__).resolve().parents[1]
sys.path[:0] = [str(ROOT / "web/discovery-browser"), str(ROOT / "src")]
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
                CREATE TABLE events (
                    id INTEGER PRIMARY KEY, run_id INTEGER, stage TEXT, status TEXT,
                    recorded_at TEXT, details TEXT
                );
                INSERT INTO runs VALUES
                    (1, 'lmc_m_search', 'succeeded', '2020-01-01T00:00:00Z', '2020-01-01T00:01:00Z'),
                    (2, 'lmc_m_search', 'succeeded', '2026-12-16T13:55:39Z', '2026-12-16T13:57:06Z');
                INSERT INTO events VALUES
                    (1, 2, 'search', 'running', '2026-12-16T13:56:00Z',
                     '{"patch":"wfi09-development","candidates":3}');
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
        os.environ["ROMAN_DISCOVERIES_ROOT"] = str(self.root / "discoveries")
        os.environ["ROMAN_SITE_ROOT"] = str(self.root / "site")
        os.environ.pop("ROMAN_JOBS_ENABLED", None)
        (self.root / "discoveries").mkdir()
        (self.root / "site").mkdir()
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
        client = TestClient(webapp.app, base_url="http://127.0.0.1:8080")
        health = client.get("/api/health")
        self.assertEqual(health.status_code, 200)
        self.assertFalse(health.json()["jobs"])
        jobs = client.get("/api/jobs")
        self.assertEqual(jobs.status_code, 200)
        self.assertFalse(jobs.json()["enabled"])
        self.assertEqual(jobs.json()["catalog"][0]["id"], "search")
        blocked = client.post("/api/jobs?job=search")
        self.assertEqual(blocked.status_code, 403)
        score = client.get("/api/scoreboard")
        self.assertEqual(score.status_code, 200)
        self.assertEqual(score.json()["parked"], 6)
        bad = client.get("/api/star/..secret")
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
        self.assertEqual(board["top_findings"][0]["observed_at"], "1970-01-01T00:00:02Z")
        self.assertEqual(board["top_findings"][0]["found_at"], "2026-12-16T13:56:00Z")
        self.assertEqual(board["top_findings"][1]["candidate_id"], "wfi01-cadence-820")
        self.assertIsNone(board["top_findings"][1]["observed_at"])
        self.assertIsNone(board["top_findings"][1]["found_at"])
        self.assertEqual(board["top_findings"][1]["display_name"], "WFI01-820")
        # Anchor the window to the fixture date so the test does not expire.
        recent = browser.dashboard(until="2026-12-17T00:00:00Z", preset="7d")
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
        self.assertEqual(board["published"], [])

    def test_published_reports_override_early_search_labels(self):
        folder = self.root / "discoveries" / "variable-stars" / "wfi01-820" / "files"
        folder.mkdir(parents=True)
        (folder / "verification-gate-receipt.json").write_text(json.dumps(dict(
            candidate_id="WFI01-820",
            icrs_coords=dict(ra_deg=80.37, dec_deg=-69.53),
            stage_7_decision=dict(tier="TIER_3_EXPLORATORY"),
        )))
        (folder.parent / "README.md").write_text("# WFI01-820\n\n**Tier 3 · Exploratory**\n")
        (self.root / "site" / "index.html").write_text("""
            <article class="discovery-card">
              <h3>WFI01-820</h3>
              <p class="discovery-tier">Tier 3 · Exploratory</p>
              <p class="discovery-measurement">≈1.60 <span>h</span></p>
              <p class="discovery-summary">The signal repeated independently.</p>
              <a class="discovery-report" href="discoveries/wfi01-820/">Read article</a>
            </article>
            <article class="discovery-card">
              <h3>WFI09-184508</h3>
              <p class="discovery-tier">Tier 3 · Exploratory</p>
              <p class="discovery-measurement">2.641 / 2.310 h</p>
              <p class="discovery-summary">Two signals support a multiperiodic pulsator candidate.</p>
              <a class="discovery-report" href="discoveries/wfi09-184508/">Read article</a>
            </article>
        """)
        names = [row["display_name"] for row in browser.published_records()]
        self.assertEqual(names, ["WFI01-820", "WFI09-184508"])
        star = browser.star_record("wfi01-cadence-820")
        self.assertEqual(star["bucket"], "published")
        self.assertEqual(star["published"]["tier_label"], "Tier 3 · Exploratory")
        self.assertIn("repeated independently", star["published"]["summary"])
        board = browser.dashboard(preset="all")
        self.assertEqual(board["published"][0]["display_name"], "WFI01-820")
        self.assertTrue(board["published"][0]["article_url"].endswith("discoveries/wfi01-820/"))
        overlay = next(row for row in board["top_findings"] if "820" in row["candidate_id"])
        self.assertEqual(overlay["bucket"], "published")
        self.assertEqual(overlay["tier_label"], "Tier 3 · Exploratory")
        hits = browser.search("820", "published")
        self.assertEqual(hits[0]["display_name"], "WFI01-820")

    def test_live_pipeline_reads_recent_events(self):
        live = browser.live_pipeline()
        self.assertEqual(live["run"]["job"], "lmc_m_search")
        self.assertEqual(live["run"]["status"], "succeeded")
        self.assertEqual(live["events"][-1]["details"]["patch"], "wfi09-development")
        self.assertEqual(live["events"][-1]["details"]["candidates"], 3)

    def test_source_downloads_use_program_and_detector(self):
        data = self.root / "archives"
        data.mkdir()
        roman = data / "r0101802001001002195_0001_wfi09_f146_cal.asdf"
        query = data / "r0100601001001007002_0001_wfi10_f146_cal.asdf"
        other = data / "r0999900000000000001_0001_wfi99_f146_cal.asdf"
        roman.write_bytes(b"m")
        query.write_bytes(b"q")
        other.write_bytes(b"nope")
        previous = os.environ.get("ROMAN_DATA_ROOT")
        os.environ["ROMAN_DATA_ROOT"] = str(data)
        browser._source_downloads_cached.cache_clear()
        try:
            rows = browser.source_downloads()
        finally:
            if previous is None:
                os.environ.pop("ROMAN_DATA_ROOT", None)
            else:
                os.environ["ROMAN_DATA_ROOT"] = previous
            browser._source_downloads_cached.cache_clear()
        by_detector = {row["detector"]: row for row in rows}
        self.assertEqual(set(by_detector), {"WFI09", "WFI10"})
        self.assertEqual(by_detector["WFI09"]["program"], "1018")
        self.assertEqual(by_detector["WFI09"]["dataset"], "M")
        self.assertEqual(by_detector["WFI09"]["filter"], "F146")
        self.assertIn("Roman telescope WFI09", by_detector["WFI09"]["label"])
        self.assertIn("Dataset M 1018 F146", by_detector["WFI09"]["detail"])
        self.assertEqual(by_detector["WFI10"]["program"], "1006")
        self.assertEqual(by_detector["WFI10"]["dataset"], "Q")
        self.assertIn("Dataset Q 1006 F146", by_detector["WFI10"]["detail"])
        self.assertNotIn("999", json.dumps(rows))

    def test_source_check_lists_missing_files_and_does_not_download(self):
        import sources
        data = self.root / "archives"
        data.mkdir()
        have = data / "r0101802001001002195_0001_wfi09_f146_cal.asdf"
        have.write_bytes(b"#ASDF")
        fresh = "r0100601001001007002_0001_wfi10_f146_cal.asdf"
        previous = os.environ.get("ROMAN_DATA_ROOT")
        os.environ["ROMAN_DATA_ROOT"] = str(data)
        browser._source_downloads_cached.cache_clear()
        sources.reset_for_tests()

        def fetch(program):
            if program == "1018":
                return [have.name, "r0999900000000000001_0001_wfi99_f146_cal.asdf"]
            if program == "1006":
                return [fresh]
            raise AssertionError(program)

        try:
            programs, missing, catalog = sources.perform_check(fetch, later=lambda: [])
            self.assertFalse((data / "mast-inbox").exists())
        finally:
            if previous is None:
                os.environ.pop("ROMAN_DATA_ROOT", None)
            else:
                os.environ["ROMAN_DATA_ROOT"] = previous
            browser._source_downloads_cached.cache_clear()
            sources.reset_for_tests()
        by_program = {row["program"]: row for row in programs}
        self.assertEqual(missing, [fresh])
        self.assertEqual(catalog, sorted([have.name, fresh]))
        self.assertEqual(by_program["1018"]["dataset"], "M")
        self.assertEqual(by_program["1018"]["new_files"], 0)
        self.assertEqual(by_program["1018"]["local"], 1)
        self.assertEqual(by_program["1006"]["dataset"], "Q")
        self.assertEqual(by_program["1006"]["filter"], "F146")
        self.assertEqual(by_program["1006"]["new_files"], 1)
        self.assertNotIn("999", json.dumps(programs))

    def test_later_lmc_listings_include_1028_and_mark_local_files(self):
        import sources
        data = self.root / "archives"
        saved = data / "mast-1028-1089"
        saved.mkdir(parents=True)
        local_1028 = saved / "r0102821030001001001_0001_wfi09_f146_cal.asdf"
        local_1028.write_bytes(b"#ASDF")
        missing_1028 = "r0102821030001002001_0001_wfi09_f146_cal.asdf"
        missing_1089 = "r0108906045001001001_0001_wfi09_f062_cal.asdf"
        previous = os.environ.get("ROMAN_DATA_ROOT")
        os.environ["ROMAN_DATA_ROOT"] = str(data)
        browser._source_downloads_cached.cache_clear()
        sources.reset_for_tests()

        def fetch(program):
            return []

        def later():
            return [
                dict(name=local_1028.name, program="1028", filter="F146"),
                dict(name=missing_1028, program="1028", filter="F146"),
                dict(name=missing_1089, program="1089", filter="F062"),
                dict(name="r0999900000000000001_0001_wfi99_f146_cal.asdf", program="9999", filter="F146"),
            ]

        try:
            programs, missing, catalog = sources.perform_check(fetch, later=later)
            sources._STATE["phase"] = "ready"
            sources._MISSING = missing
            sources._CATALOG = catalog
            page = sources.available(0, 40)
            downloaded = sources.available(0, 40, status="local")
            waiting = sources.available(0, 40, "1028", "", "missing")
            rows = browser.source_downloads()
        finally:
            if previous is None:
                os.environ.pop("ROMAN_DATA_ROOT", None)
            else:
                os.environ["ROMAN_DATA_ROOT"] = previous
            browser._source_downloads_cached.cache_clear()
            sources.reset_for_tests()
        by_key = {(row["program"], row["filter"]): row for row in programs}
        self.assertEqual(by_key[("1028", "F146")]["local"], 1)
        self.assertEqual(by_key[("1028", "F146")]["new_files"], 1)
        self.assertEqual(by_key[("1089", "F062")]["new_files"], 1)
        self.assertEqual(set(catalog), {local_1028.name, missing_1028, missing_1089})
        self.assertEqual(set(missing), {missing_1028, missing_1089})
        marks = {row["name"]: row["on_disk"] for row in page["files"]}
        self.assertTrue(marks[local_1028.name])
        self.assertFalse(marks[missing_1028])
        self.assertEqual([row["name"] for row in downloaded["files"]], [local_1028.name])
        self.assertEqual([row["name"] for row in waiting["files"]], [missing_1028])
        self.assertIn("1028", json.dumps(rows))
        self.assertNotIn("999", json.dumps(programs))

    def test_download_writes_only_the_requested_cal_file(self):
        import sources
        data = self.root / "archives"
        data.mkdir()
        name = "r0101802001001002196_0001_wfi09_f146_cal.asdf"
        previous = os.environ.get("ROMAN_DATA_ROOT")
        os.environ["ROMAN_DATA_ROOT"] = str(data)
        browser._source_downloads_cached.cache_clear()
        sources.reset_for_tests()
        seen = []

        def transfer(product, dest, progress):
            seen.append(product)
            progress(4)
            dest.parent.mkdir(parents=True, exist_ok=True)
            dest.write_bytes(b"#ASDF")
            progress(5)

        try:
            saved, errors = sources.perform_download([name, "not-a-product"], transfer)
            written = (data / "mast-inbox" / name).read_bytes()
        finally:
            if previous is None:
                os.environ.pop("ROMAN_DATA_ROOT", None)
            else:
                os.environ["ROMAN_DATA_ROOT"] = previous
            browser._source_downloads_cached.cache_clear()
            sources.reset_for_tests()
        self.assertEqual(seen, [name])
        self.assertEqual((saved, errors), (1, 0))
        self.assertEqual(written, b"#ASDF")

    def test_only_local_host_names_are_served(self):
        try:
            from fastapi.testclient import TestClient
            import app as webapp
        except ImportError:
            self.skipTest("fastapi TestClient unavailable")
        local = {"X-Aeterna-Request": "1"}
        for name in ("http://127.0.0.1:8080", "http://localhost:8123"):
            self.assertEqual(TestClient(webapp.app, base_url=name).get("/api/tables").status_code, 200)
        for name in ("http://attacker.example:8080", "http://127.0.0.1.attacker.example", "http://localhost.attacker.example"):
            client = TestClient(webapp.app, base_url=name, headers=local)
            self.assertEqual(client.get("/").status_code, 400)
            self.assertEqual(client.get("/api/tables").status_code, 400)
            with patch("jobs.start") as start:
                self.assertEqual(client.post("/api/jobs?job=ranking").status_code, 400)
            start.assert_not_called()

    def test_source_download_requires_a_check_and_a_local_request(self):
        import sources
        try:
            from fastapi.testclient import TestClient
            import app as webapp
        except ImportError:
            self.skipTest("fastapi TestClient unavailable")
        sources.reset_for_tests()
        open_client = TestClient(webapp.app, base_url="http://127.0.0.1:8080")
        self.assertEqual(open_client.post("/api/sources/check").status_code, 403)
        self.assertEqual(open_client.post("/api/sources/download").status_code, 403)
        client = TestClient(webapp.app, base_url="http://127.0.0.1:8080", headers={"X-Aeterna-Request": "1"})
        denied = client.post("/api/sources/download")
        self.assertEqual(denied.status_code, 400)
        self.assertIn("Check", denied.json()["detail"])
        self.assertEqual(client.get("/api/sources").json()["phase"], "idle")
        self.assertEqual(client.get("/api/sources/available").json()["total"], 0)
        sources.reset_for_tests()

    def test_available_pages_by_program_and_chosen_names_are_capped(self):
        import sources
        names = [
            f"r0101802001001002{index:03d}_0001_wfi09_f146_cal.asdf" for index in range(501)
        ]
        names.append("r0100601001001007002_0001_wfi10_f146_cal.asdf")
        sources.reset_for_tests()
        sources._STATE["phase"] = "ready"
        sources._MISSING = list(names)
        try:
            first = sources.available(0, 40, "1018", "WFI09")
            later = sources.available(40, 80, "1018", "WFI09")
            other = sources.available(0, 40, "1006", "WFI10")
            chosen = sources.choose_downloads([names[-1], "not-a-product", names[-1]])
            with self.assertRaises(ValueError) as empty:
                sources.choose_downloads([])
            with self.assertRaises(ValueError) as capped:
                sources.choose_downloads(names[:501])
        finally:
            sources.reset_for_tests()
        self.assertEqual(first["total"], 501)
        self.assertEqual(len(first["files"]), 40)
        self.assertEqual(first["files"][0]["detector"], "WFI09")
        self.assertEqual(first["files"][0]["dataset"], "M")
        self.assertEqual(later["offset"], 40)
        self.assertEqual(len(later["files"]), 40)
        self.assertEqual(other["files"][0]["program"], "1006")
        self.assertEqual(chosen, [names[-1]])
        self.assertIn("at least one", str(empty.exception))
        self.assertIn("500", str(capped.exception))

    def test_available_rows_show_visit_program_and_date(self):
        import sources
        early = "r0101802001001002000_0001_wfi10_f146_cal.asdf"
        later = "r0101802001001002001_0002_wfi09_f146_cal.asdf"
        sources.reset_for_tests()
        sources._STATE["phase"] = "ready"
        sources._MISSING = [later, early]
        sources._LISTED[later] = {"visit": 4, "when": "2026-11-18T01:00:00.0000000"}
        sources._LISTED[early] = {"visit": 2, "when": "2026-11-17T16:04:05.3150000"}
        try:
            page = sources.available(0, 40)
        finally:
            sources.reset_for_tests()
        self.assertEqual([row["detector"] for row in page["files"]], ["WFI09", "WFI10"])
        first, second = page["files"]
        self.assertEqual(first["visit"], 4)
        self.assertEqual(first["visit_id"], "0101802001001002001")
        self.assertEqual(first["program"], "1018")
        self.assertEqual(first["dataset"], "M")
        self.assertEqual(first["exposure"], 2)
        self.assertEqual(first["date"], "2026-11-18")
        self.assertEqual(first["observed"], "18 Nov 2026")
        self.assertEqual(second["visit"], 2)
        self.assertEqual(second["date"], "2026-11-17")
        self.assertEqual(second["exposure"], 1)
        self.assertNotIn("999", json.dumps(page["files"]))

    def test_detector_view_reads_manifest_points(self):
        import sources
        data = self.root / "archives"
        folder = data / "roman-lmc-cadence"
        folder.mkdir(parents=True)
        name = "r0101802001001002195_0001_wfi09_f146_cal.asdf"
        (folder / name).write_bytes(b"m")
        (folder / "manifest.json").write_text(json.dumps({
            "verified": [{
                "product": name,
                "detector": "WFI09",
                "filter": "F146",
                "utc": "2026-12-09T00:00:00Z",
                "sky_deg": [80.39, -69.53],
                "bounds": [1416, 517],
            }]
        }))
        previous = os.environ.get("ROMAN_DATA_ROOT")
        os.environ["ROMAN_DATA_ROOT"] = str(data)
        browser._source_downloads_cached.cache_clear()
        sources.reset_for_tests()
        try:
            view = sources.detector_view("1018", "WFI09", "F146")
            with self.assertRaises(ValueError):
                sources.detector_view("9999", "WFI99", "F146")
        finally:
            if previous is None:
                os.environ.pop("ROMAN_DATA_ROOT", None)
            else:
                os.environ["ROMAN_DATA_ROOT"] = previous
            browser._source_downloads_cached.cache_clear()
            sources.reset_for_tests()
        self.assertEqual(view["on_disk"], 1)
        self.assertEqual(view["mapped"], 1)
        self.assertEqual(view["dataset"], "M")
        self.assertEqual(view["points"][0]["x"], 1416)
        self.assertEqual(view["points"][0]["y"], 517)
        self.assertEqual(view["points"][0]["ra"], 80.39)
        self.assertNotIn("999", json.dumps(view))

    def test_live_scan_without_scores_is_empty(self):
        scan = browser.live_scan()
        self.assertEqual(scan["alerts"], 0)
        self.assertEqual(scan["findings"], [])

    def test_live_scan_raises_when_the_ledger_is_locked(self):
        with patch.object(browser, "connect", side_effect=sqlite3.OperationalError("database is locked")):
            with self.assertRaises(sqlite3.OperationalError):
                browser.live_scan()

    def test_scan_modal_contract(self):
        html = (ROOT / "web/discovery-browser/static/index.html").read_text()
        self.assertIn('data-action="live"', html)
        self.assertIn("Scored this run", html)
        self.assertIn("X-Aeterna-Request", html)
        self.assertIn("function safeUrl", html)
        self.assertIn('data-action="keep"', html)
        opener = html.find('class="toast-open"')
        stop = html.find('class="toast-stop"')
        self.assertGreater(stop, opener)
        self.assertIn('</button><button class="toast-stop"', html)
        self.assertIn("<th>Date</th>", html)
        self.assertIn("Latest photo of this star", html)
        self.assertIn('data-tab="Sources"', html)
        self.assertIn(">Downloaded sources</button>", html)
        self.assertIn('class="source-split"', html)
        self.assertIn("source-scroll", html)
        self.assertIn("source-detail", html)
        self.assertIn("} finally {", html)
        self.assertIn("setTimeout(() => { loadJobs(); }", html)
        self.assertIn('activeTab === "Sources"', html)
        self.assertIn("Discovery field", html)
        self.assertIn("Top discoveries", html)
        self.assertIn('data-action="check-sources"', html)
        self.assertIn("Select files to download", html)
        self.assertIn('class="pick-group"', html)
        self.assertIn(">File name</summary>", html)
        self.assertIn("Visit ${", html)
        self.assertNotIn("<code>${esc(row.name)}</code><small", html)
        self.assertIn('data-action="select-sources"', html)
        self.assertIn('data-action="download-selected"', html)
        self.assertIn("Already downloaded", html)
        self.assertIn("Not on this computer", html)
        self.assertIn("program 1028", html)
        self.assertIn("Elapsed", html)
        self.assertIn(">ETA<", html)
        self.assertIn("Strongest alerts in the ledger", html)
        self.assertIn('data-source="', html)
        self.assertNotIn("Alerts already on disk", html)
        self.assertNotIn("Download ${archive.new_files} new files", html)
        self.assertNotIn('id="source-panel"', html)
        self.assertNotIn('class="source-strip"', html)
        self.assertIn("source_label", html)
        self.assertIn("Opening the sky", html)
        self.assertIn('role="progressbar"', html)
        self.assertIn('id="boot-fill"', html)
        self.assertIn("if (!dash)", html)
        self.assertIn("aeterna-cache:v1:", html)
        self.assertIn("localStorage", html)
        self.assertIn("Showing the last saved overview", html)
        self.assertIn("restoreCache()", html)
        for part in ('data-tab="Scans"', 'data-action="launch"', 'data-action="reset-form"', 'data-action="check-star"',
                     "data-param=", "/api/results/", "formError"):
            self.assertIn(part, html)


class DiscoveryJobs(unittest.TestCase):
    def setUp(self):
        self.tmp = tempfile.TemporaryDirectory()
        self.root = Path(self.tmp.name)
        self.disc = self.root / "discovery"
        self.disc.mkdir()
        with sqlite3.connect(self.disc / "progress.sqlite3") as db:
            db.executescript(
                """
                CREATE TABLE runs (
                    id INTEGER PRIMARY KEY, job TEXT, status TEXT,
                    started_at TEXT, finished_at TEXT
                );
                CREATE TABLE events (
                    id INTEGER PRIMARY KEY, run_id INTEGER, stage TEXT, status TEXT,
                    recorded_at TEXT, details TEXT
                );
                INSERT INTO runs VALUES
                    (1, 'lmc_m_search', 'running', '2026-12-16T17:00:00Z', NULL);
                INSERT INTO events VALUES
                    (1, 1, 'blind_variability_search', 'succeeded', '2026-12-16T17:00:05Z',
                     '{"patch":"wfi09-development","result":{"eligible":20,"scored":18,"alerts":4,"exported":4}}');
                CREATE TABLE scores (
                    patch TEXT, source INTEGER, score REAL, detector TEXT,
                    alert INTEGER, control INTEGER, payload TEXT,
                    PRIMARY KEY (patch, source)
                );
                INSERT INTO scores VALUES
                    ('wfi09-development', 4732, 14.7, 'periodic', 1, 0, '{}'),
                    ('wfi01-cadence', 820, 10.7, 'periodic', 1, 0, '{}'),
                    ('wfi09-development', 10, 1.2, 'variability', 0, 1, '{}');
                """
            )
        self.repo = self.root / "repo"
        (self.repo / "scripts").mkdir(parents=True)
        self.script = self.repo / "scripts" / "run_roman_lmc_discovery.sh"
        self.script.write_text("#!/bin/sh\necho searching\nexit 0\n")
        self.script.chmod(0o755)
        self._env = {
            key: os.environ.get(key)
            for key in (
                "ROMAN_DISCOVERY_ROOT",
                "ROMAN_VERIFICATION_ROOT",
                "ROMAN_REPO_ROOT",
                "ROMAN_JOBS_ENABLED",
            )
        }
        os.environ["ROMAN_DISCOVERY_ROOT"] = str(self.disc)
        os.environ["ROMAN_VERIFICATION_ROOT"] = str(self.root / "verification")
        os.environ["ROMAN_REPO_ROOT"] = str(self.repo)
        os.environ["ROMAN_JOBS_ENABLED"] = "1"
        import jobs
        # Start, pause and stop run a stub script here, so they must not need the science image.
        for name, value in (("_image_present", True), ("_container_paused", None)):
            patcher = patch.object(jobs, name, return_value=value)
            patcher.start()
            self.addCleanup(patcher.stop)
        patcher = patch.object(jobs, "resolve_image", return_value=jobs.PINNED_IMAGE)
        self.real_resolve_image = jobs.resolve_image
        patcher.start()
        self.addCleanup(patcher.stop)
        jobs._PROC = None
        path = jobs.state_path()
        if path.is_file():
            path.unlink()

    def tearDown(self):
        import jobs
        state = jobs._read_state()
        if state and state.get("pid"):
            try:
                os.killpg(int(state["pid"]), signal.SIGKILL)
            except OSError:
                pass
        if jobs._PROC is not None:
            try:
                jobs._PROC.kill()
                jobs._PROC.wait(timeout=2)
            except Exception:
                pass
        jobs._PROC = None
        for key, value in self._env.items():
            if value is None:
                os.environ.pop(key, None)
            else:
                os.environ[key] = value
        self.tmp.cleanup()

    def _status_until(self, wanted, timeout=5):
        import jobs
        deadline = time.time() + timeout
        payload = jobs.status()
        while time.time() < deadline:
            job = payload.get("job") or {}
            if job.get("status") == wanted:
                return payload
            time.sleep(0.05)
            payload = jobs.status()
        return payload

    def test_catalog_lists_allowlisted_scans_and_their_settings(self):
        import jobs
        rows = {row["id"]: row for row in jobs.catalog()}
        self.assertEqual(list(rows), [
            "search", "ranking", "stars", "watch", "releases", "catalog_rank", "few_visit", "movers",
            "movers_again", "stamp_checks", "known_asteroids", "star_catalogs", "class_search",
            "nonperiodic", "stellar", "transits", "offcenter",
        ])
        self.assertEqual(jobs.arguments("catalog_rank", jobs.settings("catalog_rank")), ["1098-f129-wfi09-a"])
        self.assertEqual(jobs.arguments("movers_again", jobs.settings("movers_again")),
                         ["1083-f158-wfi09-a", "1083-f146-wfi09-a"])
        self.assertEqual(jobs.settings("movers_again")["tracks"], "configs/tracks-1083-f106-wfi09-a.json")
        self.assertNotIn("flag", json.dumps(rows))
        for job, row in jobs.CATALOG.items():
            self.assertTrue((ROOT / row["argv"][0]).is_file(), job)
            self.assertEqual(jobs.settings(job), {item["name"]: jobs._value(item, item["default"]) for item in row["params"]})
        with self.assertRaises(ValueError):
            jobs.start("acquire")

    def test_dashboard_settings_match_each_script(self):
        """Defaults and limits on the page are the ones the command line enforces."""
        import jobs
        import roman_lmc_star_checks as checks
        import roman_lmc_variability_ranking as ranking
        kept = {name: getattr(ranking, name) for name in
                ("PERIODS", "MIN_POINTS", "REVIEW_SHARE", "CUTS", "TREND_CORRELATION", "SEED")}
        self.addCleanup(lambda: [setattr(ranking, name, value) for name, value in kept.items()])
        for job, parse in (("ranking", ranking.configure), ("stars", lambda words: dict(changed=checks.configure(words)["changed"]))):
            self.assertEqual(parse(jobs.arguments(job, jobs.settings(job)))["changed"], [], job)
            for item in jobs.CATALOG[job]["params"]:
                if "min" not in item:
                    continue
                for bound, outside in ((item["min"], item["min"]-1), (item["max"], item["max"]+1)):
                    pair = {"min_period_h": ["--max-period-h", "48"], "max_period_h": ["--min-period-h", "0.2"]}.get(item["name"], [])
                    parse([item["flag"], str(bound), *pair])
                    with self.assertRaises(ValueError):
                        jobs.settings(job, {item["name"]: outside})
                    with self.assertRaises(SystemExit), patch("sys.stderr"):
                        parse([item["flag"], str(outside), *pair])

    def test_bad_settings_are_refused_before_anything_starts(self):
        import jobs
        for job, given, message in (
                ("ranking", {"min_points": "many"}, "whole number"), ("ranking", {"min_points": 40.5}, "whole number"),
                ("ranking", {"min_points": True}, "whole number"), ("ranking", {"max_period_h": "nan"}, "a number"),
                ("ranking", {"min_period_h": 5, "max_period_h": 6}, "1.5 times"),
                ("ranking", {"image": "x"}, "Unknown setting"), ("ranking", ["x"], "names and values"),
                ("search", {"include_fresh": "yes"}, "on or off"), ("releases", {"accept": True}, "Unknown setting"),
                ("watch", {"limit": 500}, "between 5 and 25"),
                ("stars", {"stars": ""}, "1 to 4"), ("stars", {"stars": "WFI09-1 WFI09-2 WFI09-3 WFI09-4 WFI09-5"}, "1 to 4"),
                ("stars", {"stars": "WFI09-1;rm -rf /"}, "no stamps"), ("stars", {"stars": "WFI05-83636"}, "no stamps"),
                ("catalog_rank", {"dataset": "Not A List"}, "choose one"),
                ("stamp_checks", {"names": "J1.00000+1.00000 M1.00000+1.00000"}, "not a mix"),
                ("known_asteroids", {"tracks": "configs/other.json"}, "choose one")):
            with self.subTest(job=job, given=given), self.assertRaisesRegex(ValueError, message):
                jobs.start(job, given)
        self.assertFalse(jobs.state_path().is_file())

    def test_settings_reach_the_script_and_the_saved_state(self):
        import jobs
        script = self.repo / "scripts" / "run_roman_lmc_variability_ranking.sh"
        script.write_text('#!/bin/sh\nfor word in "$@"; do echo "[$word]"; done\n')
        script.chmod(0o755)
        started = jobs.start("ranking", {"min_period_h": "0.3", "min_points": "60"})
        self.assertEqual(started["params"]["min_period_h"], .3)
        self.assertEqual(started["container"], "roman-lmc-variability-ranking")
        done = self._status_until("succeeded")
        log = " ".join(done["log"])
        self.assertIn("[--min-period-h] [0.3]", log)
        self.assertIn("[--min-points] [60]", log)
        self.assertEqual(jobs.arguments("search", {"include_fresh": True}), ["--include-fresh"])
        self.assertEqual(jobs.arguments("search", {"include_fresh": False}), [])

    def test_a_release_check_that_finds_new_images_is_a_success(self):
        import jobs
        for job, name in (("releases", "check_mast_lmc_releases.sh"), ("watch", "watch_mast_archive.sh")):
            script = self.repo / "scripts" / name
            for code, wanted in ((2, "succeeded"), (0, "succeeded"), (1, "failed")):
                script.write_text(f"#!/bin/sh\necho listed\nexit {code}\n")
                script.chmod(0o755)
                jobs.start(job)
                self.assertEqual(self._status_until(wanted)["job"]["returncode"], code)

    def test_a_scan_that_outlives_the_server_is_judged_by_its_archive(self):
        import jobs
        state = dict(id="x-ranking", job="ranking", pid=2**22+1, status="running", started_at="2026-12-22T10:00:00Z")
        jobs._write_state(state)
        self.assertEqual(jobs.status()["job"]["status"], "failed")
        folder = self.repo / "outputs/roman-lmc-variability-ranking/20261222T100030Z"
        folder.mkdir(parents=True)
        (folder / "SHA256SUMS").write_text("")
        jobs._write_state(state)
        self.assertEqual(jobs.status()["job"]["status"], "succeeded")

    def test_saved_results_are_read_from_sealed_archives(self):
        import hashlib

        from fastapi.testclient import TestClient
        from app import app
        client = TestClient(app, base_url="http://127.0.0.1:8080")
        self.assertIsNone(client.get("/api/results/ranking").json()["run"])
        folder = self.repo / "outputs/roman-lmc-variability-ranking/20261222T100030Z"
        folder.mkdir(parents=True)
        files = {"summary.json": json.dumps(dict(stars_ranked=10, wall_seconds=3, settings=dict(values={"seed": 1}, changed=["seed"]),
                                                review=dict(structured_expected_by_chance=.5))),
                 "review.csv": "name,score\nWFI09-1,9.5\n"}
        for name, text in files.items():
            (folder / name).write_text(text)
        (folder / "SHA256SUMS").write_text("".join(
            f"{hashlib.sha256(text.encode()).hexdigest()}  {name}\n" for name, text in files.items()))
        data = client.get("/api/results/ranking").json()
        self.assertEqual((data["run"], data["rows"][0]["name"], data["changed"]), ("20261222T100030Z", "WFI09-1", ["seed"]))
        for bad in ("/api/results/ranking?run=../../etc", "/api/results/search"):
            self.assertEqual(client.get(bad).status_code, 400)
        (folder / "review.csv").write_text("name,score\nWFI09-1,99\n")
        self.assertEqual(client.get("/api/results/ranking").status_code, 400)

    def test_http_start_takes_settings(self):
        from fastapi.testclient import TestClient
        from app import app
        client = TestClient(app, base_url="http://127.0.0.1:8080")
        local = {"X-Aeterna-Request": "1"}
        for body in (b"{not json", b"\xff\xfe"):
            self.assertEqual(client.post("/api/jobs?job=ranking", headers=local, content=body).status_code, 400)
        refused = client.post("/api/jobs?job=ranking", headers=local, json={"params": {"min_points": 1}})
        self.assertEqual(refused.status_code, 400)
        self.assertIn("between 24 and 400", refused.json()["detail"])
        self.assertEqual(client.post("/api/jobs?job=ranking", json={"params": {}}).status_code, 403)

    def test_failed_job_shows_log_error_not_stale_pipeline(self):
        import jobs
        self.script.write_text(
            "#!/bin/sh\necho \"docker: Error response from daemon: No such image: sha256:dead\"\nexit 125\n"
        )
        jobs.start("search")
        done = self._status_until("failed")
        self.assertEqual(done["job"]["status"], "failed")
        self.assertIn("No such image", done["error"])
        self.assertIsNone(done["pipeline"]["run"])

    def test_resolve_image_falls_back_then_reports_a_missing_image(self):
        import jobs
        absent = Mock(returncode=1)
        with patch.dict(os.environ), patch.object(jobs, "_docker", return_value=absent):
            os.environ.pop("ROMAN_DISCOVERY_IMAGE", None)
            self.assertEqual(self.real_resolve_image(), jobs.FALLBACK_IMAGE)
            with patch.object(jobs, "_image_present", return_value=False):
                with self.assertRaisesRegex(FileNotFoundError, "not on this computer"):
                    self.real_resolve_image()

    def test_a_hung_docker_or_ps_is_not_fatal(self):
        import jobs
        hung = subprocess.TimeoutExpired("docker", 5)
        with patch.object(jobs, "run_cmd", side_effect=hung):
            self.assertIsNone(jobs._docker("info"))
            self.assertEqual(jobs._process_state(os.getpid()), "")

    def test_download_is_checked_against_the_archive_digest(self):
        import hashlib
        import io
        import sources
        body = b"#ASDF 1.0.0 fixture"
        dest = self.root / "inbox" / "exposure.asdf"

        def fetch(sha256=None, md5=None):
            response = io.BytesIO(body)
            response.headers = {"Content-Length": str(len(body))}
            with patch.object(sources, "_cloud_download", return_value=("https://x.amazonaws.com/a", sha256, md5)), \
                    patch.object(sources, "urlopen", return_value=response):
                return sources.transfer_product("exposure.asdf", dest, lambda _n: None)

        sources._STOP.clear()
        for bad in (dict(sha256="0" * 64), dict(md5="0" * 32)):
            with self.assertRaisesRegex(sources.ArchiveError, "does not match"):
                fetch(**bad)
            self.assertEqual(list(dest.parent.iterdir()), [])
        self.assertEqual(fetch(sha256=hashlib.sha256(body).hexdigest()), len(body))
        self.assertEqual(dest.read_bytes(), body)
        with self.assertRaisesRegex(sources.ArchiveError, "no SHA-256 or MD5"):
            fetch()

    def test_cached_download_is_rechecked_against_the_archive_digest(self):
        import hashlib
        import sources
        body = b"#ASDF cached exposure"
        dest = self.root / "inbox" / "r0101800000000000001_0001_wfi09_f146_cal.asdf"
        dest.parent.mkdir(parents=True, exist_ok=True)
        dest.write_bytes(body)
        digest = hashlib.sha256(body).hexdigest()
        with patch.object(sources, "_cloud_download", return_value=("https://x.amazonaws.com/a", digest, None)):
            sources._verify_local_product(dest, digest, None)
            with self.assertRaisesRegex(sources.ArchiveError, "does not match"):
                sources._verify_local_product(dest, "0" * 64, None)
        dest.write_bytes(b"NOTASDF")
        with self.assertRaisesRegex(sources.ArchiveError, "not a Roman ASDF"):
            sources._verify_local_product(dest, digest, None)
        with self.assertRaisesRegex(sources.ArchiveError, "no SHA-256 or MD5"):
            sources._verify_local_product(dest, None, None)

    def test_a_corrupt_cached_download_is_replaced_and_the_batch_continues(self):
        import hashlib
        import sources
        good = b"#ASDF good exposure"
        digest = hashlib.sha256(good).hexdigest()
        names = [f"r010180200100100219{index}_0001_wfi09_f146_cal.asdf" for index in range(3)]
        data = self.root / "archives"
        inbox = data / "mast-inbox"
        inbox.mkdir(parents=True)
        (inbox / names[0]).write_bytes(good)
        (inbox / names[1]).write_bytes(b"#ASDF truncated")
        fetched = []

        def transfer(name, dest, progress):
            fetched.append(name)
            dest.write_bytes(good)

        def run(lookup, send=transfer):
            fetched.clear()
            sources.reset_for_tests()
            with patch.dict(os.environ, ROMAN_DATA_ROOT=str(data)), \
                    patch.object(sources, "_cloud_download", side_effect=lookup):
                return sources.perform_download(names, send)

        try:
            self.assertEqual(run(lambda _name: ("https://x.amazonaws.com/a", digest, None)), (3, 0))
            self.assertEqual(fetched, names[1:])
            self.assertEqual({path.read_bytes() for path in inbox.iterdir()}, {good})

            # MAST unavailable for one file: keep the unchecked copy and go on.
            def flaky(name):
                if name == names[0]:
                    raise sources.ArchiveError("MAST unavailable")
                return "https://x.amazonaws.com/a", digest, None

            self.assertEqual(run(flaky), (2, 1))
            self.assertEqual(fetched, [])
            self.assertTrue((inbox / names[0]).is_file())
        finally:
            browser._source_downloads_cached.cache_clear()
            sources.reset_for_tests()

    def test_view_only_refuses_start(self):
        import jobs
        os.environ["ROMAN_JOBS_ENABLED"] = "0"
        with self.assertRaises(PermissionError):
            jobs.start("search")

    def test_start_succeeds_and_tails_log(self):
        import jobs
        payload = jobs.start("search")
        self.assertEqual(payload["status"], "running")
        done = self._status_until("succeeded")
        self.assertEqual(done["job"]["status"], "succeeded")
        self.assertEqual(done["job"]["returncode"], 0)
        self.assertTrue(any("searching" in line for line in done["log"]))
        self.assertIsNone(done["pipeline"]["run"])
        self.assertEqual(done["scan"]["alerts"], 2)
        self.assertEqual(done["scan"]["findings"][0]["display_name"], "WFI09-4732")

    def test_cancel_stops_a_running_search(self):
        import jobs
        self.script.write_text("#!/bin/sh\necho hold\nexec sleep 30\n")
        jobs.start("search")
        stopped = jobs.cancel()
        self.assertEqual(stopped["status"], "failed")
        self.assertFalse(jobs._alive(stopped["pid"]))

    def test_pause_and_resume_a_running_search(self):
        import jobs
        self.script.write_text("#!/bin/sh\necho hold\nexec sleep 30\n")
        started = jobs.start("search")
        paused = jobs.pause()
        self.assertEqual(paused["status"], "paused")
        self.assertTrue(jobs._alive(started["pid"]))
        state = __import__("subprocess").check_output(
            ["ps", "-o", "state=", "-p", str(started["pid"])], text=True
        )
        self.assertIn("T", state.upper())
        resumed = jobs.resume()
        self.assertEqual(resumed["status"], "running")
        live = jobs.status()
        self.assertEqual(live["job"]["status"], "running")
        with self.assertRaisesRegex(ValueError, "already running"):
            jobs.start("search")
        stopped = jobs.cancel()
        self.assertEqual(stopped["status"], "failed")

    def test_jobs_status_stays_up_when_the_ledger_is_busy(self):
        from unittest.mock import patch
        import browser as ledger
        import jobs
        try:
            from fastapi.testclient import TestClient
            import app as webapp
        except ImportError:
            self.skipTest("fastapi TestClient unavailable")
        client = TestClient(webapp.app, base_url="http://127.0.0.1:8080")
        first = client.get("/api/jobs")
        self.assertEqual(first.status_code, 200)
        self.assertTrue(first.json()["pipeline"]["events"])
        with patch.object(ledger, "live_scan", side_effect=sqlite3.OperationalError("database is locked")):
            busy = client.get("/api/jobs")
        self.assertEqual(busy.status_code, 200)
        self.assertTrue(busy.json()["pipeline"]["events"])
        self.assertIn("busy", busy.json()["error"])
        jobs._LAST_SCAN = None

    def test_http_pause_resume(self):
        try:
            from fastapi.testclient import TestClient
            import app as webapp
        except ImportError:
            self.skipTest("fastapi TestClient unavailable")
        self.script.write_text("#!/bin/sh\necho hold\nexec sleep 30\n")
        client = TestClient(webapp.app, base_url="http://127.0.0.1:8080", headers={"X-Aeterna-Request": "1"})
        self.assertEqual(client.post("/api/jobs?job=search").status_code, 200)
        paused = client.post("/api/jobs/pause")
        self.assertEqual(paused.status_code, 200)
        self.assertEqual(paused.json()["status"], "paused")
        live = client.get("/api/jobs")
        self.assertEqual(live.json()["job"]["status"], "paused")
        self.assertEqual(live.json()["scan"]["alerts"], 2)
        resumed = client.post("/api/jobs/resume")
        self.assertEqual(resumed.status_code, 200)
        self.assertEqual(resumed.json()["status"], "running")
        self.assertEqual(client.post("/api/jobs/stop").status_code, 200)

    def test_rejects_a_second_running_search(self):
        import jobs
        self.script.write_text("#!/bin/sh\nexec sleep 30\n")
        jobs.start("search")
        with self.assertRaisesRegex(ValueError, "already running"):
            jobs.start("search")

    def test_http_start_and_stop(self):
        try:
            from fastapi.testclient import TestClient
            import app as webapp
        except ImportError:
            self.skipTest("fastapi TestClient unavailable")
        self.script.write_text("#!/bin/sh\necho hold\nexec sleep 30\n")
        client = TestClient(webapp.app, base_url="http://127.0.0.1:8080", headers={"X-Aeterna-Request": "1"})
        started = client.post("/api/jobs?job=search")
        self.assertEqual(started.status_code, 200)
        self.assertEqual(started.json()["status"], "running")
        live = client.get("/api/jobs")
        self.assertTrue(live.json()["enabled"])
        stopped = client.post("/api/jobs/stop")
        self.assertEqual(stopped.status_code, 200)
        self.assertEqual(stopped.json()["status"], "failed")

    def test_job_posts_require_the_local_header(self):
        try:
            from fastapi.testclient import TestClient
            import app as webapp
        except ImportError:
            self.skipTest("fastapi TestClient unavailable")
        self.script.write_text("#!/bin/sh\nexec sleep 30\n")
        client = TestClient(webapp.app, base_url="http://127.0.0.1:8080")
        denied = client.post("/api/jobs?job=search")
        self.assertEqual(denied.status_code, 403)
        allowed = client.post(
            "/api/jobs?job=search", headers={"X-Aeterna-Request": "1"}
        )
        self.assertEqual(allowed.status_code, 200)
        self.assertEqual(
            client.post("/api/jobs/stop").status_code, 403
        )
        self.assertEqual(
            client.post(
                "/api/jobs/stop", headers={"X-Aeterna-Request": "1"}
            ).status_code,
            200,
        )

    def test_same_second_run_counts_and_success_is_kept(self):
        import jobs
        with sqlite3.connect(self.disc / "progress.sqlite3") as db:
            db.execute(
                "UPDATE runs SET status='succeeded', "
                "started_at='2026-12-17T12:00:00.250Z', "
                "finished_at='2026-12-17T12:00:03Z' WHERE id=1"
            )
        jobs._write_state(dict(
            id="same-second", job="search", pid=999999, status="running",
            started_at="2026-12-17T12:00:00Z", returncode=None,
            log_path=str(self.disc / "missing.log"),
        ))
        payload = jobs.status()
        self.assertEqual(payload["job"]["status"], "succeeded")
        self.assertEqual(payload["job"]["returncode"], 0)
        self.assertEqual(
            payload["pipeline"]["events"][-1]["details"]["patch"],
            "wfi09-development",
        )

    def test_dead_job_without_a_matching_run_is_failed(self):
        import jobs
        jobs._write_state(dict(
            id="orphan", job="search", pid=999999, status="running",
            started_at="2026-12-17T18:00:00Z", returncode=None,
            log_path=str(self.disc / "missing.log"),
        ))
        payload = jobs.status()
        self.assertEqual(payload["job"]["status"], "failed")
        self.assertEqual(payload["job"]["returncode"], 1)
        self.assertIsNone(payload["pipeline"]["run"])

    def test_parallel_starts_launch_one_search(self):
        import jobs
        self.script.write_text("#!/bin/sh\nexec sleep 30\n")
        errors = []
        started = []

        def go():
            try:
                started.append(jobs.start("search")["pid"])
            except ValueError as exc:
                errors.append(str(exc))

        threads = [threading.Thread(target=go) for _ in range(2)]
        for thread in threads:
            thread.start()
        for thread in threads:
            thread.join(timeout=10)
        self.assertEqual(len(started), 1, errors)
        self.assertEqual(len(errors), 1)
        self.assertIn("already running", errors[0])
        jobs.cancel()


if __name__ == "__main__":
    unittest.main()
