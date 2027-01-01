"""Catalog-only MAST LMC release checker. No live archive calls."""
import io
import json
import sys
import tempfile
import unittest
from pathlib import Path
from unittest.mock import patch
from urllib.error import HTTPError

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / "scripts"))
sys.path.insert(0, str(ROOT / "web/discovery-browser"))

import check_mast_lmc_releases as check  # noqa: E402
import sources  # noqa: E402


class TapCompleteness(unittest.TestCase):
    def test_tap_hits_maxrec_fail_loudly(self):
        rows = "obs_id,t_min,t_max\n" + "\n".join(
            f"r010180200100100{i:04d}_0001_wfi09_f146,61361,61361" for i in range(3)
        ) + "\n"

        def opener(request, timeout=0):
            return io.BytesIO(rows.encode())

        with self.assertRaisesRegex(check.QueryIncomplete, "MAXREC"):
            check.tap_rows("SELECT obs_id FROM ivoa.obscore", maxrec=3, opener=opener)

    def test_tap_error_votable_fails(self):
        body = b'<VOTABLE><INFO name="QUERY_STATUS" value="ERROR">boom</INFO></VOTABLE>'

        def opener(request, timeout=0):
            return io.BytesIO(body)

        with self.assertRaisesRegex(check.QueryIncomplete, "TAP error"):
            check.tap_rows("SELECT obs_id FROM ivoa.obscore", maxrec=10, opener=opener)

    def test_allow_empty_later_query(self):
        def opener(request, timeout=0):
            return io.BytesIO(b"obs_id,t_min,t_max\n")

        self.assertEqual(
            check.tap_rows("SELECT obs_id FROM ivoa.obscore", maxrec=10, opener=opener, allow_empty=True),
            [],
        )


class SearchListingCap(unittest.TestCase):
    def test_fetch_program_fails_when_the_row_cap_is_hit(self):
        sources.reset_for_tests()
        page = [{"fileSetName": f"r010180200100100{i:04d}_0001_wfi09_f146",
                 "program": 1018, "detector": "WFI09", "optical_element": "F146"}
                for i in range(sources.PAGE)]
        calls = {"n": 0}

        def fake_read(url, payload=None):
            calls["n"] += 1
            return {"results": page}

        with patch.object(sources, "_read_json", fake_read), \
             patch.object(sources, "MAX_LISTING_ROWS", sources.PAGE):
            with self.assertRaisesRegex(sources.ArchiveError, "incomplete"):
                sources.fetch_program("1018")
        self.assertGreaterEqual(calls["n"], 1)
        sources.reset_for_tests()


class CompareInventory(unittest.TestCase):
    def test_unchanged_m_and_q_are_not_new(self):
        tap_m = dict(visits=865, rows=15570, wfi09=865)
        tap_q = dict(visits=93, rows=1674, wfi09=93)
        search_m = dict(files=15570)
        search_q = dict(files=1674)
        official_m = dict(visits=795, live_sha256=check.LAST_INVENTORY["visits_M_sha256"])
        official_q = dict(visits=744, live_sha256=check.LAST_INVENTORY["visits_Q_sha256"])
        self.assertEqual(
            check.compare(tap_m, tap_q, search_m, search_q, official_m, official_q, []),
            [],
        )

    def test_later_lmc_program_is_new(self):
        tap_m = dict(visits=865, rows=15570, wfi09=865)
        tap_q = dict(visits=93, rows=1674, wfi09=93)
        later = [dict(program="1028", visit="0102821030001001001", filter="F146")]
        new = check.compare(
            tap_m, tap_q, dict(files=15570), dict(files=1674),
            dict(visits=795, live_sha256=check.LAST_INVENTORY["visits_M_sha256"]),
            dict(visits=744, live_sha256=check.LAST_INVENTORY["visits_Q_sha256"]),
            later,
        )
        self.assertTrue(any("1028" in item for item in new))

    def test_search_tap_mismatch_is_incomplete(self):
        official = dict(visits=795, live_sha256=check.LAST_INVENTORY["visits_M_sha256"])
        with patch.object(check, "official_csv", return_value=official), \
             patch.object(check, "tap_program_f146", side_effect=[
                 dict(visits=865, rows=15570, wfi09=865), dict(visits=93, rows=1674, wfi09=93)]), \
             patch.object(check, "tap_later_lmc", return_value=([], {})), \
             patch.object(check, "search_program", side_effect=[dict(files=15569), dict(files=1674)]), \
             patch.object(check, "local_cal_asdf", return_value=dict(files=0, groups={})):
            with self.assertRaisesRegex(check.QueryIncomplete, "!= TAP"):
                check.run_check(last=check.LAST_INVENTORY)


class LaterListings(unittest.TestCase):
    ROWS = (
        "obs_id,t_min,t_max,s_ra,s_dec\n"
        "r0102821030001001001_0001_wfi09_f146,61382.81,61382.82,80.33,-69.13\n"
        "r0103904002001003001_0001_wfi09_dark,61374.86,61374.87,80.21,-69.18\n"
        "r0102821030001001001_0001_wfi09_grism,61382.90,61382.91,80.33,-69.13\n"
    )

    def later(self):
        return check.tap_later_lmc(opener=lambda request, timeout=0: io.BytesIO(self.ROWS.encode()))

    def report(self, last, step=None):
        later, programs = self.later()
        counts = dict(visits=865, rows=15570, wfi09=865, t_max_utc="2026-11-30T20:36:14Z")
        official = dict(visits=795, live_sha256=last["visits_M_sha256"])
        images = [item["product"] for item in later if item["filter"] == "F146"]
        return dict(
            new_listings=[item["product"] for item in check.unseen_images(later, last)],
            official=dict(M=official, Q=official),
            tap={"1018_f146": counts, "1006_f146": counts,
                 "after_dataset_m": dict(image_products=images, programs=programs)},
        )

    def test_darks_and_spectra_are_not_new_images(self):
        later, programs = self.later()
        unseen = check.unseen_images(later, check.LAST_INVENTORY | {"later_products": []})
        self.assertEqual([item["product"] for item in unseen],
                         ["r0102821030001001001_0001_wfi09_f146_cal.asdf"])
        self.assertEqual(programs["1039"]["filters"], {"DARK": 1})

    def test_accepted_listings_are_reported_once(self):
        with tempfile.TemporaryDirectory() as temp:
            inventory = Path(temp) / "inventory.json"
            inventory.write_text(json.dumps(check.LAST_INVENTORY | {"later_products": []}))
            with patch.object(check, "run_check", side_effect=self.report), \
                    patch.object(check, "render", return_value=""):
                arguments = ["--inventory", str(inventory)]
                self.assertEqual(check.main(arguments), 2)
                self.assertEqual(check.main(arguments), 2)
                self.assertEqual(check.main(arguments + ["--accept"]), 2)
                self.assertEqual(check.main(arguments), 0)
            saved = json.loads(inventory.read_text())
            self.assertEqual(set(saved), set(check.LAST_INVENTORY))
            self.assertEqual([path.name for path in Path(temp).iterdir()], ["inventory.json"])

    def test_a_failed_query_never_changes_the_inventory(self):
        with tempfile.TemporaryDirectory() as temp:
            inventory = Path(temp) / "inventory.json"
            inventory.write_text(json.dumps(check.LAST_INVENTORY))
            before = inventory.read_bytes()
            with patch.object(check, "run_check", side_effect=check.QueryIncomplete("truncated")):
                self.assertEqual(check.main(["--accept", "--inventory", str(inventory)]), 1)
            self.assertEqual(inventory.read_bytes(), before)


class CliGuards(unittest.TestCase):
    def test_refuses_verification_archive_output(self):
        path = ROOT / "outputs/roman-verification/should-not-write.json"
        with self.assertRaisesRegex(check.QueryIncomplete, "roman-verification"):
            check._refuse_archive(path)

    def test_main_returns_1_when_the_query_is_incomplete(self):
        with patch.object(check, "run_check", side_effect=check.QueryIncomplete("truncated")):
            self.assertEqual(check.main([]), 1)

    def test_main_returns_2_when_listings_are_new(self):
        report = {"new_listings": ["program 1028"], "checked_at": "now"}
        with patch.object(check, "run_check", return_value=report), \
             patch.object(check, "render", return_value="new\n"):
            self.assertEqual(check.main([]), 2)

    def test_http_error_is_incomplete(self):
        def opener(request, timeout=0):
            raise HTTPError(request.full_url, 503, "busy", hdrs={}, fp=io.BytesIO())

        with self.assertRaisesRegex(check.QueryIncomplete, "HTTP 503"):
            check.http_get("https://mast.stsci.edu/vo-tap/api/v0.1/caom/sync", opener=opener)


class ParseObs(unittest.TestCase):
    def test_program_detector_filter(self):
        parsed = check.parse_obs("r0101802001001002195_0001_wfi09_f146")
        self.assertEqual(parsed["program"], "1018")
        self.assertEqual(parsed["detector"], "WFI09")
        self.assertEqual(parsed["filter"], "F146")
        self.assertEqual(parsed["product"], "r0101802001001002195_0001_wfi09_f146_cal.asdf")

    def test_unparsed_obs_id_fails(self):
        with self.assertRaisesRegex(check.QueryIncomplete, "Unparsed"):
            check.parse_obs("not-roman")


if __name__ == "__main__":
    unittest.main()
