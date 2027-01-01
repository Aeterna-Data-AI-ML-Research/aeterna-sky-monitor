"""Whole-archive watcher. No live archive calls."""
import io
import json
import struct
import sys
import tempfile
import unittest
from contextlib import redirect_stderr, redirect_stdout
from datetime import datetime, timezone
from pathlib import Path
from unittest.mock import patch
from urllib.error import HTTPError
from urllib.parse import parse_qs, urlsplit

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / "scripts"))

import mast_tap  # noqa: E402
import watch_mast_archive as watch  # noqa: E402

NOW = datetime(2027, 1, 1, 9, 0, tzinfo=timezone.utc)
HALF = .0625


def square(ra, dec, half=HALF):
    return f"POLYGON {ra-half} {dec-half} {ra+half} {dec-half} {ra+half} {dec+half} {ra-half} {dec+half}"


def exposure(number, program="1098", optical="F129", detector="wfi09", ra=10., dec=1., start=61392., **extra):
    return dict(obs_id=f"r0{program}{number:014d}_0001_{detector}_{optical.lower()}", program=program, filter=optical,
                t_min=start, t_exptime=285., s_region=square(ra, dec), **extra)


class Archive:
    """Answers the watcher's three queries from a list of rows."""

    def __init__(self, rows):
        self.rows, self.queries, self.short = rows, [], False

    def __call__(self, request, timeout=0):
        query = parse_qs(urlsplit(request.full_url).query)["QUERY"][0]
        self.queries.append(query)
        if "COUNT(DISTINCT" in query:
            out = ["proposal_id,filters,n,t_first,t_last"]
            for program, optical in sorted({(row["program"], row["filter"]) for row in self.rows}):
                times = [row["t_min"] for row in self.rows if (row["program"], row["filter"]) == (program, optical)]
                out.append(f"{program},{optical},{len(times)},{min(times)},{max(times)}")
        elif "MIN(obs_title)" in query:
            out = ["proposal_id,title"] + [f"{program},Title {program}"
                                           for program in sorted({row["program"] for row in self.rows})]
        else:
            rows = [row for row in self.rows
                    if f"proposal_id='{row['program']}' AND filters='{row['filter']}'" in query]
            out = ["obs_id,t_min,t_exptime,s_region"]
            out += [f"{row['obs_id']},{row['t_min']},{row['t_exptime']},{row['s_region']}"
                    for row in rows[:-1 if self.short else None]]
        return io.BytesIO("\n".join(out + [""]).encode())


class Footprints(unittest.TestCase):
    def test_a_detector_covers_its_own_area(self):
        cells = list(watch.covered_cells(watch.parse_region(square(150., 0., .25))))
        self.assertEqual(len(cells), round((.5 / watch.STEP) ** 2))
        self.assertEqual(len(set(cells)), len(cells))

    def test_cells_keep_their_size_away_from_the_equator(self):
        half = .25 / .5                                       # Half a degree on the sky at declination 60.
        region = f"POLYGON {150-half} 59.75 {150+half} 59.75 {150+half} 60.25 {150-half} 60.25"
        self.assertAlmostEqual(len(list(watch.covered_cells(watch.parse_region(region)))), 100, delta=8)

    def test_a_footprint_across_zero_right_ascension_stays_small(self):
        corners = watch.parse_region("POLYGON 359.9 1 0.1 1 0.1 1.2 359.9 1.2")
        cells = set(watch.covered_cells(corners))
        self.assertEqual(len(cells), 16)
        self.assertTrue(all(0 <= column < watch.row_columns(row) for row, column in cells))
        self.assertEqual(len(list(watch.clusters(cells))), 1)
        ra, dec = watch.sky_centre(cells)
        self.assertAlmostEqual((ra + 180) % 360, 180, places=1)
        self.assertAlmostEqual(dec, 1.1, places=1)

    def test_bad_footprints_are_refused(self):
        for text in (None, "", "CIRCLE 1 2 3", "POLYGON 1 2 3", "POLYGON 1 2 3 4 5 6", "POLYGON a b c d e f g h"):
            self.assertIsNone(watch.parse_region(text), text)
        self.assertEqual(len(watch.parse_region("POLYGON ICRS 1 1 2 1 2 2 1 2 1 1")), 4)

    def test_epochs_split_at_half_an_hour(self):
        minute = 1 / 1440
        self.assertEqual(watch.epochs([]), 0)
        self.assertEqual(watch.epochs([0, 6*minute, 12*minute]), 1)
        self.assertEqual(watch.epochs([0, 6*minute, 40*minute, 46*minute, 1]), 3)

    def test_ecliptic_latitude(self):
        self.assertAlmostEqual(watch.ecliptic_latitude(0, 0), 0, places=6)
        self.assertAlmostEqual(watch.ecliptic_latitude(270, 66.5607), 90, places=3)
        self.assertAlmostEqual(watch.ecliptic_latitude(90, 23.4393), 0, places=3)


class Watching(unittest.TestCase):
    def setUp(self):
        folder = tempfile.TemporaryDirectory()
        self.addCleanup(folder.cleanup)
        self.root = Path(folder.name)
        self.store, self.reports = self.root / "state/watch.sqlite3", self.root / "reports"

    def run_watch(self, archive, now=NOW):
        return watch.run(self.store, self.reports, opener=archive, now=now)

    def later(self, minutes):
        return datetime.fromtimestamp(NOW.timestamp() + 60*minutes, timezone.utc)

    def dense(self, count=60, **where):
        first = 1000 * int(where.get("ra", 0))               # Keeps names unique between positions.
        return [exposure(first + k, start=61392 + k * .01, **where) for k in range(count)]

    def test_shifted_exposures_are_counted_as_repeats_of_the_sky_they_share(self):
        # Five pointings, each shifted by half a detector and an hour apart: no two centres agree.
        rows = [exposure(k, ra=10 + (k % 2) * HALF, dec=1 + (k // 2) * HALF / 2, start=61392 + k / 24) for k in range(5)]
        report = self.run_watch(Archive(rows))
        self.assertEqual([row["kind"] for row in report["regions"]][:1], ["few-visit"])
        self.assertEqual(report["regions"][0]["all_filters"]["exposures_max"], 5)
        self.assertGreaterEqual(report["regions"][0]["all_filters"]["epochs"], 4)

    def test_dense_few_visit_and_one_pass(self):
        rows = self.dense() + [
            exposure(k, "1400", optical, ra=40, start=61398 + k) for k, optical in enumerate(["F087", "F106", "F129"] * 2)
        ] + [exposure(k, "1410", ra=80, start=61399 + k / 300) for k in range(3)]
        report = self.run_watch(Archive(rows))
        self.assertEqual({row["program"]: row["kind"] for row in report["regions"]},
                         {"1098": "dense", "1400": "few-visit", "1410": "one-pass"})
        dense = report["regions"][0]
        self.assertEqual(dense["filters"]["F129"]["exposures"], 60)
        self.assertEqual(dense["filters"]["F129"]["exposure_s"], 285)
        self.assertEqual(dense["title"], "Title 1098")

    def test_news_is_reported_once(self):
        archive = Archive(self.dense())
        first = self.run_watch(archive)
        self.assertTrue(first["baseline"])
        self.assertEqual(first["added"], [])
        archive.rows = archive.rows + [exposure(k, start=61400 + k * .01) for k in range(100, 107)]
        second = self.run_watch(archive, self.later(1))
        self.assertEqual([(row["program"], row["filter"], row["files"]) for row in second["added"]], [("1098", "F129", 7)])
        self.assertEqual(second["regions"][0]["new_exposures"], 7)
        self.assertIn("7 new exposures", watch.render(second))
        queries = len(archive.queries)
        third = self.run_watch(archive, self.later(2))
        self.assertEqual(third["added"], [])
        self.assertEqual(third["previous_check"], second["checked_at"])
        self.assertIn("Nothing new", watch.render(third))
        self.assertEqual(len(archive.queries) - queries, 2, "unchanged groups must not be read again")

    def test_a_replaced_exposure_is_read_again_when_the_count_stays_the_same(self):
        archive = Archive(self.dense())
        self.run_watch(archive)
        archive.rows = archive.rows[:-1] + [exposure(999, start=61410)]
        report = self.run_watch(archive, self.later(1))
        self.assertEqual([(row["program"], row["files"]) for row in report["added"]], [("1098", 1)])
        self.assertEqual([(row["program"], row["files"]) for row in report["removed"]], [("1098", 1)])

    def test_a_failed_check_loses_no_news(self):
        archive = Archive(self.dense())
        self.run_watch(archive)
        archive.rows = archive.rows + [exposure(500, start=61400)]
        archive.short = True
        with self.assertRaisesRegex(mast_tap.QueryIncomplete, "60 rows, the archive lists 61"):
            self.run_watch(archive, self.later(1))
        archive.short = False
        with patch.object(watch, "write_whole", side_effect=OSError("disk full")), self.assertRaises(OSError):
            self.run_watch(archive, self.later(2))
        self.assertEqual([row["files"] for row in self.run_watch(archive, self.later(3))["added"]], [1])

    def test_withdrawn_files_leave_the_local_copy(self):
        archive = Archive(self.dense() + [exposure(1, "1400", "F087")])
        self.run_watch(archive)
        archive.rows = archive.rows[:59]
        report = self.run_watch(archive, self.later(1))
        self.assertEqual({(row["program"], row["files"]) for row in report["removed"]}, {("1098", 1), ("1400", 1)})
        self.assertIn("Withdrawn: 1 files of program 1400", watch.render(report))

    def test_darks_and_spectra_are_counted_but_not_mapped(self):
        rows = self.dense() + [exposure(1, "1025", "DARK"), exposure(2, "1042", "GRISM")]
        report = self.run_watch(Archive(rows))
        self.assertEqual(report["other_files"], {"DARK": 1, "GRISM": 1})
        self.assertEqual({row["program"] for row in report["regions"]}, {"1098"})

    def test_sky_shared_between_programs_is_noted(self):
        report = self.run_watch(Archive(self.dense() + self.dense(50, program="1092", optical="F184")))
        self.assertEqual({row["program"]: row["also_in_programs"] for row in report["regions"]},
                         {"1098": ["1092"], "1092": ["1098"]})

    def test_exit_codes(self):
        report = self.run_watch(Archive(self.dense()))
        quiet = dict(report, baseline=False, added=[])
        for given, code in ((report, 2), (quiet, 0), (dict(quiet, added=[dict(program="1", title="", filter="F062", files=1)]), 2)):
            with patch.object(watch, "run", return_value=given), redirect_stdout(io.StringIO()):
                self.assertEqual(watch.main(["run"]), code)
        with patch.object(watch, "run", side_effect=mast_tap.QueryIncomplete("down")), redirect_stderr(io.StringIO()) as err:
            self.assertEqual(watch.main(["run"]), 1)
        self.assertIn("down", err.getvalue())

    def test_frozen_lists_are_checked_and_never_overwritten(self):
        self.run_watch(Archive(self.dense() + self.dense(5, detector="wfi10", ra=10.2) + self.dense(9, ra=50)))
        folder = self.root / "datasets"
        args = ("trial-a", "1098", "F129", "WFI09", 10, 1, .3, self.store, folder, NOW)
        path, dataset = watch.freeze(*args)
        self.assertEqual(dataset["count"], 60)
        self.assertEqual(watch.load_dataset(path)["exposures_sha256"], dataset["exposures_sha256"])
        with self.assertRaisesRegex(ValueError, "never overwritten"):
            watch.freeze(*args)
        edited = json.loads(path.read_text())
        edited["exposures"][0]["t_min"] += 1
        path.write_text(json.dumps(edited))
        with self.assertRaisesRegex(ValueError, "edited after"):
            watch.load_dataset(path)
        for bad in ("../escape", "UPPER", ""):
            with self.assertRaisesRegex(ValueError, "Dataset names"):
                watch.freeze(bad, *args[1:])
        with self.assertRaisesRegex(ValueError, "No exposures"):
            watch.freeze("empty-one", "1098", "F129", "WFI09", 200, 1, .3, self.store, folder, NOW)

    def test_a_position_can_be_followed_across_detectors(self):
        square = (359.9, 1.0, 360.1, 1.0, 360.1, 1.2, 359.9, 1.2)
        self.assertTrue(watch.covers(square, 0.05, 1.1))
        self.assertTrue(watch.covers(square, 359.95, 1.1))
        self.assertFalse(watch.covers(square, 0.2, 1.1))
        store = self.root / "small.sqlite3"
        db = watch.connect(store)
        for k, (detector, dec) in enumerate((("WFI01", 1.0), ("WFI02", 1.05), ("WFI03", 5.0))):
            corners = struct.pack("<8d", 10, dec, 10.2, dec, 10.2, dec + .2, 10, dec + .2)
            db.execute("INSERT INTO exposure VALUES (?,?,?,?,?,?,?,1)", (f"e{k}", "1400", "F087", detector, 61400 + k, 294.1, corners))
        db.execute("INSERT INTO run VALUES (1, '2027-01-01T00:00:00Z', '{}')")
        db.commit()
        db.close()
        _path, dataset = watch.freeze("deep-a", "1400", "F087", "ANY", 10.1, 1.1, .3, store, self.root / "datasets", NOW)
        self.assertEqual([row["obs_id"] for row in dataset["exposures"]], ["e0", "e1"])
        self.assertEqual(dataset["selection"], dict(ra=10.1, dec=1.1, covering=True))


class CatalogClient(unittest.TestCase):
    def test_the_servers_explanation_is_kept(self):
        def opener(request, timeout=0):
            raise HTTPError(request.full_url, 400, "Bad", None, io.BytesIO(b"<VOTABLE><INFO>Unexpected token FIRST</INFO></VOTABLE>"))
        with self.assertRaisesRegex(mast_tap.QueryIncomplete, "HTTP 400 .*Unexpected token FIRST"):
            mast_tap.tap_rows("SELECT 1", 10, opener=opener)


if __name__ == "__main__":
    unittest.main()
