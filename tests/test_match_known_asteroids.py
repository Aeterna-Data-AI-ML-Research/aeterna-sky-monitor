"""The known-asteroid lookup against saved answers: nothing here touches the network."""
import io
import json
import sys
import tempfile
import unittest
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "scripts"))

import match_known_asteroids as known  # noqa: E402

STATE = "$$SOE\n2461314.4, A.D. 2026-Sep-30, 1.0019, 1.164E-01, 4.9E-02, -2.4E-03, 1.56E-02, 6.8E-03,\n$$EOE"
TRACK = dict(name="M1", ra_deg=303.5, dec_deg=-19.85, time_mjd=61313.9, rate_arcsec_per_hour=12.0, angle_deg=90.0)


def row(name, ra, dec, east, north):
    return [name, ra, dec, "0.", "0.", "0.", "22.7", str(east), str(north)]


class KnownAsteroids(unittest.TestCase):
    def match(self, rows, count=None, state=STATE, tracks=(TRACK,), direct="303.5, -19.85,"):
        asked = []

        def opener(url, timeout=0):
            asked.append(url)
            if "OBSERVER" in url:
                answer = dict(result=f"$$SOE\n2026-Sep-30, , , {direct}\n$$EOE")
                return io.BytesIO(json.dumps(answer).encode())
            answer = dict(result=state) if "horizons" in url else dict(n_second_pass=len(rows) if count is None else count, data_second_pass=rows)
            return io.BytesIO(json.dumps(answer).encode())
        with tempfile.TemporaryDirectory() as folder:
            path = Path(folder) / "tracks.json"
            path.write_text(json.dumps(dict(schema="frozen-tracks-1", tracks=list(tracks))))
            return known.match(path, opener), asked

    def test_place_and_motion_must_both_agree(self):
        here = ("20:14:00.00", "-19 51'00.0\"")
        result, asked = self.match([row("(A)", *here, 12.1, .2)])
        self.assertEqual(result["tracks_checked"][0]["result"], "KNOWN")
        self.assertIn("xobs-hel=1.0019", asked[1])          # "xobs" would mean km from the Earth's centre
        self.assertNotIn("xobs=", asked[1])
        self.assertIn("fov-dec-center=M19-51-00.00", asked[1])
        self.assertEqual(self.match([row("(A)", *here, -5, 2)])[0]["tracks_checked"][0]["result"], "NO_KNOWN_OBJECT")
        far = self.match([row("(A)", "20:14:02.00", here[1], 12, 0)])[0]["tracks_checked"][0]
        self.assertEqual((far["result"], far["nearest"]), ("NO_KNOWN_OBJECT", "(A)"))
        self.assertAlmostEqual(far["off_arcsec"], 28.2, delta=.2)

    def test_the_lookup_is_repeated_from_roman_directly(self):
        listed = [row("12 (B)", "20:14:00.00", "-19 51'00.0\"", 5, 5), row("(A)", "20:14:09.00", "-19 51'00.0\"", 5, 5)]
        result, asked = self.match(listed)
        self.assertEqual(result["cross_check"], dict(name="12 (B)", off_arcsec=0.0))
        self.assertIn("500%40-211", asked[2])
        with self.assertRaisesRegex(known.LookupFailed, "differ by"):
            self.match(listed, direct="303.26, -19.85,")
        self.assertIsNone(self.match(listed[1:])[0]["cross_check"])

    def test_an_empty_field_is_an_answer_and_a_broken_reply_is_not(self):
        self.assertEqual(self.match([])[0]["tracks_checked"][0]["nearest"], None)
        for broken in (dict(count=3), dict(state="No ephemeris"), dict(state=STATE.replace("1.0019", "9.0"))):
            with self.assertRaises(known.LookupFailed):
                self.match([], **broken)

    def test_angles(self):
        self.assertAlmostEqual(known.angle("20:14:26.33"), 303.609708, places=5)
        self.assertAlmostEqual(known.angle("-19 54'32.5\""), -19.909028, places=5)
        self.assertAlmostEqual(known.angle("-00 30'00.0\""), -.5)
        self.assertEqual(known.sexagesimal(303.5, True), "20-14-00.00")
        self.assertEqual(known.sexagesimal(-.5), "M00-30-00.00")
        self.assertEqual(known.sexagesimal(59.999999 / 3600 + 1), "01-01-00.00")


if __name__ == "__main__":
    unittest.main()
