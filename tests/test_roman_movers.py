"""Linking moving objects on a made-up fixed field: real movers are found, stars and noise are not."""
import json
import sys
import unittest
from pathlib import Path

import numpy as np

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / 'src'))

import roman_mover_check as again  # noqa: E402
import roman_movers as movers  # noqa: E402

RULES = json.loads((ROOT / 'configs/moving_object_v1.json').read_text())
HALF = 200.


def everywhere(place):
    return np.abs(place).max(1) < HALF


class Movers(unittest.TestCase):
    def setUp(self):
        self.rng = np.random.default_rng(4)
        self.hours = np.arange(48)*.086
        self.stars = self.rng.uniform(-HALF, HALF, (600, 2))

    def field(self, objects=(), noise=40):
        out = []
        for hour in self.hours:
            rows = [self.stars+self.rng.normal(0, .02, self.stars.shape), self.rng.uniform(-HALF, HALF, (noise, 2))]
            rows += [(np.array(place)+np.array(speed)*hour+self.rng.normal(0, .03, 2))[None] for place, speed in objects]
            out.append(np.concatenate(rows))
        return out

    def search(self, plane, hours=None):
        keep = movers.leftovers(plane, RULES)
        points = [p[k] for p, k in zip(plane, keep, strict=True)]
        return points, movers.link(points, self.hours if hours is None else hours, RULES, everywhere)

    def test_movers_are_found_with_the_right_speed(self):
        objects = [((-50, 20), (25, 8)), ((60, -80), (-4, 3)), ((0, 100), (0, -45))]
        _points, tracks = self.search(self.field(objects))
        self.assertEqual(len(tracks), 3)
        found = sorted(row['rate'] for row in tracks)
        np.testing.assert_allclose(found, sorted(np.hypot(*speed) for _place, speed in objects), rtol=.01)
        self.assertTrue(all(row['detections'] >= 40 and row['rms'] < .08 for row in tracks))

    def test_stars_and_noise_give_no_track(self):
        points, tracks = self.search(self.field(noise=150))
        self.assertEqual(tracks, [])
        self.assertLess(max(map(len, points)), 160)

    def test_shuffled_times_destroy_a_real_track(self):
        points, tracks = self.search(self.field([((-50, 20), (25, 8))]))
        self.assertEqual(len(tracks), 1)
        self.assertEqual(movers.link(points, self.rng.permutation(self.hours), RULES, everywhere), [])

    def test_slow_objects_are_outside_the_search(self):
        _points, tracks = self.search(self.field([((-50, 20), (.5, .5))]))
        self.assertEqual(tracks, [])

    def test_planted_objects_are_recovered(self):
        points, _tracks = self.search(self.field())
        rows = movers.linking_test(points, self.hours, dict(RULES, planted_rounds=1), self.rng, everywhere, HALF)
        self.assertGreater(sum(r['recovered'] for r in rows)/sum(r['planted'] for r in rows), .9)

    def test_trail_follows_speed_and_direction(self):
        track = np.zeros(10, int)
        row = dict(track=track, rate=36., speed=np.array([36., 0.]))
        length = 36*294/3600
        shape = dict(semimajor=np.array([np.sqrt(.06**2+length**2/12)]), orientation_sky=np.array([88.]))
        out = movers.trail(row, [shape]*10, [np.array([0])]*10, 294/3600, RULES)
        self.assertEqual(out['trail_check'], 'agrees')
        shape['orientation_sky'] = np.array([10.])
        self.assertEqual(movers.trail(row, [shape]*10, [np.array([0])]*10, 294/3600, RULES)['trail_check'], 'disagrees')
        self.assertEqual(movers.trail(dict(row, rate=3.), [shape]*10, [np.array([0])]*10, 294/3600, RULES)['trail_check'], 'too slow')

    def test_a_frozen_track_is_recognised_later(self):
        centre = (303.5, -19.8)
        ra, dec = movers.deproject((10., -5.), centre)
        track = dict(ra_deg=ra, dec_deg=dec, time_mjd=61313.9, rate_arcsec_per_hour=12., angle_deg=90.)
        times = 61313.9+np.array([5., 6.])/24
        path, speed = again.expected(track, times, centre)
        np.testing.assert_allclose(path, [[70, -5], [82, -5]], atol=.01)
        new = dict(place=np.array([76.3, -5.]), middle=.5, speed=np.array([12.1, .1]))
        self.assertIsNotNone(again.agree(path.mean(0), speed, [new], np.array([0., 1.])))
        self.assertIsNone(again.agree(path.mean(0), speed, [dict(new, speed=np.array([5., 0.]))], np.array([0., 1.])))
        self.assertIsNone(again.agree(path.mean(0), speed, [dict(new, place=np.array([80., 0.]))], np.array([0., 1.])))

    def test_positions_survive_the_round_trip(self):
        centre = (359.95, -69.8)
        for ra, dec in ((.05, -69.75), (359.8, -69.9)):
            back = movers.deproject(movers.project([ra], [dec], centre)[0], centre)
            np.testing.assert_allclose(back, (ra, dec), atol=1e-9)

    def test_even_a_small_shift_is_refused(self):
        def pointings(shift):
            return [dict(ra=303.5+shift*k/3600, dec=-19.8) for k in range(5)]
        movers.require_still(pointings(.01))
        for shift in (.3, 1., 50.):
            with self.assertRaisesRegex(ValueError, 'telescope moved'):
                movers.require_still(pointings(shift))

    def test_the_searched_lists_were_still(self):
        for name in ('1083-f106-wfi09-a', '1083-f158-wfi09-a', '1083-f146-wfi09-a'):
            movers.require_still(json.loads((ROOT / f'configs/datasets/{name}.json').read_text())['exposures'])


if __name__ == '__main__':
    unittest.main()
