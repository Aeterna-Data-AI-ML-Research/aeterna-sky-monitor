"""Stage M3 on simulated images: a trail must pass, and what only looks like one must not."""
import sys
import unittest
from pathlib import Path

import numpy as np

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / "src"))

import roman_mover_stamps as check  # noqa: E402
from roman_stamps import bounds  # noqa: E402

RULES = dict(check.load_rules(ROOT / "configs/moving_object_pixels_v1.json"), bootstrap=12)
HOURS = 294/3600
SPEED = np.array([118., -35.])            # pixels per hour
LENGTH, ANGLE = float(np.hypot(*SPEED)*HOURS), float(np.arctan2(SPEED[1], SPEED[0]))


class TrailCheckTests(unittest.TestCase):
    def setUp(self):
        self.rng = np.random.default_rng(11)

    def pairs(self, flux, count=20, stretch=1., turn=0., aside=(0., 0.), star=0., fresh_flux=None):
        """Images at the predicted place with the object, and of the same pixels without it."""
        out = []
        size = 2*check.HALF+1
        for k in range(count):
            centre = check.HALF+self.rng.uniform(-.5, .5, 2)
            yy, xx = np.mgrid[:size, :size]
            dx, dy = xx-centre[0], yy-centre[1]
            kind = 'unlisted' if k % 2 else 'listed'
            level = flux if fresh_flux is None or kind == 'listed' else fresh_flux
            still = .3+star*check.trail(dx-4, dy+3, 0, 0, .6)+900*check.trail(dx-17, dy-15, 0, 0, .6)
            moving = level*check.trail(dx-aside[0], dy-aside[1], stretch*LENGTH, ANGLE+turn, .6)
            good = np.ones((size, size), bool)
            noisy = [still+moving+self.rng.normal(0, .05, still.shape), still+self.rng.normal(0, .05, still.shape)]
            out.append(dict(kind=kind, centre=centre, on=(noisy[0], good), off=(noisy[1], good)))
        return out

    def verdict(self, pairs, sky=None):
        items = [check.prepare(pair, RULES) for pair in pairs]
        found = check.measure(items, [pair['kind'] for pair in pairs], LENGTH, ANGLE, RULES, self.rng)
        if sky is None:
            quiet = self.pairs(0.)
            sky = [check.measure([check.prepare(pair, RULES) for pair in quiet], [pair['kind'] for pair in quiet],
                                 LENGTH, ANGLE, RULES, None)]
        return check.judge(found, sky, RULES), found

    def test_the_drawn_trail_has_unit_brightness_and_the_right_length(self):
        yy, xx = np.mgrid[-40:41, -40:41].astype(float)
        for length in (0., 3., 10.):
            image = check.trail(xx, yy, length, .6, .6)
            self.assertAlmostEqual(image.sum(), 1., delta=.01)
            along = xx*np.cos(.6)+yy*np.sin(.6)
            self.assertAlmostEqual((image*along**2).sum(), .6**2+length**2/12, delta=.1)

    def test_a_faint_trail_passes_and_is_measured(self):
        (verdict, reasons), found = self.verdict(self.pairs(2.))
        self.assertEqual((verdict, reasons), ('PASS', []))
        self.assertAlmostEqual(found['flux'], 2., delta=.4)
        self.assertAlmostEqual(found['length_ratio'], 1., delta=.25)
        self.assertLess(abs(found['angle_off_deg']), 10)

    def test_empty_sky_and_stars_that_stay_in_place_fail(self):
        for star in (0., 1.):
            (verdict, reasons), _found = self.verdict(self.pairs(0., star=star))
            self.assertEqual((verdict, reasons), ('FAIL', ['no source at the predicted places']))

    def test_a_source_without_a_trail_fails(self):
        (verdict, reasons), _found = self.verdict(self.pairs(2.5, stretch=.1))
        self.assertEqual(verdict, 'FAIL')
        self.assertIn('wrong trail length', reasons)

    def test_a_trail_at_the_wrong_angle_or_place_fails(self):
        (verdict, reasons), _found = self.verdict(self.pairs(4., turn=1.2))
        self.assertEqual(verdict, 'FAIL')
        self.assertIn('wrong trail angle', reasons)
        (verdict, reasons), _found = self.verdict(self.pairs(4., aside=2.5*np.array([np.cos(ANGLE), np.sin(ANGLE)])))
        self.assertEqual(verdict, 'FAIL')
        self.assertIn('not at the predicted place', reasons)

    def test_an_object_only_in_the_exposures_that_found_it_fails(self):
        (verdict, reasons), _found = self.verdict(self.pairs(3., fresh_flux=0.))
        self.assertEqual(verdict, 'FAIL')
        self.assertIn('not seen in exposures that the track did not use', reasons)

    def test_a_signal_on_empty_sky_voids_the_test(self):
        (verdict, _reasons), _found = self.verdict(self.pairs(2.), sky=[dict(signal_to_noise=6.)])
        self.assertEqual(verdict, 'UNCLEAR')

    def test_plan_pairs_every_place_with_a_distant_empty_image(self):
        exposures = [dict(obs_id=f'e{k:02d}', t_min=100+k*.0036, exptime=294.) for k in range(48)]
        rows = [dict(exposure=row['obs_id'], time_mjd=row['t_min']+294/172800, x=1000+SPEED[0]*k*.0864, y=2000+SPEED[1]*k*.0864)
                for k, row in enumerate(exposures) if k % 3]
        jobs = check.plan('M', rows, exposures, RULES)
        self.assertEqual(len(jobs), 22)
        places = {}
        for job in jobs:
            for target in job['targets']:
                self.assertEqual(bounds(target)[2]-bounds(target)[0], 2*check.HALF+1)
                places.setdefault((target['place_of'], target['shift']), {})[target['state']] = job['exposure']
        self.assertEqual(len(places), 22*5)
        for (place, _shift), seen in places.items():
            self.assertEqual(seen['on'], place)
            self.assertGreaterEqual(abs(int(seen['off'][1:])-int(place[1:]))*.0864, RULES['min_hours_to_empty_image'])
        unlisted = {target['place_of'] for job in jobs for target in job['targets'] if target['kind'] == 'unlisted'}
        self.assertTrue(all(int(name[1:]) % 3 == 0 for name in unlisted))
        on = next(t for job in jobs for t in job['targets'] if t['state'] == 'on' and t['shift'] == 0 and t['place_of'] == 'e03')
        self.assertAlmostEqual(on['x'], 1000+SPEED[0]*3*.0864, delta=.01)


if __name__ == '__main__':
    unittest.main()
