"""The pixel check on simulated stars: it must tell a changing star from a changing neighbour."""
import sys
import unittest
from pathlib import Path

import numpy as np

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "src"))

import roman_stamps as stamps  # noqa: E402

SIZE = 2*stamps.HALF+1


def picture(x, y, flux, width=.9):
    yy, xx = np.mgrid[:SIZE, :SIZE]
    return flux*np.exp(-((xx-x)**2+(yy-y)**2)/(2*width**2))/(2*np.pi*width**2)


class PixelCheckTests(unittest.TestCase):
    def setUp(self):
        self.rng = np.random.default_rng(3)

    def stack(self, *sources, count=12, noise=1.):
        scene = sum(picture(*source) for source in sources)
        out = np.stack([scene+50+self.rng.normal(0, noise, (SIZE, SIZE))+self.rng.normal(0, 2) for _ in range(count)])
        return out, np.ones_like(out, bool)

    def verdict(self, bright, faint, bad=0):
        result = stamps.locate(bright[0], faint[0], bright[1], faint[1], (15., 15.))
        return stamps.judge(result, bad)[0], result

    def test_a_changing_star_is_on_the_star(self):
        verdict, result = self.verdict(self.stack((15.3, 14.8, 4200)), self.stack((15.3, 14.8, 3800)))
        self.assertEqual(verdict, 'ON_STAR')
        self.assertAlmostEqual(result['change'], .1, delta=.015)
        self.assertLess(np.hypot(*result['offset']), .15)

    def test_a_steady_star_shows_no_change(self):
        found = [self.verdict(self.stack((15.3, 14.8, 4000)), self.stack((15.3, 14.8, 4000)))[0] for _ in range(20)]
        self.assertEqual(set(found), {'NO_CHANGE'})

    def test_a_changing_neighbour_is_not_blamed_on_the_star(self):
        star = (15.3, 14.8, 4000)
        for distance in (1.5, 3., 5.):
            verdict, _result = self.verdict(self.stack(star, (15.3+distance, 14.8, 1400)), self.stack(star, (15.3+distance, 14.8, 600)))
            self.assertNotEqual(verdict, 'ON_STAR', distance)

    def test_a_hint_is_not_called_steady(self):
        result = dict(significance=4., offset=np.zeros(2), sigma=np.ones(2), neighbour=.5, peak_share=.3)
        self.assertEqual(stamps.judge(result, 0)[0], 'TOO_WEAK')
        self.assertEqual(stamps.judge(dict(result, significance=2.), 0)[0], 'NO_CHANGE')

    def test_a_shift_toward_a_neighbour_fails(self):
        result = dict(significance=9., offset=np.array([.3, 0.]), sigma=np.array([.12, .12]), neighbour=.5, peak_share=.3)
        self.assertEqual(stamps.judge(result, 0, [(6., 0.)])[0], 'TOWARD_NEIGHBOUR')
        self.assertEqual(stamps.judge(result, 0, [(0., 6.), (-6., 0.)])[0], 'ON_STAR')
        self.assertEqual(stamps.judge(dict(result, sigma=np.array([.2, .2])), 0, [(6., 0.)])[0], 'ON_STAR')

    def test_a_flickering_pixel_is_not_a_star(self):
        def pixel(level):
            stack, ok = self.stack((15., 15., 0.))
            stack[:, 15, 15] += level
            for y, x in ((14, 15), (16, 15), (15, 14), (15, 16)):
                stack[:, y, x] += .02*level           # Charge coupling between pixels.
            return stack, ok
        self.assertEqual(self.verdict(pixel(320), pixel(220))[0], 'SINGLE_PIXEL')

    def test_the_sharpest_star_is_still_a_star(self):
        bright, faint = (self.stack((15., 15., flux, .45)) for flux in (4200, 3800))
        verdict, result = self.verdict(bright, faint)
        self.assertEqual(verdict, 'ON_STAR')
        self.assertGreater(result['peak_share'], .4)

    def test_bad_pixels_in_the_core_are_reported(self):
        verdict, _result = self.verdict(self.stack((15.3, 14.8, 4200)), self.stack((15.3, 14.8, 3800)), bad=2)
        self.assertEqual(verdict, 'BAD_PIXELS')

    def test_one_struck_exposure_does_not_make_a_change(self):
        bright, faint = self.stack((15.3, 14.8, 4000)), self.stack((15.3, 14.8, 4000))
        bright[0][4, 14:16, 15:17] += 3000
        self.assertEqual(self.verdict(bright, faint)[0], 'NO_CHANGE')

    def test_plan_reads_both_extremes_and_ordinary_stars_nearby(self):
        count = 60
        change = np.r_[np.full(30, -.05), np.full(30, .05)]
        names = np.array(['target', 'near', 'far', 'edge'])
        series = dict(name=names, exposures=np.array([f'e{j:02d}' for j in range(count)]),
                      good=np.ones((4, count), bool), change=np.stack([change, 0*change, 0*change, 0*change]))
        rows = [dict(name=name, x='900', y=y, magnitude='21', score=score, notes='', points=str(count), nearest_arcsec='3')
                for name, y, score in (('target', '900', '50'), ('near', '950', '1'), ('far', '3000', '1'), ('edge', '5', '2'))]
        jobs = stamps.plan(series, rows, ['target', 'edge'], each=5)
        self.assertEqual(len(jobs), 10)
        self.assertEqual({job['star'] for job in jobs}, {'target'})
        self.assertTrue(all(job['exposure'] >= 'e30' for job in jobs if job['side'] == 'bright'))
        self.assertTrue(all(job['exposure'] < 'e30' for job in jobs if job['side'] == 'faint'))
        self.assertEqual([row['name'] for row in jobs[0]['targets']], ['target', 'near'])
        self.assertAlmostEqual(jobs[0]['targets'][0]['catalog_percent'], 10)


if __name__ == '__main__':
    unittest.main()
