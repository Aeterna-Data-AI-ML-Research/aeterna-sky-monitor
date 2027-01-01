"""Exploratory variability ranking on synthetic light curves."""
import unittest

np = None
try:
    import numpy as np
except ImportError:
    pass


@unittest.skipUnless(np is not None, 'numpy is required')
class VariabilityRanking(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        import roman_lmc_variability_ranking as ranking
        cls.ranking = ranking
        rng = np.random.default_rng(4)
        first = np.arange(150)/30.                       # 5 h at a two-minute cadence
        cls.t = np.r_[first, first+300.]                 # and again 12 days later
        cls.stars = []
        for i in range(60):
            keep = np.sort(rng.permutation(300)[:240])
            y = rng.normal(0, .01, 300)+.2*(cls.t > 100)  # an epoch offset is not variability
            if i == 7:
                y += .03*np.sin(2*np.pi*cls.t/2.5)
            if i == 9:
                y += .05*np.sin(2*np.pi*cls.t/9.)
            cls.stars.append(dict(t=cls.t[keep], v=keep, y=y[keep], arm=(keep >= 150).astype(int)))

    def test_matrix_score_matches_direct_least_squares(self):
        t, epoch = self.t, (self.t > 100).astype(int)
        star = self.stars[7]
        q, _ = self.ranking.standardize(star['t'], star['y'])
        Q, W = self.ranking.stack([(star['v'], q)], np.arange(300), np.arange(300))
        for period in (1.3, 2.5, 4.1):
            score, found = self.ranking.sinusoid_scores(t, epoch, Q, W, np.array([1/period]))
            x, e = star['t'], (star['t'] > 100).astype(float)
            level = np.column_stack((1-e, e))
            wave = np.column_stack([part*g(2*np.pi*x/period) for part in level.T for g in (np.cos, np.sin)])
            rss = [np.sum((q-A@np.linalg.lstsq(A, q, rcond=None)[0])**2) for A in (level, np.hstack((level, wave)))]
            self.assertAlmostEqual(score[0], np.sqrt(rss[0]-rss[1]), places=6)
            self.assertAlmostEqual(found[0], period)

    def test_variables_lead_and_an_epoch_offset_does_not(self):
        rows = self.ranking.rank_field(self.stars, np.random.default_rng(1), shuffles=19)
        self.assertEqual(len(rows), 60)
        order = np.argsort([-r['score'] for r in rows])
        self.assertEqual(set(order[:2]), {7, 9})
        # The two epochs do not share a phase on this grid, so each must fit its own.
        self.assertAlmostEqual(rows[7]['period_h'], 2.5, delta=.15)
        self.assertEqual(rows[7]['shuffle_p'], 1/20)
        self.assertGreater(min(rows[7]['discovery'], rows[7]['holdout']), 10)
        self.assertGreater(np.median([r['shuffle_p'] for r in rows]), .2)

    def test_ranking_is_repeatable_and_leaves_its_input_alone(self):
        before = [star['y'].copy() for star in self.stars]
        a, b = (self.ranking.rank_field(self.stars, np.random.default_rng(1), shuffles=3) for _ in range(2))
        self.assertEqual([r['score'] for r in a], [r['score'] for r in b])
        self.assertEqual([r['shuffle_p'] for r in a], [r['shuffle_p'] for r in b])
        self.assertTrue(all(np.array_equal(x, star['y']) for x, star in zip(before, self.stars)))

    def test_block_shuffle_stays_inside_each_epoch(self):
        epoch = (self.t > 100).astype(int)
        order = self.ranking.block_order(self.t, epoch, np.random.default_rng(2))
        self.assertEqual(sorted(order), list(range(300)))
        self.assertTrue(np.array_equal(epoch[order], epoch))
        self.assertFalse(np.array_equal(order, np.arange(300)))

    def test_short_series_are_marked_untested_and_chance_is_counted(self):
        short = [{**star, **{k: star[k][:45] for k in ('t', 'v', 'y', 'arm')}} for star in self.stars]
        rows = self.ranking.rank_field(short, np.random.default_rng(1), shuffles=3)
        self.assertEqual({r['shuffle_p'] for r in rows}, {None})
        null = np.array([[1., 9., 2., 3.], [1., 4., 2., 3.], [9., 9., 2., 3.], [8., 1., 2., 3.]])
        self.assertEqual(self.ranking.chance_structured(null, 5.), 2/4)
        noise = np.random.default_rng(3).normal(size=(4000, 99))
        self.assertAlmostEqual(self.ranking.chance_structured(noise, -np.inf), 4000/99, places=6)

    def test_a_blend_points_at_the_stronger_neighbor(self):
        wave = np.sin(np.arange(60)/5.)
        rows = [dict(name=n, score=s, q=q, w=np.ones(60)) for n, s, q in (
            ('bright', 30., wave), ('wing', 12., .4*wave), ('other', 11., wave[::-1]**3))]
        self.ranking.mark_blends(rows, {0: [1], 1: [0], 2: [0]})
        self.assertEqual([r['follows'] for r in rows], ['', 'bright', ''])

    def test_refuses_to_run_with_a_network(self):
        import os
        from unittest.mock import patch
        with patch.dict(os.environ, clear=True), self.assertRaisesRegex(ValueError, 'Offline'):
            self.ranking.check_inputs()


if __name__ == '__main__':
    unittest.main()
