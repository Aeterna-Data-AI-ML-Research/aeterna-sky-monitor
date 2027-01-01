"""Exploratory star checks: names, frame groups and the plain verdict."""
import argparse
import unittest

np = None
try:
    import numpy as np
except ImportError:
    pass


@unittest.skipUnless(np is not None, 'numpy is required')
class StarChecks(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        import roman_lmc_star_checks as checks
        cls.checks = checks

    def test_star_names(self):
        self.assertEqual(self.checks.star_list('wfi09-1, WFI09-2 WFI09-1'), ['WFI09-1', 'WFI09-2'])
        for text in ('', 'WFI05-1', 'WFI09-', 'WFI09-1;x', ' '.join(f'WFI09-{i}' for i in range(5))):
            with self.subTest(text=text), self.assertRaises(argparse.ArgumentTypeError):
                self.checks.star_list(text)

    def test_a_frame_never_predicts_itself(self):
        t = np.arange(40)/30.
        y = np.zeros(40)
        y[20] = 1.
        prediction = self.checks.neighbor_prediction(t, y)
        self.assertEqual(prediction[20], 0.)
        self.assertGreater(prediction[19], 0.)
        self.assertTrue(np.isnan(self.checks.neighbor_prediction(np.array([0., 5.]), np.ones(2))).all())

    def test_groups_are_the_two_ends(self):
        prediction = np.r_[np.arange(9.), np.nan]
        high, low = self.checks.split_groups(prediction, np.ones(10, bool))
        self.assertEqual((sorted(high), sorted(low)), ([6, 7, 8], [0, 1, 2]))
        high, low = self.checks.split_groups(prediction, np.arange(10) < 2)
        self.assertEqual((len(high), len(low)), (0, 0))

    def entry(self, discovery, holdout, combined, expected=6., control=1.):
        def tests(passed):
            return {k: dict(status=self.checks.PASS if passed else 'unresolved', fraction=.01, fraction_error=.002,
                            expected_fraction=.009, expected_significance=expected) for k in ('local-0', 'archived-0')}
        return dict(tests=dict(discovery=tests(discovery), holdout=tests(holdout), combined=tests(combined)),
                    controls_same_frames=[dict(half='combined', significance=control)])

    def test_ranking_archive_uses_the_named_or_newest_sealed_run(self):
        import os
        import tempfile
        from pathlib import Path
        from unittest.mock import patch
        with tempfile.TemporaryDirectory() as folder:
            root = Path(folder)
            older, newer = root/'20261222T105129Z', root/'20261223T000000Z'
            for path in (older, newer):
                path.mkdir()
                (path/'SHA256SUMS').write_text('x  ranking.csv\n')
            with patch.object(self.checks, 'RANKING_ROOT', root), patch.dict(os.environ, {}, clear=False):
                os.environ.pop('RANKING', None)
                self.assertEqual(self.checks.ranking_archive(), newer)
            with patch.object(self.checks, 'RANKING_ROOT', root), patch.dict(os.environ, RANKING='20261222T105129Z'):
                self.assertEqual(self.checks.ranking_archive(), older)

    def test_verdict(self):
        verdict = lambda *a, **k: self.checks.verdict(self.entry(*a, **k))['code']  # noqa: E731
        self.assertEqual(verdict(True, True, True), 'passes')
        self.assertEqual(verdict(True, False, True), 'once')
        self.assertEqual(verdict(False, False, False), 'fails')
        self.assertEqual(verdict(False, False, False, expected=3.9), 'undecided')
        self.assertEqual(self.checks.verdict(dict(status='insufficient_psf_stars'))['code'], 'not_testable')
        self.assertIn('3.8 sigma', self.checks.verdict(self.entry(False, False, False, control=-3.8))['reason'])


if __name__ == '__main__':
    unittest.main()
