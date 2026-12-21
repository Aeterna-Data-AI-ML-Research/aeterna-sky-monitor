"""Injection and search arithmetic. Skipped when science dependencies are absent."""
import unittest

numpy = None
try:
    import numpy as np
    from scipy.stats import norm
    numpy = np
except ImportError:
    pass


@unittest.skipUnless(numpy is not None, 'numpy and scipy are required')
class InjectionArithmetic(unittest.TestCase):
    def setUp(self):
        try:
            import m13_transit_injection as injection
        except ImportError as exc:
            self.skipTest(str(exc))
        self.injection = injection

    def test_box_overlap_on_exposure_length_windows(self):
        hours = numpy.array([0.5])
        widths = numpy.array([1.0])
        parameters, fraction = self.injection.transit_templates(
            hours, widths, periods=[2.0], phases=[0.0])
        self.assertEqual(parameters.shape[0], len(self.injection.DURATIONS))
        fully = fraction[numpy.isclose(parameters[:, 1], 1.0)]
        self.assertTrue(numpy.allclose(fully, 0.5))

    def test_bonferroni_threshold(self):
        hours = numpy.linspace(0.5, 11.5, 12)
        widths = numpy.ones(12)
        parameters, templates = self.injection.transit_templates(
            hours, widths, self.injection.SEARCH_PERIODS[:3], self.injection.SEARCH_PHASES[:4])
        bank = self.injection.search_bank(templates, parameters, numpy.ones(12, dtype=bool),
                                          numpy.ones(12))
        self.assertIsNotNone(bank)
        profiles, _, _, _, threshold = bank
        self.assertAlmostEqual(threshold, float(norm.isf(self.injection.ALPHA / len(profiles))))

    def test_blind_recovered_requires_overlap_and_clean_control(self):
        recovered = self.injection.blind_recovered
        hit, quiet = dict(flag=True, snr=10., period_hr=6.), dict(flag=False)
        self.assertIs(recovered(hit, .8, quiet), True)
        self.assertIs(recovered(hit, .79, quiet), False)
        self.assertIs(recovered(hit, .8, dict(flag=True)), False)
        self.assertIs(recovered(dict(hit, flag=False), .8, quiet), False)
        self.assertIs(recovered(None, 0., quiet), False)


@unittest.skipUnless(numpy is not None, 'numpy is required')
class DiscoveryCalibrate(unittest.TestCase):
    def test_development_stars_match_calibrate_base(self):
        from heldout import development_stars
        n = 40
        values = dict(role=numpy.zeros(n, dtype=int), reserved=numpy.zeros(n, dtype=bool),
                      trials={0, 1}, ratio=numpy.zeros(n), bins=numpy.zeros(n, dtype=int))
        values['reserved'][2] = True
        values['role'][3] = 1
        scored = list(range(n))
        self.assertEqual(development_stars(scored, values),
                         [j for j in scored if j not in (0, 1, 2, 3)])


class Campaign2MastBatches(unittest.TestCase):
    def test_existing_batch_must_parse_and_stay_on_the_whitelist(self):
        import json
        import os
        import tempfile
        from pathlib import Path
        os.environ.setdefault('BATCH', '20261221T000000Z')
        from campaign2_m13 import accept_mast_batch
        with tempfile.TemporaryDirectory() as temp:
            path = Path(temp) / '00.json'
            path.write_bytes(b'{"results":[{"visit_id":"0105502001001"}]}' + b' ' * 280)
            accept_mast_batch(path, {'0105502001001'})
            path.write_bytes(b'{"results":[{"visit_id":"999"}]}' + b' ' * 280)
            with self.assertRaisesRegex(ValueError, 'outside whitelist'):
                accept_mast_batch(path, {'0105502001001'})
            path.write_bytes(json.dumps({'error': 'truncated'}).encode())
            with self.assertRaisesRegex(ValueError, 'missing results'):
                accept_mast_batch(path, {'0105502001001'})


class Sprint3Entrypoint(unittest.TestCase):
    def test_missing_step_fails_loudly(self):
        import os
        os.environ.setdefault('BATCH', '20261221T000000Z-sprint3')
        os.environ.setdefault('IMAGE', 'sha256:' + '0' * 64)
        os.environ.pop('STEP', None)
        try:
            import roman_lmc_sprint3 as sprint3
        except ImportError as exc:
            self.skipTest(str(exc))
        with self.assertRaisesRegex(ValueError, 'STEP=scan required'):
            sprint3.main()


class TessReservedCohort(unittest.TestCase):
    def test_candidates_skip_without_gate(self):
        try:
            from tess_blind_benchmark import candidates
        except ImportError as exc:
            self.skipTest(str(exc))
        import json
        import tempfile
        from pathlib import Path
        from unittest.mock import Mock
        with tempfile.TemporaryDirectory() as temp:
            root = Path(temp)
            (root / 'manifest.json').write_text('[]')
            gate = root / 'tess_benchmark.json'
            gate.write_text(json.dumps(dict(passes_gate=False, manifest_sha256=__import__('hashlib').sha256(b'[]').hexdigest(),
                                            code_sha256=__import__('hashlib').sha256(Path(candidates.__code__.co_filename).read_bytes()).hexdigest())))
            out = root / 'out'
            out.mkdir()
            candidates(root, out, gate, Mock())
            decision = json.loads((out / 'tess_candidates.json').read_text())
            self.assertEqual(decision['outcome'], 'skipped')
            self.assertEqual(decision['searched'], 0)


if __name__ == '__main__':
    unittest.main()
