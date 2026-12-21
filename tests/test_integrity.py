"""Stdlib integrity checks for manifests, checksums, and Docker launchers."""
import hashlib
import tempfile
import unittest
from pathlib import Path

from heldout import development_stars
from m13_freeze import (FROZEN_MANIFEST_SHA256, check_frozen_manifest, check_manifest,
                        verify_exposure_checksums)
from progress import parse_sha256sums


ROOT = Path(__file__).resolve().parents[1]


class M13Freeze(unittest.TestCase):
    def test_frozen_manifest_digest_matches_handoff(self):
        self.assertEqual(
            FROZEN_MANIFEST_SHA256,
            'd8d97899437a3e436a6ea5fc0eadb29b9e79d661541808bcdd351ce3f2616539')

    def test_check_frozen_manifest_rejects_mismatch(self):
        with tempfile.TemporaryDirectory() as temp:
            path = Path(temp) / 'manifest.json'
            path.write_text('{}')
            with self.assertRaisesRegex(ValueError, 'does not match the frozen digest'):
                check_frozen_manifest(path)

    def test_check_manifest_requires_twelve_unique_exposures(self):
        row = dict(uid='a', epoch='CAR-912.2', detector='WFI14', visit='0105502001001012001',
                   exposure=35, path='m13-f146/r0105502001001012001_0035_wfi14_f146_cal.asdf')
        with self.assertRaises(ValueError):
            check_manifest([row], 'WFI14')

    def test_verify_exposure_checksums(self):
        with tempfile.TemporaryDirectory() as temp:
            data = Path(temp)
            payload = b'#ASDF-fake'
            path = data / 'm13-f146' / 'r.asdf'
            path.parent.mkdir()
            path.write_bytes(payload)
            digest = hashlib.sha256(payload).hexdigest()
            verify_exposure_checksums(data, [dict(uid='a', path='m13-f146/r.asdf', sha256=digest)])
            with self.assertRaisesRegex(ValueError, 'checksum mismatch'):
                verify_exposure_checksums(data, [dict(uid='a', path='m13-f146/r.asdf',
                                                     sha256='0'*64)])
            with self.assertRaisesRegex(ValueError, 'missing a SHA-256'):
                verify_exposure_checksums(data, [dict(uid='a', path='m13-f146/r.asdf')])


class HeldOutSplits(unittest.TestCase):
    def test_calibrate_predicate_drops_role_reserved_and_trials(self):
        values = dict(role=[0, 0, 0, 1], reserved=[False, True, False, False], trials={2})
        self.assertEqual(development_stars([0, 1, 2, 3], values), [0])


class Sha256Sums(unittest.TestCase):
    def test_nested_relative_names_allowed_when_not_single(self):
        digest = 'a'*64
        parsed = parse_sha256sums(f'{digest}  offline-refinement/queue.csv\n', single_name=False)
        self.assertEqual(parsed['offline-refinement/queue.csv'], digest)
        with self.assertRaises(ValueError):
            parse_sha256sums(f'{digest}  offline-refinement/queue.csv\n', single_name=True)


class DockerContract(unittest.TestCase):
    def read(self, name):
        return (ROOT / 'scripts' / name).read_text()

    def test_dense_analysis_pins_digest_and_is_read_only(self):
        text = self.read('run_roman_dense_analysis.sh')
        self.assertIn('docker image inspect', text)
        self.assertIn('--read-only', text)
        self.assertIn('--network none', text)
        self.assertIn('ROMAN_NETWORK_DISABLED=1', text)
        self.assertIn('--cpus=1.5', text)
        self.assertIn('--memory=2g', text)
        self.assertIn('--memory-swap=2g', text)
        self.assertNotIn('--restart', text)

    def test_offline_runners_are_read_only_and_offline(self):
        for name in ('run_roman_lmc_discovery.sh', 'run_roman_lmc_night.sh',
                     'run_roman_lmc_followup.sh', 'run_lmc_cadence.sh',
                     'run_roman_verification.sh'):
            text = self.read(name)
            self.assertIn('--read-only', text, name)
            if name == 'run_roman_lmc_discovery.sh':
                self.assertIn('--pull=never', text, name)
                self.assertIn('ROMAN_DISCOVERY_IMAGE', text, name)
            self.assertTrue('--network none' in text or 'network=none' in text, name)
            self.assertIn('ROMAN_NETWORK_DISABLED', text, name)
            self.assertRegex(text, r'--cpus[ =]1\.5', name)
            self.assertRegex(text, r'--memory[ =]2g', name)
            self.assertRegex(text, r'--memory-swap[ =]2g', name)

    def test_verification_test_entrypoint_is_unittest(self):
        text = self.read('run_roman_verification.sh')
        self.assertIn('unittest discover -s /app/tests', text)

    def test_discovery_browser_binds_localhost_and_requires_ledger(self):
        text = self.read('run_discovery_browser.sh')
        self.assertIn('127.0.0.1:8080:8080', text)
        self.assertIn('--read-only', text)
        self.assertIn('progress.sqlite3', text)
        self.assertIn('COPYFILE_DISABLE', text)
        self.assertIn('web/discovery-browser', text)
        self.assertIn('aeterna-sky-monitor', text)
        self.assertIn('docs/discoveries', text)
        self.assertIn('ROMAN_SITE_ROOT', text)
        self.assertIn('readonly', text)
        self.assertIn('ROMAN_JOBS_ENABLED=1', text)
        dockerfile = (Path(__file__).parents[1] / 'web/discovery-browser/Dockerfile').read_text()
        for module in (Path(__file__).parents[1] / 'web/discovery-browser').glob('[!.]*.py'):
            self.assertIn(module.name, text)
            self.assertIn(module.name, dockerfile)
        self.assertIn('run_view', text)
        self.assertNotIn('--restart', text)
        self.assertRegex(text, r'--cpus[ =]1\.5')
        self.assertRegex(text, r'--memory[ =]1g')


if __name__ == '__main__':
    unittest.main()
