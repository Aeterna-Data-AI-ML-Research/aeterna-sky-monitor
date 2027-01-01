"""Stdlib integrity checks for manifests, checksums, and Docker launchers."""
import hashlib
import json
import os
import shutil
import sqlite3
import subprocess
import tempfile
import unittest
from pathlib import Path
from unittest.mock import patch

from code_version import code_version
from heldout import development_stars
from m13_freeze import (FROZEN_MANIFEST_SHA256, check_frozen_manifest, check_manifest,
                        verify_exposure_checksums)
from progress import parse_sha256sums, write_sha256sums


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

    def test_write_sha256sums_rejects_sqlite_sidecars_and_skips_itself(self):
        with tempfile.TemporaryDirectory() as temp:
            root = Path(temp)
            (root / 'run.json').write_text('{}\n')
            db = sqlite3.connect(root / 'progress.sqlite3')
            db.execute('create table t(x int)')
            db.commit()
            db.close()
            (root / 'progress.sqlite3-journal').write_text('hot')
            with self.assertRaisesRegex(ValueError, 'sidecar'):
                write_sha256sums(root)
            (root / 'progress.sqlite3-journal').unlink()
            text = write_sha256sums(root)
            parsed = parse_sha256sums(text, single_name=False)
            self.assertEqual(set(parsed), {'run.json', 'progress.sqlite3'})
            self.assertNotIn('SHA256SUMS', parsed)
            self.assertEqual(parse_sha256sums((root / 'SHA256SUMS').read_text(), single_name=False), parsed)


class PublishedChecksums(unittest.TestCase):
    def test_every_published_file_is_listed_and_unchanged(self):
        lists = [path for path in (ROOT / 'docs/discoveries/variable-stars').glob('*/files/SHA256SUMS')]
        self.assertGreaterEqual(len(lists), 2)
        for path in lists:
            listed = parse_sha256sums(path.read_text())
            there = {file.name for file in path.parent.iterdir() if not file.name.startswith('.')} - {'SHA256SUMS'}
            self.assertEqual(set(listed), there, path.parent)
            for name, digest in listed.items():
                self.assertEqual(hashlib.sha256((path.parent / name).read_bytes()).hexdigest(), digest, name)


class SixFramesTargets(unittest.TestCase):
    def test_load_targets_pins_sprint1_and_rejects_a_swapped_summary(self):
        from roman_lmc_six_frames import SPRINT1, load_targets
        self.assertEqual(SPRINT1, Path('outputs/roman-verification/20261218T092605Z-sprint1'))
        with tempfile.TemporaryDirectory() as temp:
            root = Path(temp)
            summary = root / 'producer_summary.json'
            rows = [dict(candidate_id=f'wfi09-x-{i}', tier='TIER_3_EXPLORATORY',
                         ra_deg=0.0, dec_deg=0.0) for i in range(6)]
            summary.write_text(json.dumps(rows))
            digest = hashlib.sha256(summary.read_bytes()).hexdigest()
            (root / 'SHA256SUMS').write_text(f'{digest}  producer_summary.json\n')
            self.assertEqual([r['candidate_id'] for r in load_targets(summary, root / 'SHA256SUMS')],
                             [f'wfi09-x-{i}' for i in range(6)])
            summary.write_text(json.dumps(rows + [dict(candidate_id='extra', tier='TIER_3_EXPLORATORY')]))
            with self.assertRaisesRegex(ValueError, 'does not match SHA256SUMS'):
                load_targets(summary, root / 'SHA256SUMS')
            digest = hashlib.sha256(summary.read_bytes()).hexdigest()
            (root / 'SHA256SUMS').write_text(f'{digest}  producer_summary.json\n')
            with self.assertRaisesRegex(ValueError, 'six'):
                load_targets(summary, root / 'SHA256SUMS')


class CodeRecord(unittest.TestCase):
    """A result names the code that produced it."""
    RUNNERS = {'run_roman_catalog_search.sh': ('roman_catalog_ranking', 'roman_few_visit', 'roman_movers', 'roman_mover_check'),
               'run_roman_stamp_checks.sh': ('roman_stamps', 'roman_mover_stamps'),
               'run_roman_lmc_variability_ranking.sh': ('roman_lmc_variability_ranking',),
               'run_roman_lmc_star_checks.sh': ('roman_lmc_star_checks',)}

    def test_record_holds_the_commit_and_the_loaded_files(self):
        with patch.dict(os.environ, CODE_COMMIT='abc', CODE_COMMITTED='1'):
            record = code_version()
        self.assertEqual((record['commit'], record['committed']), ('abc', True))
        source = ROOT / 'src/progress.py'
        self.assertEqual(record['files']['src/progress.py'], hashlib.sha256(source.read_bytes()).hexdigest())
        self.assertIn('src/code_version.py', record['files'])
        self.assertTrue(all(name.startswith('src/') for name in record['files']))
        with patch.dict(os.environ):
            os.environ.pop('CODE_COMMIT', None)
            os.environ.pop('CODE_COMMITTED', None)
            record = code_version()
        self.assertEqual((record['commit'], record['committed']), ('unknown', False))

    def test_every_runner_checks_and_passes_the_commit(self):
        for name, modules in self.RUNNERS.items():
            text = (ROOT / 'scripts' / name).read_text()
            for part in ('source scripts/code_state.sh\n', '\ncode_state ', '-e CODE_COMMIT="$code_commit"', '-e CODE_COMMITTED="$code_committed"'):
                self.assertIn(part, text, name)
            for module in modules:
                self.assertIn('code=code_version()', (ROOT / 'src' / f'{module}.py').read_text(), module)

    @unittest.skipUnless(shutil.which('git') and shutil.which('bash'), 'needs git and bash')
    def test_changed_code_is_refused_unless_it_is_a_trial(self):
        with tempfile.TemporaryDirectory() as folder:
            env = {key: value for key, value in os.environ.items() if not key.startswith('GIT_') and key != 'ALLOW_UNCOMMITTED'}
            env.update(GIT_CONFIG_GLOBAL=os.devnull, GIT_CONFIG_SYSTEM=os.devnull)

            def git(*args):
                return subprocess.run(['git', '-c', 'user.name=t', '-c', 'user.email=t@example.invalid', *args],
                                      cwd=folder, env=env, check=True, capture_output=True, text=True).stdout.strip()

            def state(**extra):
                script = f'set -euo pipefail; source "{ROOT}/scripts/code_state.sh"; code_state src; echo "$code_commit $code_committed"'
                return subprocess.run(['bash', '-c', script], cwd=folder, env={**env, **extra}, capture_output=True, text=True)

            self.assertNotEqual(state().returncode, 0)
            (Path(folder) / 'src').mkdir()
            code = Path(folder) / 'src/a.py'
            code.write_text('1\n')
            git('init', '-q')
            git('add', '.')
            git('commit', '-q', '-m', 'x')
            commit = git('rev-parse', 'HEAD')
            self.assertEqual(state().stdout.strip(), f'{commit} 1')
            (Path(folder) / 'notes.txt').write_text('not code\n')
            self.assertEqual(state().stdout.strip(), f'{commit} 1')
            code.write_text('2\n')
            refused = state()
            self.assertEqual((refused.returncode, refused.stdout), (1, ''))
            self.assertIn('src/a.py', refused.stderr)
            self.assertIn('Commit first', refused.stderr.splitlines()[-1])
            self.assertEqual(state(ALLOW_UNCOMMITTED='1').stdout.strip(), f'{commit} 0')
            code.write_text('1\n')
            (Path(folder) / 'src/new.py').write_text('1\n')
            self.assertEqual(state().returncode, 1)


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
        self.assertIn('-p "127.0.0.1:$port:8080"', text)
        self.assertIn('--host 127.0.0.1 --port "$port"', text)
        self.assertNotIn('0.0.0.0', text)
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

    def test_leftover_sprint_and_campaign_runners_pin_digest(self):
        scripts = [path.name for path in sorted((ROOT / 'scripts').glob('run_roman_lmc_sprint*.sh'))]
        scripts.append('run_campaign2_m13.sh')
        self.assertGreaterEqual(len(scripts), 17)
        for name in scripts:
            text = self.read(name)
            self.assertIn('sha256:', text, name)
            self.assertIn('--read-only', text, name)
            self.assertIn('--pull=never', text, name)
            self.assertNotIn('--restart', text, name)
            self.assertIn('ROMAN_NETWORK_DISABLED', text, name)
            self.assertRegex(text, r'--cpus[ =]1\.5', name)
            self.assertRegex(text, r'--memory[ =]2g', name)
            self.assertRegex(text, r'--memory-swap[ =]2g', name)
        prepare = self.read('run_roman_lmc_sprint2.sh')
        self.assertIn('src/{roman_lmc_six_frames,progress}.py', prepare)
        self.assertIn('20261218T092605Z-sprint1/{producer_summary.json,SHA256SUMS}', prepare)


if __name__ == '__main__':
    unittest.main()
