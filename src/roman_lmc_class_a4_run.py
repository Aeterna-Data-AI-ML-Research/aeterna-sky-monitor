"""Run the fail-fast Sprint A4 dry gate and the independent offline audits."""
import inspect
import json
from pathlib import Path
import resource
import sys
import time

import numpy as np

from progress import progress_run
from real_photometry import resource_log
from roman_dense_cutouts import sha
from roman_lmc_class_a4 import Ensemble, quiet_noise, rate_veto
from roman_lmc_class_ingest import OUT, SEED
from roman_lmc_class_io import write_json
from roman_lmc_class_v2_stages import Archive, dry_run
from roman_lmc_confirmation import archived

HISTORY = Path('/repo/outputs/roman-lmc-class-search')
A2_ROOT = HISTORY / '20261213T174013Z'
A3_ROOT = HISTORY / '20261213T184714Z'


def read_verified(root, name):
    return json.loads(archived(root / f'{name}.json').read_text())


def dry(log):
    for method in (quiet_noise, rate_veto):
        print(inspect.getsource(method).rstrip(), flush=True)
    for name in ('canonical.npz', 'ingest.json', 'star_provenance.csv', 'progress.sqlite3'):
        archived(A3_ROOT / name)
    ensemble = Ensemble(Archive(A3_ROOT))
    audit = ensemble.audit()
    a = ensemble.archive
    freeze = read_verified(A3_ROOT, 'canary_freeze')
    flagged = []
    for r in freeze['star_members']:
        if r['kind'] != 'flare':
            continue
        index = r['index']
        t, visits, _, arms = a.curve(index)
        held = np.flatnonzero(arms == 1)
        i = held[np.argmin(abs(t[held] - t[0] - r['truth']['peak_h']))]
        det = ensemble.codes(index)[i]
        flagged.append(dict(uid=r['star_uid'], detector=str(ensemble.detectors[det]),
                            visit=str(a.arrays['visits'][visits[i]]),
                            flagged=bool(ensemble.flags[0, det, visits[i]])))
    assert len(flagged) == 50
    write_json(OUT / 'common_mode_audit.json', dict(audit, canary_peaks=flagged))
    for detector, r in audit['rates_by_detector'].items():
        print(f"{detector}: {r['flagged']}/{r['usable_visits']} = {r['fraction']:.6%}", flush=True)
    n_canary = sum(r['flagged'] for r in flagged)
    print(f"A2 shared peak visits flagged: {audit['flagged_visits']}/10", flush=True)
    null_passed = dry_run(log, root=A3_ROOT, ensemble=ensemble)
    fraction = audit['flagged_visits_fraction']
    checks = dict(flagged_visits_fraction=fraction, flagged_fraction_limit=.05,
                  flagged_canary_peaks=n_canary, flagged_canary_limit=5, canary_trials=len(flagged),
                  fraction_passed=fraction < .05, canary_passed=n_canary <= 5)
    common_mode_passed = checks['fraction_passed'] and checks['canary_passed']
    passed = common_mode_passed and null_passed
    write_json(OUT / 'release_preflight.json', dict(checks, null_passed=null_passed, passed=passed))
    log('common_mode_hard_gate', 'succeeded' if common_mode_passed else 'failed', **checks)
    if not passed:
        raise AssertionError(f'Full replay blocked. Flagged visits {fraction:.6%} (require <5%); '
                             f'flagged injected peaks {n_canary}/50 (allow at most 5); null check passed: {null_passed}')


def main(stage):
    if stage == 'dry':
        job = dry
    elif stage == 'diagnostics':
        from roman_lmc_class_a4_diagnostics import run
        job = run
    elif stage == 'report':
        from roman_lmc_class_a4_diagnostics import report
        job = report
    else:
        raise ValueError(stage)
    start = time.monotonic()
    with progress_run(OUT / 'progress.sqlite3', f'roman-class-a4-{stage}') as log:
        log('inputs', 'started', seed=SEED, offline=True, a2=A2_ROOT.name, a3=A3_ROOT.name,
            code={p.name: sha(p) for p in sorted(Path(__file__).parent.glob('roman_lmc_class_a*.py'))})
        sampled = {}
        try:
            with resource_log(OUT / f'a4_{stage}_resources.csv', working_set_guard=True) as sampled:
                job(log)
        finally:
            metrics = dict(wall_seconds=time.monotonic() - start,
                           peak_rss_bytes=int(resource.getrusage(resource.RUSAGE_SELF).ru_maxrss) * 1024)
            write_json(OUT / f'a4_{stage}_resources.json', metrics)
            log('stage_resources', 'succeeded', **metrics, **sampled)


if __name__ == '__main__':
    main(sys.argv[1])
