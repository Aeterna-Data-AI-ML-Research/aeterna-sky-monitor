"""Execute the offline Dataset Q morphology audit of LMC1272-field-58."""
import json
import os
from pathlib import Path
import random
import sqlite3
import sys

import numpy as np

from expanded_sample import write_json
from progress import progress_run
from roman_dense_cutouts import sha
from roman_lmc_source_58_shape_inputs import prepare, trainer_positions


OUT = Path('/results')
SEED = 20261213


def seal(ledger, *, resume=False):
    with sqlite3.connect(ledger) as database:
        run_id, status = database.execute('SELECT id, status FROM runs ORDER BY id DESC LIMIT 1').fetchone()
        if status != 'succeeded':
            raise RuntimeError(f'Incomplete morphology run in {ledger}')
        if resume:
            from asdf._jsonschema import Draft4Validator
            from roman_lmc_source_58_shape_report import load_schema, render

            report = json.loads((OUT/'shape_audit.json').read_text())
            Draft4Validator(load_schema()).validate(report)
            if (OUT/'README.md').read_text() != render(report):
                raise ValueError('README does not match the validated JSON result')
            with database:
                database.execute('INSERT INTO events (run_id,stage,status,details) VALUES (?, ?, ?, ?)',
                                 (run_id, 'resume_artifact_seal', 'succeeded',
                                  json.dumps({'validated_existing_fit': True, 'morphology_recomputed': False})))
        integrity = database.execute('PRAGMA integrity_check').fetchall()
        foreign_keys = database.execute('PRAGMA foreign_key_check').fetchall()
    if integrity != [('ok',)] or foreign_keys:
        raise RuntimeError(f'Invalid run ledger: {integrity}, {foreign_keys}')
    write_json(OUT/'sqlite_verification.json', dict(integrity_check='ok', foreign_key_violations=0))
    paths = sorted(p for p in OUT.iterdir() if not p.name.startswith('.') and p.name != 'SHA256SUMS' and p.is_file())
    (OUT/'SHA256SUMS').write_text(''.join(f'{sha(p)}  {p.name}\n' for p in paths))


def main(mode):
    random.seed(SEED)
    np.random.seed(SEED)
    ledger = OUT/'progress.sqlite3'
    if mode == 'seal':
        seal(ledger, resume=True)
        return
    with progress_run(ledger, 'roman_lmc_source_58_shape') as record:
        record('environment', 'succeeded', seed=SEED, image=os.environ['ROMAN_VALIDATOR_DIGEST'],
               network='none', memory_bytes=int(Path('/sys/fs/cgroup/memory.max').read_text()),
               cpu_max=Path('/sys/fs/cgroup/cpu.max').read_text().strip())
        visits, inventory, catalog, objects, eligible = prepare(record)
        if mode == 'inventory':
            write_json(OUT/'inventory.json', dict(visits=inventory, objects=objects, controls_eligible=eligible,
                       catalog_near_target=catalog[np.linalg.norm(catalog, axis=1) < 1.6].tolist(),
                       trainers=[dict(band=v.band, visit=v.visit_id, n=len(trainer_positions(v, objects))) for v in visits]))
        else:
            from roman_lmc_source_58_shape_report import analyze
            analyze(visits, inventory, catalog, objects, eligible, record, OUT)
    seal(ledger)


if __name__ == '__main__':
    main(sys.argv[1])
