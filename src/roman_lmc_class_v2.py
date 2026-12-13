"""Offline entry point for Discovery Funnel v2 Sprint A."""
from pathlib import Path
import resource
import sqlite3
import sys
import time

from progress import progress_run
from real_photometry import resource_log
from roman_dense_cutouts import sha
from roman_lmc_class_ingest import OUT, ingest


def main(stage):
    jobs = {'ingest_dedup': ingest}
    if stage != 'ingest_dedup':
        from roman_lmc_class_v2_stages import STAGES
        jobs.update(STAGES)
    database = OUT/'progress.sqlite3'
    if database.exists():
        with sqlite3.connect(database) as db:
            old = db.execute('SELECT status FROM runs WHERE job=?', ('roman-class-v2-'+stage,)).fetchall()
        if old and not (stage=='report_v2' and all(r==('failed',) for r in old)):
            raise ValueError(f'Stage {stage} already attempted. Use a fresh Sprint A run ID.')
    start = time.monotonic()
    with progress_run(database, 'roman-class-v2-'+stage) as log:
        log('inputs', 'started', seed=20261213,
            code={p.name:sha(p) for p in sorted(Path(__file__).parent.glob('roman_lmc_class_*.py'))})
        try:
            with resource_log(OUT/f'{stage}_resources.csv', working_set_guard=True) as resources:
                jobs[stage](log)
            if stage == 'report_v2':
                from roman_lmc_class_v2_report import close_report
                close_report(dict(wall_seconds=time.monotonic()-start,
                                  peak_rss_bytes=int(resource.getrusage(resource.RUSAGE_SELF).ru_maxrss)*1024,
                                  **resources))
        finally:
            log('stage_resources', 'succeeded', wall_seconds=time.monotonic()-start,
                peak_rss_bytes=int(resource.getrusage(resource.RUSAGE_SELF).ru_maxrss)*1024, **resources)


if __name__ == '__main__':
    main(sys.argv[1])
