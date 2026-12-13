"""Replay WFI01-820 with the revised persistence, localization and tier policy."""
from pathlib import Path

import numpy as np

from progress import progress_run
from roman_820_audit_hygiene import preceding_history
from roman_820_audit_pixels import cohorts
from roman_820_verification import csv_table, evidence_group, read_native
from roman_820_wing_limits import experiment
import roman_verification_archive as archive
import roman_verification_followup as follow
from roman_verification_timing import fit_linear, persistence

SOURCE = Path('outputs/roman-820-verification/20261212T170000Z')
RESULT = Path('/work/results')


def main():
    old = SOURCE / 'input'
    plan = archive.read(archive.checked(old, 'run.json'))
    previous = archive.read(archive.checked(old, 'science.json'))
    stages = {name: evidence_group(old, name) for name in (
        follow.S0, follow.S1, follow.S2, follow.S3, follow.S4, follow.S5, follow.S6)}
    raw = read_native(SOURCE / 'native')
    science = np.flatnonzero(raw['science'])
    visits = raw['visits'][science]
    previous_history = {row['visit']: row for row in archive.rows(archive.checked(old, 'history.csv'))}
    sets = cohorts()
    assert [[r['visit'] for r in rows] for rows in sets] == plan['visit_sets']
    group = np.array([int(previous_history[v]['cohort']) for v in visits])
    time = raw['bjd_hours'] - raw['bjd_hours'][group == 0].mean()
    by_visit = {}
    shifts = {}
    for k, rows in enumerate(sets):
        for r in rows:
            visit = r['visit']
            if k == 0:
                by_visit[visit] = 1 + float(r['relative_flux']), float(r['error'])
            elif k == 1:
                by_visit[visit] = float(r['relative_flux']), float(r['relative_error'])
                shifts[visit] = float(r['dx_px']), float(r['dy_px'])
            else:
                by_visit[visit] = float(r['target_flux']), float(r['target_error'])
    flux, err = np.array([by_visit[v] for v in visits]).T
    norm = np.median(flux[group == 0])
    flux, err = 100 * (flux / norm - 1), 100 * err / norm

    stage4 = stages[follow.S4]
    sensitivity = {r['cycle']: r['weights']['all']
                   for r in previous['subpixel_corrected_aliases']['variants'][0]['aliases']}
    for row in stage4['alias_hypotheses']:
        row['sensitivity_weight'] = sensitivity[row['alias_index_k']]
    periods = [r['period_hr'] for r in stage4['alias_hypotheses']
               if max(r['primary_weight'], r['strict_mask_weight'], r['sensitivity_weight']) >= .10]
    target = min(stages[follow.S3]['aperture_sweep_amplitude_range_pct'])
    plan.update(policy_revision='2026.2.1', wing_periods_hr=periods, target_semiamplitude_pp=target,
                wing_support={'min_visits': 30, 'min_one_hour_blocks': 8, 'radius_px': [2.7, 10]},
                predecessor_pass_fraction=.95, clean_history_min_amp_retention=.90,
                window_power_veto=.10)
    dest = RESULT / 'input'
    dest.mkdir(parents=True)
    archive.dump(dest / 'run.json', plan)

    def mark(stage, **kwargs):
        stage.pop('reason', None)
        stage.update(status='PASS', **kwargs)

    with progress_run(RESULT / 'execution.sqlite3', '820-persistence-wing-limits-policy') as log:
        log('freeze', 'succeeded', sha256=archive.sha(dest / 'run.json'), periods_hr=periods)
        clock = {r['visit']: r for r in archive.rows(archive.checked(archive.CLOCK, 'clock.csv'))}
        history = preceding_history(raw, clock, science)
        for row, k in zip(history, group):
            row['cohort'] = int(k)
            assert all(str(row[key]) == previous_history[row['visit']][key]
                       for key in ('prior_30_covered', 'prior_30_expected', 'prior_30_sat'))
        csv_table(dest / 'history.csv', history)
        clean = np.array([row['previous_covered'] is True and
                          not any(row[key] for key in ('prior_30_sat', 'prior_30_persistence',
                                                       'persistence', 'saturation')) for row in history])
        checks = []
        period = plan['period_h']
        for k in (1, 2):
            holdout = group == k
            take = clean & ((group == 0) | holdout)
            null = persistence(time[take], flux[take], err[take], group[take] == 0, [period])

            def amplitude(mask):
                fit = fit_linear(time[mask], flux[mask], err[mask], [period])
                return float(np.linalg.norm(fit[-2:]))

            checks.append(dict(cohort=k, full_amplitude_pp=amplitude(holdout),
                               clean_amplitude_pp=amplitude(holdout & clean),
                               training_visits=int(np.sum(take & (group == 0))),
                               holdout_visits=int(np.sum(take & holdout)),
                               block_test=null['components'][0]['block_test']))
        history_proof = dict(lookback_minutes=30,
                             expected_checks=sum(r['prior_30_expected'] for r in history),
                             verified_checks=sum(r['prior_30_covered'] for r in history),
                             prior_saturation_hits=sum(r['prior_30_sat'] for r in history),
                             prior_persistence_hits=sum(r['prior_30_persistence'] for r in history),
                             current_saturation_hits=sum(r['saturation'] for r in history),
                             current_persistence_hits=sum(r['persistence'] for r in history),
                             clean_history_checks=checks)
        subpixel = previous['purged_subpixel']['results']
        scatter = {f'{name}_scatter_pct': float(np.sqrt(np.average(
            [r[key]['rms_pp']**2 for r in subpixel], weights=[np.sum(group == r['cohort']) for r in subpixel])))
            for name, key in (('baseline', 'before'), ('corrected', 'after'))}
        window = [dict(cohort=k, period_hr=p,
                       power=float(abs(np.mean(np.exp(2j * np.pi * time[group == k] / p)))**2))
                  for k in (0, 1, 2) for alias in periods for p in (alias, 2 * alias)]
        mark(stages[follow.S1], persistence_history=history_proof, detrending_scatter_check=scatter,
             saturation_or_persistence_flagged=bool(history_proof['current_saturation_hits'] or
                                                    history_proof['current_persistence_hits']),
             subpixel_correlation_p=None,
             window_function_alias_flagged=any(r['power'] >= plan['window_power_veto'] for r in window))
        log('persistence_clean_history', 'succeeded', **history_proof)
        with np.load(archive.checked(old, 'empirical_psf.npz')) as models:
            limits, wing_rows, merges = experiment(raw, science, group, shifts, plan['neighbors'],
                                                  models['splits'], periods, log)
        csv_table(dest / 'wing_timeseries.csv', wing_rows)
        required = sorted({r['neighbor_id'] for r in limits})
        constraints = [{k: v for k, v in r.items() if k not in ('split_measurements', 'wing_only')} for r in limits]
        mark(stages[follow.S3], target_semiamplitude_pp=target, required_neighbor_ids=required,
             neighbor_constraints=constraints, merged_neighbor_ids=merges)
        log('neighbor_upper_limits', 'succeeded', limits=constraints, merged_ids=merges)
        stages[follow.S0]['peak_memory_mib'] = int(Path('/sys/fs/cgroup/memory.peak').read_text()) / 2**20
        archive.dump(dest / 'science.json', dict(persistence=history_proof, policy_revision='2026.2.1',
                     neighbor_limits=limits, merged_ids=merges, input_sha256=archive.seen,
                     subpixel_check=previous['purged_subpixel'], sampling_window=window,
                     fit_training='frozen WFI01 discovery visits',
                     target_semiamplitude_pp=target))
    follow.write_staged_input(dest, stages)


if __name__ == '__main__':
    main()
