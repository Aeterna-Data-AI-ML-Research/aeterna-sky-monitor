"""Audit frozen Roman transit recovery and screen independent visit coverage."""

import argparse
from contextlib import closing
import csv
from datetime import datetime
from pathlib import Path
import sqlite3
from tempfile import TemporaryDirectory

import numpy as np
from scipy.stats import beta, spearmanr

from expanded_sample import write_json
from kepler_overlap_cutouts import apertures, nominal_margins
from progress import progress_run
from real_photometry import resource_log
from roman_dense_cutouts import sha
from roman_lmc_17det_core import verify_visit_groups
from roman_lmc_17det_report import read_json
from roman_lmc_confirmation import dataset_clock
from roman_lmc_detector_holdout import verify_holdout_freeze
from roman_lmc_followup_scoring import DEPTH, templates, vet
from roman_lmc_microstamps_secondary import centered
from roman_lmc_night_errors import error_arms
from roman_lmc_night_transits import DURATIONS, PERIODS, PHASES, coverage, fractions, peak, prepare


SWEEP = Path('/sweep')
VETTING = Path('/vetting')
REPLAY = Path('/replay')
ORIGINAL = Path('/original')
METADATA = Path('/metadata')
OUTPUT = Path('/output')
LEDGER = Path('/night/progress.sqlite3')
BOOTSTRAP_DRAWS = 10_000


def archive_hashes(root, manifest='SHA256SUMS'):
    return dict(reversed(line.split('  ', 1)) for line in (root / manifest).read_text().splitlines())


def checked(root, hashes, name):
    path = root / name
    if sha(path) != hashes[name]:
        raise ValueError(f'Archive checksum mismatch for {path}')
    return path


def load_trials(hashes, detector, duration_range, period_range):
    prefix = f'detectors/{detector}/results'
    rows = read_json(checked(VETTING, hashes, f'{prefix}/candidate_dispositions.json'))
    baseline = read_json(checked(VETTING, hashes, f'{prefix}/baseline_dispositions.json'))
    if len(rows) != 30 or {row['source'] for row in rows} != {row['source'] for row in baseline}:
        raise ValueError(f'Unexpected source roster for {detector}')
    baseline = {row['source']: row for row in baseline}
    all_counts = np.array([
        duration.sum() * period.sum() * PHASES
        for duration in duration_range.values() for period in period_range.values()
    ])
    result = []
    for row in rows:
        source = row['source']
        names = [f'{prefix}/{kind}/{source}.npz' for kind in ('baseline_trials', 'trials')]
        with np.load(checked(VETTING, hashes, names[0])) as before, \
                np.load(checked(VETTING, hashes, names[1])) as after:
            for key in ('durations_hours', 'periods_hours', 'epochs_hours'):
                np.testing.assert_array_equal(before[key], after[key])
            durations, periods = after['durations_hours'], after['periods_hours']
            before_hits, after_hits = before['recovered'], after['recovered']
            exact = after['known_ephemeris_recovered']
        totals = (len(durations), before_hits.sum(), after_hits.sum(), exact.sum())
        expected = (row['covered'], baseline[source]['covered_recovered'],
                    row['covered_recovered'], row['exact_recovered'])
        if totals != expected:
            raise ValueError(f'Trial totals disagree with the sealed dispositions for {detector}/{source}')
        bins = [(np.isin(durations, DURATIONS[d]) & np.isin(periods, PERIODS[p]))
                for d in duration_range.values() for p in period_range.values()]
        counts = [[m.sum(), before_hits[m].sum(), after_hits[m].sum(), exact[m].sum()]
                  for m in bins]
        result.append((row, np.column_stack((counts, all_counts))))
    return result


def rate_summary(total, sampled):
    covered, before, recovered, exact, all_trials = map(int, total)
    resamples = sampled[:, 0] > 0
    interval = (np.quantile(sampled[resamples, 2] / sampled[resamples, 0], [.025, .975]).tolist()
                if resamples.any() else None)
    return dict(covered=covered, before=before, recovered=recovered, known_ephemeris=exact,
                all_trials=all_trials, blind_covered=recovered / covered if covered else None,
                blind_all=recovered / all_trials, coverage=covered / all_trials,
                star_bootstrap_95=interval)


def alert_bound(alerts, n):
    return 1.0 if alerts == n else float(beta.ppf(.95, alerts + 1, n - alerts))


def audit_recovery(hashes, record):
    durations = {'all': np.ones(len(DURATIONS), dtype=bool)}
    durations.update({f'{d * 60:.0f}m': DURATIONS == d for d in DURATIONS})
    periods = {'all': np.ones(len(PERIODS), dtype=bool), '2.5–<4h': PERIODS < 4,
               '4–<5.5h': (PERIODS >= 4) & (PERIODS < 5.5), '5.5–7h': PERIODS >= 5.5}
    keys = [(d, p) for d in durations for p in periods]
    rng = np.random.default_rng(20261212)
    report, totals, draws, alert_counts = {}, [], [], []
    for detector in ('WFI04', 'WFI05'):
        rows, matrices = zip(*load_trials(hashes, detector, durations, periods), strict=True)
        count = np.stack(matrices)
        total = count.sum(axis=0)
        sampled = count[rng.integers(0, len(count), (BOOTSTRAP_DRAWS, len(count)))].sum(axis=1)
        totals.append(total)
        draws.append(sampled)
        recovery = count[:, 0, 2] / count[:, 0, 0]
        alerts = sum(row['vetted_alert'] for row in rows)
        alert_counts.append(alerts)
        report[detector] = dict(
            stars=len(rows), alerts=alerts, alert_upper_95=alert_bound(alerts, len(rows)),
            stars_at_80pct=int(np.count_nonzero(recovery >= .8)),
            per_star_recovery_quantiles=np.quantile(recovery, [.1, .5, .9]).tolist(),
            depth_error_spearman=float(spearmanr(
                recovery, [row['median_formal_depth_error'] for row in rows]).statistic),
            bins={f'{d}/{p}': rate_summary(total[i], sampled[:, i]) for i, (d, p) in enumerate(keys)},
        )
        record('frozen_detector_trial_readback', 'succeeded', detector=detector,
               stars=len(rows), covered=int(total[0, 0]), recovered=int(total[0, 2]), alerts=alerts)
    combined = sum(totals), sum(draws)
    diff = draws[0][:, 0, 2] / draws[0][:, 0, 0] - draws[1][:, 0, 2] / draws[1][:, 0, 0]
    sample_sizes = {str(k): next(n for n in range(k + 1, 10_000) if alert_bound(k, n) < .01)
                    for k in range(3)}
    alerts, n = sum(alert_counts), sum(row['stars'] for row in report.values())
    return dict(detectors=report, combined={
        f'{d}/{p}': rate_summary(combined[0][i], combined[1][:, i])
        for i, (d, p) in enumerate(keys)
    }, star_bootstrap_draws=BOOTSTRAP_DRAWS, wfi04_minus_wfi05_bootstrap_95=np.quantile(
        diff, [.025, .975]).tolist(), alerts=dict(count=alerts, stars=n, upper_95=alert_bound(alerts, n),
        minimum_controls_by_total_alerts=sample_sizes, additional_if_no_more_alerts=sample_sizes[str(alerts)] - n))


def replay_misses(curve, trials, row, thresholds):
    t, segments, flux, error, response = curve.T
    bank = templates(t)
    component, periods, durations, epochs = bank
    for key, values in zip(('periods_hours', 'durations_hours', 'epochs_hours'), bank[1:], strict=True):
        np.testing.assert_array_equal(trials[key], values)
    native = component * response[:, None]
    weight, scaling = error_arms(t, segments, np.array([flux, error]), (1., 0.), native)[2]
    signal, noise, basis = prepare(segments, flux, weight, component)
    np.testing.assert_allclose(peak(signal[None, :], basis)[0][0], row['z'], atol=1e-9, rtol=0)
    delta = centered(native, segments, noise**-2).T / noise
    scale = scaling(DEPTH)
    counts = dict(preexisting_alert=0, below_threshold=0, ephemeris_mismatch=0, physical_veto=0,
                  alternate_or_event_veto=0, recovered=int(trials['recovered'].sum()))
    pre_extra = np.zeros(len(periods), dtype=bool)
    if row['vetted_alert']:
        counts['preexisting_alert'] = len(periods)
    else:
        for start in range(0, len(periods), 128):
            index = np.arange(start, min(start + 128, len(periods)))
            injected = signal[None, :] - DEPTH * delta[index]
            metric, matches = peak(injected, basis)
            above = metric * scale[index] >= thresholds[0]
            predicted, intended = component[:, matches] >= .5, component[:, index] >= .5
            overlap = (predicted & intended).sum(axis=0) / np.maximum((predicted | intended).sum(axis=0), 1)
            matching = (abs(periods[matches] - periods[index]) <= .126) & (overlap >= .5)
            hits = above & matching
            counts['below_threshold'] += int((~above).sum())
            counts['ephemeris_mismatch'] += int((above & ~matching).sum())
            if hits.any():
                flags, _ = vet(injected[hits], t, segments, noise, bank, basis, matches[hits], scale[index][hits])
                pre_extra[index[hits]] = ~flags.any(axis=1)
                counts['physical_veto'] += int(flags.any(axis=1).sum())
    if np.any(trials['recovered'] & ~pre_extra):
        raise ValueError(f'Replay fails to reproduce the frozen hits for {row["source"]}')
    counts['alternate_or_event_veto'] = int((pre_extra & ~trials['recovered']).sum())
    if sum(counts.values()) != len(durations):
        raise ValueError(f'Loss totals disagree with the input for {row["source"]}')
    return counts


def audit_misses(hashes, thresholds, record):
    report = {}
    for detector in ('WFI04', 'WFI05'):
        base = f'detectors/{detector}/results'
        roster = read_json(checked(VETTING, hashes, f'{base}/candidate_dispositions.json'))
        selected = {r['source']: r for r in roster if r['covered_recovered'] < .8 * r['covered']}
        curves = {source: [] for source in selected}
        with checked(VETTING, hashes, f'{base}/unmodified_light_curves.csv').open(newline='') as stream:
            for row in csv.DictReader(stream):
                source = int(row['source'])
                if source in curves and row['flux']:
                    curves[source].append([float(row[k]) for k in ('elapsed_hours', 'segment', 'flux', 'error', 'response')])
        misses = []
        for source, row in selected.items():
            curve = np.array(curves[source])
            if len(curve) != row['usable_visits']:
                raise ValueError(f'Replay visit count changed for {detector}/{source}')
            with np.load(checked(VETTING, hashes, f'{base}/trials/{source}.npz')) as trials:
                counts = replay_misses(curve, trials, row, thresholds)
            misses.append(dict(source=source, counts=counts, covered=row['covered'],
                               exact=row['exact_recovered'], depth_error_pp=100 * row['median_formal_depth_error'],
                               visit_median_response=float(np.median(curve[:, -1])),
                               point_to_point_percent=100 * row['empirical_point_to_point']))
        total_misses = sum(r['covered'] - r['covered_recovered'] for r in roster)
        report[detector] = dict(stars=misses, detector_total_misses=total_misses)
        record('frozen_search_miss_replay', 'succeeded', detector=detector,
               stars=len(misses), replayed_misses=sum(r['covered'] - r['counts']['recovered'] for r in misses),
               detector_total_misses=total_misses)
    return report


def reserve_inventory(sweep_hashes, vetting_hashes, record):
    result = {}
    for detector in ('WFI01', 'WFI02', 'WFI03', 'WFI04', 'WFI05', 'WFI10'):
        root, hashes = (VETTING, vetting_hashes) if detector in ('WFI04', 'WFI05') else (SWEEP, sweep_hashes)
        folder = f'detectors/{detector}'
        freeze = read_json(checked(root, hashes, f'{folder}/cohort_freeze.json'))
        results = read_json(checked(root, hashes, f'{folder}/results/candidate_dispositions.json'))
        sources = {row['source'] for row in results}
        reserves = {row['source'] for row in freeze['targets'] if row['role'] == 'reserve'} - sources
        packs = [name for name in hashes if name.startswith(f'{folder}/results/retained/')]
        available = set()
        for name in packs:
            with np.load(checked(root, hashes, name)) as data:
                available.update(reserves.intersection(data['source']))
        result[detector] = dict(qualified_pool=freeze['eligible_pool'], already_scored=len(sources),
                                unscored_frozen_reserves=len(reserves), reserves_with_retained_pixels=len(available),
                                sealed_native_packs=len(packs))
    record('archived_control_inventory', 'succeeded', by_detector=result)
    return result


def development_precision(hashes, freeze, record):
    """Test existing precision targets only on the development stars."""
    def summarize(rows):
        covered = sum(row['covered'] for row in rows)
        recovered = sum(row['covered_recovered'] for row in rows)
        return dict(stars=len(rows), covered=covered, recovered=recovered,
                    recovery=recovered / covered if covered else None,
                    alerts=sum(row['vetted_alert'] for row in rows))

    recipe = freeze['settings']['label']
    detector_rows = {sca: read_json(checked(VETTING, hashes, f'development/{recipe}/{sca}/stars.json'))
                     for sca in ('WFI01', 'WFI02', 'WFI03')}
    detector_rows['combined'] = [row for rows in detector_rows.values() for row in rows]
    report = {}
    for detector, rows in detector_rows.items():
        precise = [row for row in rows if row['median_formal_depth_error'] <= .00127
                   and row['empirical_point_to_point'] <= .01]
        report[detector] = dict(all=summarize(rows), precision_stratum=summarize(precise))
    record('development_precision_stratum', 'succeeded', **report['combined'])
    return dict(max_median_depth_error_pp=.127, max_point_to_point_percent=1.,
                requires_temporal_photometry=True, detectors=report)


def nominal_coverage(sweep_hashes, vetting_hashes, record):
    visit_freeze = read_json(checked(SWEEP, sweep_hashes, 'visit_freeze.json'))
    groups = visit_freeze['visits']
    verify_visit_groups(groups)
    if len(set(v for group in groups.values() for v in group)) != 795:
        raise ValueError('The visit roster no longer contains exactly 795 distinct visits')
    if sha(METADATA / 'visits_M.csv') != visit_freeze['official_sha256']:
        raise ValueError('Dataset M metadata differs from the sweep freeze')
    clock = dataset_clock(METADATA)
    old = read_json(checked(ORIGINAL, archive_hashes(ORIGINAL), 'holdout_freeze.json'))
    if [row['visit'] for row in old['visits']] != groups['search'] or set(clock) != {
            v for group in groups.values() for v in group}:
        raise ValueError('The discovery clock and official Dataset M visit sets disagree')
    # Match the original search's time convention rather than shifting its ephemerides.
    offsets = [datetime.fromisoformat(row['utc']).timestamp() - clock[row['visit']]['epoch']
               for row in old['visits']]
    clock_offset = float(np.median(offsets))
    origin = datetime.fromisoformat(old['visits'][0]['utc']).timestamp()
    siaf = Path('/siaf.xml')
    scas = apertures(siaf)
    report = {}
    targets = [
        ('WFI03', 80941, checked(REPLAY, archive_hashes(REPLAY), 'WFI03/candidate_dispositions.json')),
        ('WFI05', 138024, checked(VETTING, vetting_hashes, 'detectors/WFI05/results/candidate_dispositions.json')),
    ]
    for detector, source, path in targets:
        target = next(row for row in read_json(path) if row['source'] == source)
        sky = np.array(target['sky_deg'])
        scale = np.array([np.cos(np.deg2rad(sky[1])), 1.]) * 3600
        period, epoch = target['period'], target['epoch']
        duration = target['duration_minutes'] / 60.
        result = {}
        for group, ids in groups.items():
            times = np.array([(clock[v]['epoch'] + clock_offset - origin) / 3600. for v in ids])
            margin = np.array([nominal_margins(clock[v], scas, np.zeros((1, 2)),
                                              sky_origin=sky, sky_scale=scale)[:, 0] for v in ids])
            choices = margin.argmax(axis=1)
            # A 51-pixel stamp needs about 2.8 arcsec. Add a nominal-footprint buffer.
            use = margin.max(axis=1) >= 10.
            t = times[use]
            event = np.floor((t - epoch) / period + .5).astype(int)
            inside = fractions(t, period, epoch, duration) >= .5
            cycles, samples = np.unique(event[inside], return_counts=True)
            wide = coverage(fractions(t[:, None], period, epoch, duration), event[:, None])[0]
            result[group] = dict(visits=len(ids), nominal_contained=int(use.sum()),
                                 detectors={sca: int(np.sum(use & (choices == i)))
                                            for i, sca in enumerate(scas) if np.any(use & (choices == i))},
                                 depth_samples=int(inside.sum()), out_samples=int((~inside).sum()),
                                 cycle_samples=dict(zip(map(str, cycles), map(int, samples), strict=True)),
                                 meets_three_event_geometry=bool(wide))
        report[f'{detector}/{source}'] = dict(sky_deg=sky.tolist(), period_hours=period, epoch_hours=epoch,
                                              duration_minutes=target['duration_minutes'], groups=result)
        record('nominal_independent_coverage', 'succeeded', detector=detector, source=source,
               late_events=result['confirmation_late']['cycle_samples'],
               early_events=result['confirmation_early']['cycle_samples'])
    return dict(targets=report, nominal_buffer_arcsec=10., siaf_sha256=sha(siaf),
                official_visit_list_sha256=visit_freeze['official_sha256'],
                discovery_time_origin_utc=old['visits'][0]['utc'],
                search_clock_offset_from_visit_start_seconds=clock_offset, offset_range_seconds=[
                    float(min(offsets)), float(max(offsets))])


def run():
    report = OUTPUT / 'research_readiness.json'
    if report.exists():
        raise FileExistsError(report)
    with progress_run(LEDGER, 'roman_lmc_research_readiness') as record, \
            resource_log(OUTPUT / 'resources.csv', working_set_guard=True) as resources:
        hashes = archive_hashes(VETTING)
        sweep_hashes = archive_hashes(SWEEP, 'RUN_SHA256SUMS')
        freeze = checked(VETTING, hashes, 'holdout_freeze.json')
        visit_path = checked(SWEEP, sweep_hashes, 'visit_freeze.json')
        settings = verify_holdout_freeze(freeze, 'WFI04', read_json(visit_path)['visits']['search'])
        record('frozen_archive_verified', 'succeeded', freeze_sha256=sha(freeze),
               current_pipeline_matches=True)
        recovery = audit_recovery(hashes, record)
        windows = nominal_coverage(sweep_hashes, hashes, record)
        misses = audit_misses(hashes, settings['thresholds'], record)
        reserves = reserve_inventory(sweep_hashes, hashes, record)
        precision = development_precision(hashes, settings, record)
        write_json(report, dict(freeze_sha256=sha(freeze), audit_source_sha256=sha(Path(__file__)),
                                recovery=recovery, nominal_coverage=windows, weak_star_loss_replay=misses,
                                archived_control_inventory=reserves, development_precision=precision))
        record('research_report_written', 'succeeded', sha256=sha(report), resources=resources)
    with TemporaryDirectory(dir=OUTPUT) as staging:
        ledger_copy = Path(staging) / 'readiness.sqlite3'
        with closing(sqlite3.connect(LEDGER)) as source, closing(sqlite3.connect(ledger_copy)) as snapshot:
            source.backup(snapshot)
            if snapshot.execute('PRAGMA integrity_check').fetchall() != [('ok',)]:
                raise ValueError('Research ledger failed integrity check')
        ledger_copy.replace(OUTPUT / ledger_copy.name)
        names = (report.name, ledger_copy.name, 'resources.csv')
        manifest = Path(staging) / 'SHA256SUMS'
        manifest.write_text(''.join(f'{sha(OUTPUT / name)}  {name}\n' for name in names))
        manifest.replace(OUTPUT / manifest.name)


if __name__ == '__main__':
    parser = argparse.ArgumentParser(description=__doc__)
    parser.parse_args()
    run()
