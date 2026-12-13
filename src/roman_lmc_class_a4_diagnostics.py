"""Read-only Sprint A4 eclipse and WFI01-820 diagnostics."""
from collections import defaultdict
from datetime import datetime
import json

import numpy as np
from photutils.psf import ImagePSF
from scipy.spatial import cKDTree

from roman_dense_cutouts import sha
from roman_lmc_class_a2 import FLOOR, continuous_groups
from roman_lmc_class_a2_canaries import eclipse_mask
from roman_lmc_class_a3_pixels import phase_groups
from roman_lmc_class_a4_run import A2_ROOT, A3_ROOT, read_verified
from roman_lmc_class_ingest import OUT
from roman_lmc_class_io import write_json
from roman_lmc_class_v2_stages import Archive
from roman_lmc_confirmation import archived, crop_stamp
from roman_lmc_discovery_pixels import inputs, load
from roman_lmc_offline_differences import aligned_residual, average, fit_difference, localize, native_inputs
from roman_lmc_stellar_search import DATA, EVIDENCE, METADATA, PREVIOUS


def eclipse_audit(archive, history):
    scans = read_verified(A3_ROOT, 'discovery_scores')
    noise = {r['star_uid']: r['scan']['noise']['sigma_diff'] for r in scans if not r['is_canary']}
    comparisons = [{r['star_uid']: r for r in record['trials'] if r['kind'] == 'dip'} for record in history]
    assert len(comparisons[0]) == len(comparisons[1]) == 50 and comparisons[0].keys() == comparisons[1].keys()
    rows = []
    for uid, a2 in comparisons[0].items():
        a3 = comparisons[1][uid]
        assert a2['truth'] == a3['truth'] and a2['index'] == a3['index'] == archive.uid_index[uid]
        truth = a2['truth']
        t, visits, _, arms = archive.curve(a3['index'])
        dip = eclipse_mask(t - t[0], truth['period_h'], truth['epoch_h'], truth['duration_h'])
        widths = [min(15, max(map(len, continuous_groups(t, visits, dip & (arms == side))), default=0))
                  for side in range(2)]
        sigma = noise[uid]
        assert sigma is not None and sigma > 0 and min(widths) > 0
        scores = [float(truth['depth'] / (max(FLOOR, sigma) * np.sqrt(1 / w + 1 / 8))) for w in widths]
        paired = min(scores)
        rows.append(dict(star_uid=uid, host_sigma_diff=sigma, depth=truth['depth'], period_h=truth['period_h'],
                         duration_h=truth['duration_h'], matched_frames=widths, discovery_snr=scores[0],
                         holdout_snr=scores[1], paired_snr=paired, a2_recovered=a2['recovered'],
                         a3_recovered=a3['recovered']))
    bins = []
    for lo, hi, label in ((0, 5, '<5'), (5, 7, '5–<7'), (7, np.inf, '≥7')):
        sample = [r for r in rows if lo <= r['paired_snr'] < hi]
        bins.append(dict(paired_snr=label, n=len(sample), a2=sum(r['a2_recovered'] for r in sample),
                         a3=sum(r['a3_recovered'] for r in sample)))
    return dict(formula='depth / (max(host sigma_diff, 0.001) * sqrt(1/w + 1/8)); paired = min(discovery, holdout)',
                assumptions='Maximum contiguous truth-injection width capped at 15 per arm, eight ideal '
                            'out-of-eclipse shoulder samples, independent equal-variance noise, no skew penalty. '
                            'Uses the unmodified host discovery sigma_diff for both arms.',
                bins=bins, trials=rows)


def subtract_epoch_means(stamps, groups, direction, pixels, sources, model, epochs):
    """Explore per-epoch aligned residual means using the frozen native scene operators."""
    native = []
    for side, group in enumerate(groups):
        for i in sorted(group):
            if i in stamps:
                frame = native_inputs(stamps[i], pixels['centers'][i, sources], model, pixels['factor'][i])
                if frame is not None:
                    native.append((side, i, frame))
    design = np.vstack([f[-2] for _, _, f in native])
    assert np.linalg.cond(design) <= 1e5
    static = np.linalg.lstsq(design, np.concatenate([f[-1] for _, _, f in native]), rcond=None)[0]
    aligned = [(s, epochs[i], result) for s, i, f in native if (result := aligned_residual(f, static)) is not None]
    by_epoch = defaultdict(list)
    for _, epoch, frame in aligned:
        by_epoch[epoch].append(frame)
    means = {epoch: average(frames) for epoch, frames in by_epoch.items()}
    centered = [[], []]
    for side, epoch, (data, var, valid) in aligned:
        mean, _, mean_valid = means[epoch]
        residual = data.copy()
        residual[..., 0] -= mean[..., 0]
        centered[side].append((residual, var, valid & mean_valid))
    fitted = fit_difference(*centered, direction)
    if fitted is None:
        raise ValueError('Epoch-mean audit difference fit is degenerate')
    fit, err, _, _, _, chi = fitted
    offset = -fit[len(sources):len(sources) + 2] / fit[0] if abs(fit[0]) > 1e-15 else None
    return dict(significance=(fit[:len(sources)] / err[:len(sources)]).tolist(), reduced_chi2=chi,
                signed_target_dipole_px=offset.tolist() if offset is not None else None,
                high_visits=len(centered[0]), low_visits=len(centered[1]), status='diagnostic_only')


def pixel_audit(archive):
    patch, source = 'wfi01-cadence', 820
    provenance = json.loads(archived(EVIDENCE / f'{patch}_extraction.json').read_text())
    checkpoint = PREVIOUS / f'{patch}_pixels.npz'
    manifest, rows, paths, model_type = inputs(DATA, METADATA, patch)
    assert sha(checkpoint) == provenance['checkpoint_sha256'] and sha(manifest) == provenance['manifest_sha256']
    with np.load(checkpoint) as content:
        pixels = {k: content[k] for k in ('xy', 'centers', 'brightness', 'fitted', 'truth', 'factor', 'visit')}
    assert list(pixels['visit']) == [r['visit'] for r in rows]
    names = ('fitted', 'truth')
    original = [ImagePSF(pixels[k], oversampling=4) for k in names]
    with np.load(archived(A3_ROOT / f'{patch}_psf_support.npz')) as repair:
        repaired = [ImagePSF(repair[k], oversampling=4) for k in names]
    visits = {v: i for i, v in enumerate(pixels['visit'])}
    day = {i: datetime.fromisoformat(r['utc'].replace('Z', '+00:00')).date().isoformat() for i, r in enumerate(rows)}
    epoch = {i: 1 if date == '2026-11-17' else 2 for i, date in day.items()
             if date in ('2026-11-17', '2026-11-29', '2026-11-30')}
    assert len(epoch) == len(rows)
    neighbors = sorted((j for j in cKDTree(pixels['xy']).query_ball_point(pixels['xy'][source], 9)
                        if j != source and pixels['brightness'][j] > .015 * pixels['brightness'][source]),
                       key=lambda j: -pixels['brightness'][j])[:5]
    uid = archive.by_key[patch, str(source)]
    saved = [next(r for r in read_verified(root, 'pixel_vetting') if r.get('patch') == patch and r['source'] == source)
             for root in (A2_ROOT, A3_ROOT)]
    assert all(r['star_uid'] == uid and r['kind'] == 'periodic' for r in saved)
    t, ids, flux, arms = archive.curve(archive.uid_index[uid])
    clock = t - t[0]
    ids = archive.arrays['visits'][ids]
    period = saved[1]['result']['period_h']
    assert period == saved[0]['result']['period_h']
    verdict = []

    def index_groups(high, low):
        return [[visits[v] for v in group] for group in (high, low)]

    historical_groups = [index_groups(r['high'], r['low']) for r in saved]
    jobs = [dict(label=f'A{i} archived', groups=g, models=models, saved=r)
            for i, g, models, r in zip((2, 3), historical_groups, (original, repaired), saved, strict=True)]
    for e, label in ((1, 'Nov 17 alone'), (2, 'Nov 29–30 alone')):
        keep = np.isin(ids, [v for v, j in visits.items() if epoch[j] == e]) & np.isin(arms, (0, 1))
        high, low, phase = phase_groups(clock[keep], flux[keep], ids[keep], set(ids[keep]), period)
        assert min(len(high), len(low)) >= 3
        jobs.append(dict(label=label, groups=index_groups(high, low), models=repaired, phase=phase))
    keep = np.isin(ids, list(visits)) & np.isin(arms, (0, 1))
    high, low, phase = phase_groups(clock[keep], flux[keep], ids[keep], set(ids[keep]), period)
    combined = index_groups(high, low)
    assert all({epoch[i] for i in group} == {1, 2} for group in combined)
    for subtract in (False, True):
        label = 'Both epochs, epoch means subtracted' if subtract else 'Both epochs, no mean subtraction'
        jobs.append(dict(label=label, groups=combined, models=repaired, phase=phase, subtract=subtract))
    stamps = {}
    for i in sorted({i for job in jobs for group in job['groups'] for i in group}):
        assert sha(paths[i]) == rows[i]['cutout_sha256'], paths[i]
        image, _, origin = load(paths[i], rows[i], model_type)
        xy = pixels['centers'][i, source] - origin
        if np.isfinite(xy).all() and (stamp := crop_stamp(image, xy)) is not None:
            stamps[i] = (*stamp[:3], stamp[3] + origin)
    for job in jobs:
        groups = job['groups']
        assert set(groups[0]).isdisjoint(groups[1])
        models = {}
        for name, model in zip(names, job['models'], strict=True):
            if job.get('subtract'):
                result = subtract_epoch_means(stamps, groups, 1, pixels, [source, *neighbors], model, epoch)
            else:
                result, _ = localize(stamps, *groups, 1, pixels, source, neighbors, model, audit_pixels=True)
            if 'saved' in job:
                old = job['saved'][name]
                np.testing.assert_allclose(result['significance'], old['significance'], rtol=0, atol=1e-9)
                assert old['status'] == result['status']
                if 'signed_target_dipole_px' in old:
                    np.testing.assert_allclose(result['signed_target_dipole_px'], old['signed_target_dipole_px'],
                                               rtol=0, atol=1e-9)
            models[name] = result
        epoch_counts = [[sum(epoch[i] == e for i in group) for e in (1, 2)] for group in groups]
        verdict.append(dict(label=job['label'], models=models, phase=job.get('phase'), epoch_counts=epoch_counts,
                            high=[str(pixels['visit'][i]) for i in groups[0]],
                            low=[str(pixels['visit'][i]) for i in groups[1]]))
    return dict(star_uid=uid, period_hours=period, neighbors=neighbors, native_cutouts_checked=len(stamps), rows=verdict,
                notes='Historical rows reuse exact high/low lists and both historical PSFs. Per-epoch tests '
                      'and combined tests use repaired PSFs and include available discovery visits for diagnosis. '
                      'Both combined rows use identical high and low visits drawn from both epochs. The subtraction '
                      'removes inverse-variance epoch means from WCS-aligned residuals. Its S/N omits '
                      'shared-mean covariance and is diagnostic only.')


def run(log):
    records = [read_verified(root, 'canary_recall') for root in (A2_ROOT, A3_ROOT)]
    for name in ('canonical.npz', 'ingest.json', 'star_provenance.csv'):
        archived(A3_ROOT / name)
    archive = Archive(A3_ROOT)
    eclipse = eclipse_audit(archive, records)
    write_json(OUT / 'eclipse_audit.json', eclipse)
    log('eclipse_true_snr', 'succeeded', trials=len(eclipse['trials']), bins=eclipse['bins'])
    pixel = pixel_audit(archive)
    write_json(OUT / 'pixel_audit.json', pixel)
    log('wfi01_820_signed_dipoles', 'succeeded', comparisons=len(pixel['rows']),
        verified_cutouts=pixel['native_cutouts_checked'])
    write_json(OUT / 'diagnostics.json', dict(a2=A2_ROOT.name, a3=A3_ROOT.name,
                                            eclipse_bins=eclipse['bins'], pixel_modes=len(pixel['rows'])))


def report(log):
    from roman_lmc_class_a3 import Ensemble as A3Ensemble

    def current(name):
        return json.loads((OUT / f'{name}.json').read_text())

    a2, a3 = [read_verified(root, 'canary_recall') for root in (A2_ROOT, A3_ROOT)]
    old = read_verified(A3_ROOT, 'flare_veto_counts')
    audit = current('common_mode_audit')
    release = current('release_preflight')
    dry = current('dry_run')
    eclipse = current('eclipse_audit')
    pixel = current('pixel_audit')
    legacy = A3Ensemble(Archive(A3_ROOT))
    legacy_fraction = float(legacy.flags.any(axis=0).sum() / (legacy.counts[0] > 0).sum())
    bright = eclipse['bins'][-1]
    dry_resources = current('a4_dry_resources')
    audit_resources = current('a4_diagnostics_resources')
    archived_metrics = [[old_sprint['recall'][k]['recovered'] for k in ('periodic', 'dip', 'flare')]
                        for old_sprint in (a2, a3)]
    perf = dict(a2=archived_metrics[0], a3=archived_metrics[1], a4_full_replay=None,
                a3_flagged_fraction=legacy_fraction, a4_flagged_fraction=audit['flagged_visits_fraction'])
    status = 'blocked' if not release['passed'] else 'pending'
    write_json(OUT / 'summary.json', dict(sprint='A4', full_replay=status.upper(),
                                        release_gate=release, results=perf, resources=[dry_resources, audit_resources]))
    lines = [
        '# Discovery Funnel v2 Sprint A4',
        '',
        f"Full replay {status} after the Docker dry gate. "
        f"The detector-rate veto flagged {audit['unique_flagged_detector_visits']:,} of "
        f"{audit['unique_detector_visits']:,} detector-visits "
        f"({audit['flagged_visits_fraction']:.2%}, limit <5%). "
        f"It flagged {release['flagged_canary_peaks']}/50 injected flare peak visits (limit 5) "
        f"and caught {audit['flagged_visits']}/10 A2 shared-peak visits.",
        '',
        'The frozen 200-star audit verified visit disjointness, buffering, the known source merge '
        f"({dry['known_merge_uid']}), and exact row-permutation invariance. "
        f"{len(dry['null_alerts'])}/20 shuffled quiet controls alerted. Their records are in dry_run.json.",
        '',
        '| Metric | A2 | A3 | A4 |',
        '|---|---:|---:|---:|',
        f"| Pulsators recovered | {perf['a2'][0]}/50 | {perf['a3'][0]}/50 | Unmeasured |",
        f"| Eclipses recovered | {perf['a2'][1]}/50 | {perf['a3'][1]}/50 | Unmeasured |",
        f"| Eclipses with theoretical paired S/N ≥7 | {bright['a2']}/{bright['n']} | {bright['a3']}/{bright['n']} | Unmeasured |",
        f"| Flare canaries pre/post common-mode veto | {perf['a2'][2]}/50, no veto | "
        f"{old['recovery_by_stage']['pre_common_mode']}/50 → {perf['a3'][2]}/50 | Unmeasured |",
        f"| Live positive/reversed flares, pre → post veto | "
        f"{a2['positive_flare_triggers']}/{a2['sign_reversed_flare_triggers']}, no veto | "
        f"{'/'.join(map(str, old['live']['pre_common_mode']))} → "
        f"{a3['positive_flare_triggers']}/{a3['sign_reversed_flare_triggers']} | Unmeasured |",
        f"| Flagged detector-visits, any sign | No veto | {legacy_fraction:.2%} | {audit['flagged_visits_fraction']:.2%} |",
        '',
        'The A3 fraction is reconstructed from the frozen unmodified A3 ensemble and its original rule. '
        f"A3 recorded {old['recovery_by_stage']['pre_asymmetry']}/50 flare recoveries and "
        f"{'/'.join(map(str, old['live']['pre_asymmetry']))} live positive/reversed triggers before asymmetry.",
        '',
        '## Detector-rate veto',
        '',
        '| Detector | Flagged | Usable | Fraction |',
        '|---|---:|---:|---:|',
    ]
    if dry['null_alerts']:
        nulls = ', '.join(f"{entry['star_uid']} ({', '.join(entry['alerts'])})" for entry in dry['null_alerts'])
        lines[6:6] = [f'Shuffled alerts: {nulls}.', '']
    for det, row in audit['rates_by_detector'].items():
        lines.append(f"| {det} | {row['flagged']} | {row['usable_visits']} | {row['fraction']:.2%} |")
    lines.extend((
        '',
        'The two signs use the frozen unmodified ensemble, with per-star chronological-block medians and '
        '2.5 times the block MAD scale with a 0.001 floor. For each sign the denominator is the number '
        'of usable stars at that detector-visit. The final rate table counts each detector-visit once.',
        '',
        '## Eclipse sampling and noise ceiling',
        '',
        '| Theoretical paired S/N | Trials | A2 recovered | A3 recovered |',
        '|---|---:|---:|---:|',
    ))
    for row in eclipse['bins']:
        lines.append(f"| {row['paired_snr']} | {row['n']} | {row['a2']} | {row['a3']} |")
    lines.extend(('', eclipse['formula'] + '.', eclipse['assumptions'], '',
                  '## WFI01-820 high-minus-low image audit', '',
                  '| Visits and method | High + low | PSF1 S/N | PSF1 (dx, dy), px | PSF2 S/N | PSF2 (dx, dy), px |',
                  '|---|---:|---:|---:|---:|---:|'))
    for row in pixel['rows']:
        a, b = (row['models'][k] for k in ('fitted', 'truth'))
        adx, ady = a['signed_target_dipole_px']
        bdx, bdy = b['signed_target_dipole_px']
        lines.append(f"| {row['label']} | {a['high_visits']} + {a['low_visits']} | "
                     f"{a['significance'][0]:.3f} | {adx:+.3f}, {ady:+.3f} | "
                     f"{b['significance'][0]:.3f} | {bdx:+.3f}, {bdy:+.3f} |")
    seconds = dry_resources['wall_seconds'] + audit_resources['wall_seconds']
    rss = max(dry_resources['peak_rss_bytes'], audit_resources['peak_rss_bytes']) / 1024**2
    late_a3 = pixel['rows'][1]['epoch_counts']
    lines.extend(('', f'The archived A3 stack used {late_a3[0][0]} Nov 17 and {late_a3[0][1]} Nov 29–30 '
                  f'high-state visits, with {late_a3[1][0]} and {late_a3[1][1]} low-state visits, respectively.',
                  pixel['notes'], '',
                  f'Peak science-process RSS was {rss:.1f} MiB. Dry and diagnostic science stages took a total of '
                  f'{seconds:.2f} s of wall time inside Docker, excluding startup and archive sealing.', ''))
    rendered = '\n'.join(lines)
    (OUT / 'README.md').write_text(rendered)
    print(rendered, flush=True)
    log('sprint_a4_report', 'succeeded', full_replay=status)
