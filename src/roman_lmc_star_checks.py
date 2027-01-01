"""Pixel checks on chosen stars of the variability ranking.

Exploratory. The frozen localization thresholds are reused as they are and no
tier, receipt or holdout changes. Frames are called high or low from the light
curve of the *neighbouring* frames, never from their own flux, so noise in a
frame cannot place itself in the difference image. Control stars get the same
frames, and also their own groups, to show what ordinary stars do.
"""
import argparse
import csv
import json
import os
import re
import resource
import warnings
from functools import lru_cache
from pathlib import Path

import numpy as np

from code_version import code_version
from progress import file_sha256, network_disabled, parse_sha256sums, write_sha256sums
from roman_lmc_variability_ranking import (EPOCH_GAP_HOURS, BLOCK_HOURS, block_order, frequencies, positive_range, sinusoid_scores,
                                           standardize)

RANKING_ROOT = Path('outputs/roman-lmc-variability-ranking')
FIELD = Path('outputs/roman-lmc-class-search/20261213T174013Z')
HOLD = Path('outputs/roman-lmc-holdout/20261211T044638Z')
PACKS = Path('tmp/roman-lmc-holdout/20261211T044638Z')
PHASE = Path('outputs/roman-lmc-phase/20261211T054459Z')
DISCOVERY = Path('outputs/roman-lmc-discovery')
REFERENCE = Path('data/lmc-sample/r0101802001001001001_0001_wfi09_f146_cal.asdf')
REFERENCE_SHA = '2d94db4cf377f015504980ae15cf547b888d349177c1e3868fee393cbee5d254'
PATCH = Path('tmp/roman-lmc-discovery/wfi09-fresh_pixels.npz')
SWEEP = Path('/sweep/20261211T134603Z')
ALERTS = Path('/sweep/detector-vetting/20261211T231125Z')
OUT = Path('result')

SEED = 20261222
STARS = ('WFI09-243430', 'WFI09-244831')
MAX_STARS = 4
ELSEWHERE = 'WFI03-80941'     # only twenty stamps, from the dip windows of an earlier alert
WINDOW_HOURS = .25
MIN_NEIGHBORS = 3
CONTROLS = 30
REFERENCES = 32
MIN_PSF_STARS = 5             # the project's own minimum in supported_epsf
SHUFFLES = 199
PASS = 'target_supported'
GATE_SNR = 4.                 # the frozen target threshold in localize()


def star_list(text):
    names = list(dict.fromkeys(name for name in re.split(r'[\s,]+', text.upper()) if name))
    if not 1 <= len(names) <= MAX_STARS or not all(re.fullmatch(r'WFI09-\d{1,7}', n) or n == ELSEWHERE for n in names):
        raise argparse.ArgumentTypeError(f'give 1 to {MAX_STARS} names such as WFI09-243430')
    return names


def configure(argv=None):
    """Exploratory settings. The localization thresholds are frozen and are not among them."""
    global WINDOW_HOURS, CONTROLS
    parser = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    parser.add_argument('--stars', type=star_list, default=list(STARS))
    parser.add_argument('--window-minutes', type=positive_range(6., 60.), default=15.)
    parser.add_argument('--controls', type=positive_range(10, 60, int), default=30)
    defaults, chosen = vars(parser.parse_args([])), vars(parser.parse_args(argv))
    WINDOW_HOURS, CONTROLS = chosen['window_minutes']/60, chosen['controls']
    return dict(values=chosen, changed=sorted(k for k, v in chosen.items() if v != defaults[k]))


def verdict(entry):
    """Plain summary of one star. Undecided means the test could not have reached the gate."""
    if entry.get('status') == 'insufficient_psf_stars':
        return dict(code='not_testable', label='Not testable here',
                    reason='Too few usable PSF stars in the stamps on this computer.')
    halves = [r for half in ('discovery', 'holdout') for r in entry['tests'][half].values()]
    both = [r for r in entry['tests']['combined'].values() if 'fraction' in r]
    if not both:
        return dict(code='not_testable', label='Not testable here', reason='Too few usable frames.')
    if all(r['status'] == PASS for r in halves):
        return dict(code='passes', label='Passes', reason='The change sits on the star with every PSF, in both parts of the data.')
    if all(r['status'] == PASS for r in both):
        return dict(code='once', label='On the star, seen once',
                    reason='Every PSF places the change on the star when all frames are used, but it does not repeat in both parts.')
    best = max(both, key=lambda r: r['expected_significance'])
    quiet = max((abs(c['significance']) for c in entry['controls_same_frames'] if c['half'] == 'combined'), default=0.)
    numbers = (f"Pixels show {100*best['fraction']:.2f} ± {100*best['fraction_error']:.2f}%, the light curve calls for "
               f"{100*best['expected_fraction']:.2f}%. The largest control star reaches {quiet:.1f} sigma.")
    if best['expected_significance'] < GATE_SNR:
        return dict(code='undecided', label='Undecided: change too small for this test',
                    reason=f"{numbers} At most {best['expected_significance']:.1f} sigma was possible and {GATE_SNR:.0f} are needed.")
    return dict(code='fails', label='Does not pass', reason=numbers)


def check(condition, message):
    if not condition:
        raise ValueError(message)


def read_json(path):
    return json.loads(Path(path).read_text())


@lru_cache
def manifest(path):
    return parse_sha256sums(path.read_text()) if path.is_file() else {}


def sealed(root, name):
    """Path of an archived file whose bytes still match the archive's manifest."""
    for listing in ('SHA256SUMS', 'RUN_SHA256SUMS'):
        sums = manifest(root/listing)
        if name in sums:
            check(sums[name] == file_sha256(root/name), f'{root/name} changed')
            return root/name
    raise ValueError(f'{root/name} is not sealed')


def ranking_archive():
    """Newest sealed ranking, unless RANKING names one run folder."""
    chosen = os.environ.get('RANKING', '').strip()
    if chosen:
        path = Path(chosen)
        if not path.is_absolute():
            path = RANKING_ROOT/chosen if '/' not in chosen else Path(chosen)
        check((path/'SHA256SUMS').is_file(), f'{path} is not a sealed ranking archive')
        return path
    runs = sorted(path for path in RANKING_ROOT.iterdir()
                  if re.fullmatch(r'\d{8}T\d{6}Z', path.name) and (path/'SHA256SUMS').is_file())
    check(runs, 'No sealed ranking archive')
    return runs[-1]


def neighbor_prediction(t, y):
    """Mean brightness of the other frames within the window, for every frame."""
    near = np.abs(t[:, None]-t[None]) <= WINDOW_HOURS
    np.fill_diagonal(near, False)
    count = near.sum(1)
    return np.where(count >= MIN_NEIGHBORS, near@y/np.maximum(count, 1), np.nan)


def split_groups(prediction, use, share=1/3):
    """Highest and lowest share of the usable frames by predicted brightness."""
    rows = np.flatnonzero(use & np.isfinite(prediction))
    order = rows[np.argsort(prediction[rows], kind='stable')]
    n = int(len(order)*share)
    return order[len(order)-n:], order[:n]


def load_curves():
    with np.load(sealed(FIELD, 'canonical.npz')) as z:
        a = {k: z[k] for k in ('offsets', 'visits', 'visit', 't', 'arm', 'y', 'field', 'source', 'fields')}
    fields = [str(f) for f in a['fields']]
    out = {}
    for lo, hi in zip(a['offsets'][:-1], a['offsets'][1:], strict=True):
        labels = np.unique(a['field'][lo:hi])
        if len(labels) != 1 or fields[labels[0]] not in ('WFI09', 'WFI03'):
            continue
        s = slice(lo, hi)
        out[fields[labels[0]], int(a['source'][lo])] = dict(
            visit=[str(v) for v in a['visits'][a['visit'][s]]], t=a['t'][s], y=a['y'][s].astype(float), arm=a['arm'][s])
    return out


def on_visits(curve, visits):
    """Light curve arrays on a common visit list, NaN or -1 where the star has no measurement."""
    index = {v: i for i, v in enumerate(visits)}
    y, arm = np.full(len(visits), np.nan), np.full(len(visits), -1)
    rows = [index[v] for v in curve['visit']]
    y[rows], arm[rows] = curve['y'], curve['arm']
    prediction = np.full(len(visits), np.nan)
    prediction[rows] = neighbor_prediction(curve['t'], curve['y'])
    return y, arm, prediction


def epsf_pair(stamp, center, stars, visits, log, label):
    """Two empirical PSFs from disjoint stars and disjoint visits."""
    from roman_dense_photometry import psf_samples
    from roman_lmc_class_a3_pixels import supported_epsf
    from roman_lmc_microstamps_science import frame_for, reference_shift
    models = []
    for side in (0, 1):
        samples, used = [], {}
        group = stars[side::2] if len(stars) >= 10 else stars
        block = np.array_split(visits, 2)[side]
        for v in block[np.unique(np.linspace(0, len(block)-1, min(28, len(block)), dtype=int))]:
            for j in group:
                s = stamp(j, v)
                if s is None:
                    continue
                frame = frame_for(dict(data=s[0][None], err=s[1][None], dq=s[2][None]), 0)
                p = center(j, v)-s[3]
                shift = reference_shift(frame, p)
                sample = psf_samples(frame, p+shift) if shift is not None else None
                if sample is not None:
                    samples.append(sample)
                    used[j] = used.get(j, 0)+1
        if len(used) < MIN_PSF_STARS:
            log('epsf_pair', 'insufficient_psf_stars', group=f'{label}-{side}', usable_stamps=used,
                rejected=sorted(set(group)-set(used)))
            return None
        models.append(supported_epsf(samples, set(used), log, f'{label}-{side}'))
    return models


def compact(result):
    keys = ('status', 'reason', 'failure_reasons', 'high_visits', 'low_visits', 'contrasts', 'significance',
            'temporal_split_significance', 'target_apparent_dipole_pixels', 'signed_target_dipole_px', 'reduced_chi2')
    return {k: result[k] for k in keys if k in result}


def score_curve(t, y, rng, shuffles=SHUFFLES):
    """Ranking score of one light curve and how often shuffled half-hour blocks beat it."""
    q = standardize(t, y)
    if q is None:
        return dict(score=None)
    epoch = np.r_[0, np.cumsum(np.diff(t) > EPOCH_GAP_HOURS)]
    f = frequencies(t, epoch)
    one = np.ones((1, len(t)))
    score, period = sinusoid_scores(t, epoch, q[0][None], one, f)
    null = [sinusoid_scores(t, epoch, q[0][None, block_order(t, epoch, rng)], one, f)[0][0] for _ in range(shuffles)]
    return dict(score=float(score[0]), period_h=float(period[0]),
                p=float((1+np.sum(np.array(null) >= score[0]))/(shuffles+1)))


def phase_design(xy):
    x, y = 2*np.pi*xy.T
    return np.column_stack((np.ones(len(xy)), np.sin(x), np.cos(x), np.sin(y), np.cos(y),
                            np.sin(x)*np.sin(y), np.sin(x)*np.cos(y), np.cos(x)*np.sin(y), np.cos(x)*np.cos(y)))


def persistence_check(xy, sky, centers, clock, level):
    """Share of frames whose target pixel held a much brighter star within the previous half hour."""
    import asdf
    from scipy.ndimage import maximum_filter
    check(file_sha256(REFERENCE) == REFERENCE_SHA, 'Reference image changed')
    with asdf.open(REFERENCE, lazy_load=True) as f:
        image = np.nan_to_num(np.array(f['roman']['data'], dtype=np.float32))
        saturated = (np.array(f['roman']['dq'], dtype=np.uint32) & 2) != 0
        wcs = f['roman']['meta']['wcs']
    image -= np.median(image)
    image[saturated] = max(float(image.max()), 1e6)
    peak = (image == maximum_filter(image, 5)) & (image > 0)
    y, x = np.nonzero(peak & (image >= 2*min(level.values())))
    value = image[y, x]
    stars = np.column_stack(wcs(x, y, with_bounding_box=False))
    scale = np.array([np.cos(np.deg2rad(sky[0, 1])), 1.])
    prepared = {}
    for j, flux in level.items():
        near = np.argsort(np.hypot(*(xy-xy[j]).T))[:120]
        design = np.column_stack(((sky[near]-sky[j])*scale, np.ones(len(near))))
        # A target's peak pixel holds roughly a fifth of its flux, so ten times brighter means peak >= 2 x flux.
        bright = (stars[value >= 2*flux]-sky[j])*scale
        bright = np.column_stack((bright, np.ones(len(bright))))
        prepared[j] = [bright@np.linalg.lstsq(design, centers[i, near], rcond=None)[0] for i in range(len(centers))]

    def test(j, frames):
        hits, covered = [], 0
        for i in frames:
            earlier = np.flatnonzero((clock < clock[i]) & (clock >= clock[i]-.5))
            covered += len(earlier) > 0
            if any((np.hypot(*(prepared[j][k]-centers[i, j]).T) < 3).any() for k in earlier):
                hits.append(int(i))
        return dict(frames=covered, after_bright_star=len(hits), bright_stars=len(prepared[j][0]))
    return test


def wfi09(curves, name, log):
    """Check one star. References and controls are its own, so its result never depends on the other stars asked for."""
    from photutils.psf import ImagePSF
    from roman_lmc_microstamps_science import frame_for, reference_shift
    from roman_lmc_offline_differences import localize, native_inputs
    freeze = read_json(sealed(HOLD, 'holdout_freeze.json'))
    packs = read_json(sealed(HOLD, 'holdout_acquisition.json'))['results']
    visits = [r['visit'] for r in freeze['visits']]
    check(visits == [r['visit'] for r in packs], 'Visit order changed')
    geometry = PACKS/'holdout_geometry.npz'
    check(file_sha256(geometry) == freeze['geometry_sha256'], 'Geometry changed')
    with np.load(geometry) as z:
        wcs_centers = z['centers']
    stars = freeze['stars']
    ids = [s['source'] for s in stars]
    xy = np.array([s['xy'] for s in stars])
    source = int(name.split('-')[1])
    check(source in ids and ('WFI09', source) in curves,
          f'{name} has no stamps on this computer. Only bright WFI09 stars of the 11 December holdout do')
    targets = [ids.index(source)]
    single = np.array([len(s['sky_deg']) == 1 and ('WFI09', s['source']) in curves for s in stars])
    single[targets] = False
    noise = np.log([s['discovery_error'] for s in stars])
    clean = np.flatnonzero(single & (np.array([s['crowding'] for s in stars]) <= .05))
    distance = np.min([np.hypot(*(xy-xy[j]).T) for j in targets], axis=0)
    references = clean[np.argsort(distance[clean])][:REFERENCES]
    left = np.setdiff1d(np.flatnonzero(single), references)
    controls = left[np.argsort(np.min([np.abs(noise[left]-noise[j]) for j in targets], axis=0))][:CONTROLS]
    keep = [*targets, *references.tolist(), *controls.tolist()]
    slot = {j: k for k, j in enumerate(keep)}
    data = np.zeros((len(visits), len(keep), 33, 33), np.float32)
    err, dq = np.zeros_like(data), np.zeros(data.shape, np.uint32)
    origins = np.zeros((len(visits), len(keep), 2))
    for i, receipt in enumerate(packs):
        path = PACKS/'micro-stamps'/f'{receipt["visit"]}.npz'
        check(file_sha256(path) == receipt['sha256'], f'{path} changed')
        with np.load(path) as z:
            data[i], err[i], dq[i], origins[i] = (z[k][keep] for k in ('data', 'err', 'dq', 'origins'))
    print('WFI09 stamps', data.shape, flush=True)

    def stamp(j, i):
        k = slot[j]
        return data[i, k], err[i, k].astype(float), dq[i, k], origins[i, k]

    # Registration: median centroid offset of the reference stars in each frame.
    centers = wcs_centers.copy()
    shifts = np.full((len(visits), 2), np.nan)
    for i in range(len(visits)):
        found = []
        for j in references:
            s = stamp(j, i)
            shift = reference_shift(frame_for(dict(data=s[0][None], err=s[1][None], dq=s[2][None]), 0), centers[i, j]-s[3])
            if shift is not None:
                found.append(shift)
        if len(found) >= 8:
            shifts[i] = np.median(found, axis=0)
    centers += shifts[:, None]
    # Pixel offset of each modeled neighbor from a local linear map of sky to detector.
    sky = np.array([s['sky_deg'][0] for s in stars])
    scale = np.array([np.cos(np.deg2rad(sky[0, 1])), 1.])
    scenes = {}
    for j in keep:
        near = np.argsort(np.hypot(*(xy-xy[j]).T))[:60]
        design = np.column_stack(((sky[near]-sky[j])*scale, np.ones(len(near))))
        others = (np.array(stars[j]['sky_deg'])-sky[j])*scale
        scene = np.empty((len(visits), len(others), 2))
        for i in range(len(visits)):
            matrix = np.linalg.lstsq(design, wcs_centers[i, near], rcond=None)[0][:2]
            scene[i] = centers[i, j]+others@matrix
        scenes[j] = scene
    every = np.arange(len(visits))
    pairs = {'local': epsf_pair(stamp, lambda j, i: wcs_centers[i, j], references.tolist(), every, log, 'WFI09-local')}
    extraction = read_json(sealed(DISCOVERY, 'wfi09-fresh_extraction.json'))
    check(file_sha256(PATCH) == extraction['checkpoint_sha256'], 'Archived PSF file changed')
    with np.load(PATCH) as z:
        pairs['archived'] = [ImagePSF(z[k], oversampling=4) for k in ('fitted', 'truth')]
    factor = np.ones(len(visits))

    def sensitivity(j, high, low, result):
        """Measured contrast against the one the light curve calls for, in units of the star's own flux."""
        if 'contrasts' not in result:
            return result
        level = float(np.nanmedian(flux[j]))
        y = series[j][0]
        expected = float(np.nanmean(y[high])-np.nanmean(y[low]))
        error = result['uncertainties'][0]/level
        return dict(compact(result), fraction=result['contrasts'][0]/level, fraction_error=error,
                    expected_fraction=expected, expected_significance=expected/error)

    def run(j, high, low, psf):
        frames = {int(i): stamp(j, i) for i in np.r_[high, low]}
        n = scenes[j].shape[1]
        return localize(frames, high, low, 1, dict(centers=scenes[j], factor=factor), 0, list(range(1, n)), psf)

    # Forced PSF photometry, relative to the median of the control stars.
    def psf_flux(j):
        flux = np.full(len(visits), np.nan)
        for i in range(len(visits)):
            frame = native_inputs(stamp(j, i), scenes[j][i], pairs['local'][0], 1.)
            if frame is not None:
                flux[i] = np.linalg.lstsq(frame[6], frame[7], rcond=None)[0][0]
        return flux
    flux = {j: psf_flux(j) for j in [*targets, *controls.tolist()]}
    series = {j: on_visits(curves['WFI09', ids[j]], visits) for j in flux}
    clock = np.full(len(visits), np.nan)
    for j in flux:
        c = curves['WFI09', ids[j]]
        clock[[visits.index(v) for v in c['visit']]] = c['t']
    rng = np.random.default_rng(SEED)

    def photometry(j):
        with warnings.catch_warnings():
            warnings.simplefilter('ignore', RuntimeWarning)       # frames where every star is masked
            peers = np.nanmedian([flux[k]/np.nanmedian(flux[k]) for k in controls if k != j], axis=0)
        y = flux[j]/np.nanmedian(flux[j])/peers-1
        use = np.isfinite(y) & np.isfinite(clock) & np.isfinite(series[j][0])
        row = score_curve(clock[use], y[use], rng)
        phase = scenes[j][use, 0] % 1
        design = phase_design(phase)
        cleaned = y[use]-design@np.linalg.lstsq(design, y[use], rcond=None)[0]
        after = score_curve(clock[use], cleaned, rng)
        prediction = series[j][2][use]
        ok = np.isfinite(prediction)
        return dict(row, points=int(use.sum()), after_pixel_phase=after,
                    correlation_with_neighbor_prediction=float(np.corrcoef(y[use][ok], prediction[ok])[0, 1])), y

    persistence = persistence_check(xy, sky, wcs_centers, clock, {j: float(np.nanmedian(flux[j])) for j in targets})
    report, images, table = {}, {}, []
    for j in targets:
        name = f'WFI09-{ids[j]}'
        _, arm, prediction = series[j]
        entry = dict(modeled_neighbors=scenes[j].shape[1]-1, crowding=stars[j]['crowding'], tests={}, controls_same_frames=[])
        entry['photometry'], y = photometry(j)
        for i in np.flatnonzero(np.isfinite(y) & np.isfinite(clock)):
            table.append(dict(star=name, visit=visits[i], hours=clock[i], arm=int(arm[i]), psf_flux=y[i],
                              archived_flux=series[j][0][i], neighbor_prediction=prediction[i],
                              x=scenes[j][i, 0, 0], y=scenes[j][i, 0, 1]))
        good = np.isfinite(shifts[:, 0])
        for half, members in (('discovery', arm == 0), ('holdout', arm == 1), ('combined', arm >= 0)):
            high, low = split_groups(prediction, members & good)
            entry['tests'][half] = {}
            entry.setdefault('persistence', {})[half] = dict(high=persistence(j, high), low=persistence(j, low))
            for pair, models in pairs.items():
                for m, psf in enumerate(models):
                    result, image = run(j, high, low, psf)
                    entry['tests'][half][f'{pair}-{m}'] = sensitivity(j, high, low, result)
                    if image is not None and pair == 'local' and m == 0:
                        images[f'{name}-{half}'] = image['difference']
            for c in controls:
                result, _ = run(c, high, low, pairs['local'][0])
                if 'significance' in result:
                    entry['controls_same_frames'].append(dict(
                        half=half, source=ids[c], status=result['status'], significance=result['significance'][0],
                        fraction=result['contrasts'][0]/float(np.nanmedian(flux[c]))))
        report[name] = entry
        print(name, {h: {k: (r['status'], round(r['significance'][0], 1)) for k, r in t.items() if 'significance' in r}
                     for h, t in entry['tests'].items()}, flush=True)
    own = []
    for c in controls:
        _, arm, prediction = series[c]
        row = dict(source=ids[c], photometry=photometry(c)[0], halves={})
        for half, members in (('discovery', arm == 0), ('holdout', arm == 1), ('combined', arm >= 0)):
            high, low = split_groups(prediction, members & np.isfinite(shifts[:, 0]))
            row['halves'][half] = (sensitivity(c, high, low, run(c, high, low, pairs['local'][0])[0])
                                   if len(high) >= 3 else {})
        own.append(row)
    track = dict(minimum=np.nanmin(wcs_centers[:, targets[0]], axis=0).tolist(),
                 maximum=np.nanmax(wcs_centers[:, targets[0]], axis=0).tolist())
    return report[name], dict(controls=own, references=[ids[j] for j in references], track=track, registered_frames=int(np.isfinite(shifts[:, 0]).sum()),
                              median_shift_px=np.nanmedian(shifts, axis=0).tolist()), images, table


def wfi03(curves, log):
    """Twenty archived stamps, all from the dip windows of an earlier alert."""
    import asdf
    from roman_lmc_microstamps_science import frame_for, reference_shift
    from roman_lmc_offline_differences import localize
    prefix = 'detectors/WFI03/'
    freeze = read_json(sealed(SWEEP, prefix+'cohort_freeze.json'))
    catalog = {r['source']: np.array(r['sky_deg']) for r in freeze['targets']}
    curve = curves['WFI03', 80941]
    alerts = sorted((ALERTS/'alert-stamps').glob('WFI03-*.npz'))
    held = [p.stem.split('-')[1] for p in alerts]
    discovery = [v for v, a in zip(curve['visit'], curve['arm'], strict=True) if a == 0 and v not in held]
    training = [discovery[i] for i in np.unique(np.linspace(0, len(discovery)-1, 56, dtype=int))]
    visits = sorted(held+training)
    index = {v: i for i, v in enumerate(visits)}
    stamps, centers, sources = {}, {}, None
    for v in visits:
        path = sealed(SWEEP, f'{prefix}results/retained/{v}.npz')
        with np.load(path) as z:
            sources = z['source'].tolist()
            for k, s in enumerate(sources):
                stamps[s, index[v]] = (z['data'][k], z['err'][k].astype(float), z['dq'][k], z['origins'][k].astype(float))
        with asdf.open(sealed(SWEEP, f'{prefix}headers/{v}.asdf'), lazy_load=True) as f:
            wcs = f['roman']['meta']['wcs']
            for s in [*sources, 80941]:
                centers[s, index[v]] = np.asarray(wcs.invert(*catalog[s].T, with_bounding_box=False)).T.reshape(-1, 2)
    for path, v in zip(alerts, held, strict=True):
        with np.load(sealed(ALERTS, f'alert-stamps/{path.name}')) as z:
            check(z['source'].tolist() == [80941], path)
            stamps[80941, index[v]] = (z['data'][0], z['err'][0].astype(float), z['dq'][0], z['origins'][0].astype(float))
    models = epsf_pair(lambda s, i: stamps.get((s, i)), lambda s, i: centers[s, i][0], sources,
                       np.array([index[v] for v in training]), log, 'WFI03')
    if models is None:
        return dict(status='insufficient_psf_stars', tests={}, frames=len(held), reference_stars=sources), {}
    for v in held:
        i, found = index[v], []
        for s in sources:
            q = stamps[s, i]
            shift = reference_shift(frame_for(dict(data=q[0][None], err=q[1][None], dq=q[2][None]), 0), centers[s, i][0]-q[3])
            if shift is not None:
                found.append(shift)
        check(len(found) >= 3, f'{v}: too few registration stars')
        for s in [*sources, 80941]:
            centers[s, i] = centers[s, i]+np.median(found, axis=0)
    _, arm, prediction = on_visits(curve, visits)
    use = np.isin(np.arange(len(visits)), [index[v] for v in held])
    high, low = split_groups(prediction, use, 1/2)
    images, tests, controls = {}, {}, []
    for s in [80941, *sources]:
        n = min(len(centers[s, index[v]]) for v in held)
        scene = np.full((len(visits), n, 2), np.nan)
        for v in held:
            scene[index[v]] = centers[s, index[v]][:n]
        frames = {int(i): stamps[s, i] for i in np.r_[high, low]}
        for m, psf in enumerate(models):
            result, image = localize(frames, high, low, 1, dict(centers=scene, factor=np.ones(len(visits))), 0,
                                     list(range(1, n)), psf)
            if s == 80941:
                tests[f'local-{m}'] = compact(result)
                if image is not None and m == 0:
                    images['WFI03-80941-dip-windows'] = image['difference']
            elif m == 0:
                controls.append(dict(source=s, **compact(result)))
    print('WFI03-80941', {k: (r['status'], r.get('significance')) for k, r in tests.items()}, flush=True)
    return dict(tests={'dip_windows': tests}, controls_same_frames=controls, frames=len(held),
                frames_by_arm={str(a): int(np.sum(arm[use] == a)) for a in (-1, 0, 1)},
                reference_stars=sources), images


def unused_visits(source, period, curves, rng):
    """Predict a star at late visits the ranking never used, from the ranked light curve alone."""
    from astropy.time import Time
    freeze = read_json(sealed(HOLD, 'holdout_freeze.json'))
    with sealed(PHASE, 'lead_independent_lightcurves.csv').open() as stream:
        rows = [r for r in csv.DictReader(stream) if r['source'] == str(source) and r['detector'] == 'WFI09']
    if len(rows) < 30:
        return None
    curve = curves['WFI09', source]
    check(not {r['visit'] for r in rows} & set(curve['visit']), 'Visits are not independent')
    utc = {r['visit']: r['utc'] for r in freeze['visits']}
    known = np.array([Time(utc[v].replace('+00:00', '').replace(' ', 'T')).mjd*24 for v in curve['visit']])
    slope, offset = np.polyfit(known-known[0], curve['t'], 1)
    t = np.array([Time(r['utc'].replace('+00:00', '').replace(' ', 'T')).mjd*24 for r in rows])
    clock = t
    t = slope*(t-known[0])+offset
    y = np.array([float(r['flux']) for r in rows])
    y = y/np.median(y)-1
    phase = np.array([[float(r['phase_x']), float(r['phase_y'])] for r in rows])
    design = phase_design(phase)
    cleaned = y-design@np.linalg.lstsq(design, y, rcond=None)[0]
    near = np.abs(t[:, None]-curve['t'][None]) <= WINDOW_HOURS
    ok = near.sum(1) >= MIN_NEIGHBORS
    prediction = (near@curve['y'])/np.maximum(near.sum(1), 1)
    order = np.argsort(t)
    order = order[ok[order]]
    t, prediction = t[order], prediction[order]
    out = dict(visits=len(rows), predicted=int(ok.sum()), clock_slope=float(slope))
    # A steady sinusoid at the search peak, fitted to the ranked curve only, reaches every unused visit.
    def wave(x):
        return np.column_stack((np.ones(len(x)), np.cos(2*np.pi*x/period), np.sin(2*np.pi*x/period)))
    everywhere = np.argsort(slope*(clock-known[0])+offset)
    clock = (slope*(clock-known[0])+offset)[everywhere]
    steady = wave(clock)@np.linalg.lstsq(wave(curve['t']), curve['y'], rcond=None)[0]
    zero = np.zeros(len(clock), int)
    null = [np.corrcoef(steady, cleaned[everywhere][block_order(clock, zero, rng)])[0, 1] for _ in range(1999)]
    r = np.corrcoef(steady, cleaned[everywhere])[0, 1]
    out['steady_sinusoid'] = dict(period_h=period, correlation=float(r), p=float((1+np.sum(np.array(null) >= r))/2000))
    if len(t) < 12:
        return out
    epoch = np.zeros(len(t), int)
    out['blocks'] = int(len(np.unique(np.floor(t/BLOCK_HOURS))))
    for label, values in (('raw', y[order]), ('pixel_phase_removed', cleaned[order])):
        r = np.corrcoef(prediction, values)[0, 1]
        null = [np.corrcoef(prediction, values[block_order(t, epoch, rng)])[0, 1] for _ in range(1999)]
        gain = np.polyfit(prediction, values, 1)[0]
        out[label] = dict(correlation=float(r), p=float((1+np.sum(np.array(null) >= r))/2000), slope=float(gain))
    return out


def main():
    settings = configure()
    names = settings['values']['stars']
    check(network_disabled(), 'Offline required')
    OUT.mkdir()
    curves = load_curves()
    events = []

    def log(stage, status, **details):
        events.append(dict(stage=stage, status=status, **details))
    ranking = ranking_archive()
    with sealed(ranking, 'ranking.csv').open() as stream:
        peaks = {r['name']: float(r['search_peak_h']) for r in csv.DictReader(stream)}
    stars, shared, images, table = {}, {}, {}, []
    for name in names:
        if name == ELSEWHERE:
            continue
        check(name in peaks, f'{name} is not in that ranking')
        stars[name], shared[name], extra, rows = wfi09(curves, name, log)
        images.update(extra)
        table.extend(rows)
        stars[name]['unused_visits'] = unused_visits(
            int(name.split('-')[1]), peaks[name], curves, np.random.default_rng(SEED))
    if ELSEWHERE in names:
        stars[ELSEWHERE], extra = wfi03(curves, log)
        images.update(extra)
    for entry in stars.values():
        entry['verdict'] = verdict(entry)
    np.savez_compressed(OUT/'difference_images.npz', **images)
    if table:
        with (OUT/'light_curves.csv').open('w', newline='') as stream:
            writer = csv.DictWriter(stream, fieldnames=list(table[0]), lineterminator='\n')
            writer.writeheader()
            writer.writerows(table)
    report = dict(stars=stars, wfi09=shared, events=events, code=code_version(), code_sha256=file_sha256(Path(__file__)),
                  ranking_sha256=file_sha256(sealed(ranking, 'ranking.csv')),
                  settings=dict(settings['values'], changed=settings['changed'], references=REFERENCES, seed=SEED),
                  peak_mib=resource.getrusage(resource.RUSAGE_SELF).ru_maxrss/1024)
    (OUT/'pixel_checks.json').write_text(json.dumps(report, indent=1, allow_nan=False, default=float)+'\n')
    write_sha256sums(OUT)
    for name, entry in stars.items():
        print(name, '-', entry['verdict']['label'], '-', entry['verdict']['reason'], flush=True)
    print('peak MiB', round(report['peak_mib']), flush=True)


if __name__ == '__main__':
    main()
