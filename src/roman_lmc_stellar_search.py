"""Search archived WFI01–03 Roman photometry for pulsations, eclipses, and flares."""

import argparse
from collections import Counter
from contextlib import closing
import csv
from dataclasses import dataclass
from pathlib import Path
import sqlite3
from tempfile import TemporaryDirectory
from urllib.request import urlopen

from astropy import units as u
from astropy.coordinates import EarthLocation, SkyCoord
from astropy.table import Table
from astropy.time import Time
from astropy.timeseries import BoxLeastSquares, LombScargle
from astropy.utils import iers
import numpy as np
from photutils.psf import ImagePSF
from scipy.spatial import cKDTree

from catalog_match import OGLE, parse_catalog
from expanded_sample import write_json
from progress import progress_run
from real_photometry import resource_log
from roman_dense_cutouts import sha
from roman_lmc_17det_qualification import sky_vectors
from roman_lmc_17det_report import read_json
from roman_lmc_confirmation import archived, dataset_clock
from roman_lmc_discovery_pixels import inputs, load
from roman_lmc_discovery_search import blocks, persistence_proxy
from roman_lmc_followup_pixels import local_fit
from roman_lmc_microstamps import atomic_bytes
from roman_lmc_night_errors import scaled_mad
from roman_lmc_two_leads import pixel_scene
from validate_source import csv_output


OUT = Path('/output')
LEDGER = Path('/shared/progress.sqlite3')
EVIDENCE = Path('/evidence')
PREVIOUS = Path('/previous')
REPLAY = Path('/replay')
SWEEP = Path('/sweep')
METADATA = Path('/metadata')
DATA = Path('/data')
PATCH = 'wfi01-cadence'
MAX_PERIOD = 12.
MIN_PERIOD = .3
MAX_GAP = 5 / 60.
POINTING_MINUTES = (22.8, 25.2)
CATALOG_MATCH_ARCSEC = .5
OGLE_BINARY = 'OGLE-LMC-ECL-12603'


@dataclass
class Curves:
    field: str
    sources: np.ndarray
    sky: np.ndarray
    time: np.ndarray
    visits: np.ndarray
    flux: np.ndarray
    error: np.ndarray
    crowding: np.ndarray


def prepare_catalog(record):
    path = OUT / 'ogle_lmc_ecl.dat'
    url = OGLE + 'ecl/ecl.dat'
    if not path.exists():
        with urlopen(url, timeout=45) as response:
            payload = response.read(8_000_001)
        if len(payload) > 8_000_000 or not payload.startswith(b'OGLE-LMC-ECL-'):
            raise ValueError('Invalid OGLE eclipsing-system parameter file')
        atomic_bytes(path, payload)
    rows = parameters(path, 'ecl')
    if len(rows) < 30_000:
        raise ValueError('OGLE binary catalog appears incomplete')
    write_json(OUT / 'catalog_receipt.json', dict(url=url, sha256=sha(path), rows=len(rows)))
    record('stellar_catalog_verified', 'succeeded', url=url, rows=len(rows), sha256=sha(path))


def parameters(path, kind):
    fields = {'dsct': (36, 46), 'ecl': (34, 46)}
    start, end = fields[kind]
    rows = {}
    for line in path.read_text().splitlines():
        if line.startswith(f'OGLE-LMC-{kind.upper()}-') and line[start:end].strip() not in ('', '-'):
            rows[line.split()[0]] = 24 * float(line[start:end])
    return rows


def catalogs():
    ecl = OUT / 'ogle_lmc_ecl.dat'
    receipt = read_json(OUT / 'catalog_receipt.json')
    if sha(ecl) != receipt['sha256']:
        raise ValueError('Published eclipsing-binary periods changed after verification')
    dsct = EVIDENCE / 'catalogs/dsct_dsct.dat'
    inputs = {'dsct': dsct, 'ecl': ecl}
    result = []
    for key, path in inputs.items():
        identification = DATA / 'ogle-lmc' / f'{key}-ident.dat'
        names, coordinate = parse_catalog(identification.read_bytes())
        sky = np.column_stack([coordinate.ra.deg, coordinate.dec.deg])
        result.append((key, np.array(names), cKDTree(sky_vectors(sky)), parameters(path, key)))
    return result


def patch_curves(field=PATCH):
    metadata = read_json(archived(EVIDENCE / f'{field}_extraction.json'))
    checkpoint = PREVIOUS / f'{field}_pixels.npz'
    if sha(checkpoint) != metadata['checkpoint_sha256']:
        raise ValueError('Native WFI01 checkpoint does not match its archived checksum')
    with np.load(checkpoint) as data:
        choices = np.flatnonzero(data['eligible'])
        return Curves(field, choices, data['sky'][:, choices].T, data['time'], data['visit'],
                      data['flux'][:, choices], data['error'][:, choices], data['ratio'][choices])


def detector_curves(sca, clock):
    table = archived(REPLAY / sca / 'corrected_light_curves.csv', REPLAY / 'SHA256SUMS')
    freeze = read_json(archived(SWEEP / 'detectors' / sca / 'cohort_freeze.json', SWEEP / 'RUN_SHA256SUMS'))
    star_rows = freeze['targets']
    visits = freeze['visits']
    position = {r['source']: i for i, r in enumerate(star_rows)}
    visit_index = {v: i for i, v in enumerate(visits)}
    flux = np.full((len(visits), len(position)), np.nan)
    error = flux.copy()
    with table.open(newline='') as stream:
        for row in csv.DictReader(stream):
            if row['flux']:
                i, j = visit_index[row['visit']], position[int(row['source'])]
                flux[i, j], error[i, j] = float(row['flux']), float(row['error'])
    time = np.array([clock[v]['epoch'] for v in visits])
    return Curves(sca, np.array(list(position)), np.array([r['sky_deg'][0] for r in star_rows]),
                  (time - time[0]) / 3600, np.array(visits), flux, error,
                  np.array([r['crowding'] for r in star_rows]))


def relative(curves, index):
    flux, error = curves.flux[:, index], curves.error[:, index]
    used = np.flatnonzero(np.isfinite(flux) & np.isfinite(error) & (error > 0))
    if len(used) < 20:
        return None
    t, y, e = curves.time[used], flux[used].copy(), error[used].copy()
    for group in blocks(t, .5):
        level = np.median(y[group])
        if level <= 0:
            return None
        y[group], e[group] = y[group] / level - 1., e[group] / level
    adjacent = np.diff(t) <= MAX_GAP
    if adjacent.sum() < 12:
        return None
    noise = max(float(scaled_mad(np.diff(y)[adjacent])) / np.sqrt(2), .001)
    return t, y, np.maximum(e, noise), used


def weighted_shape(t, y, e, shape):
    """Fit one signal shape and marginalize an intercept per observing segment."""
    x, values = shape.copy(), y.copy()
    w = e**-2
    for group in blocks(t, .5):
        x[group] -= np.average(x[group], weights=w[group])
        values[group] -= np.average(values[group], weights=w[group])
    information = np.sum(x*x*w)
    if information <= 0:
        return None
    sigma = information**-.5
    amplitude = np.sum(x*values*w)/information
    return dict(amplitude=float(amplitude), sigma=float(sigma), z=float(amplitude/sigma))


def timed_split(t):
    # Alternating whole 30-minute intervals avoid pairing adjacent measurements
    # across the training and witness folds while retaining coverage of short periods.
    return (np.floor((t-t[0])/.5).astype(int) % 2) == 0


def sinusoid(t, y, e, period):
    if period is None:
        longest = max(blocks(t, .5), key=lambda g: np.ptp(t[g]))
        upper = min(MAX_PERIOD, np.ptp(t[longest]) / 2)
        if len(longest) < 16 or upper <= MIN_PERIOD:
            return None
        freq = np.arange(1/upper, 1/MIN_PERIOD, 1/(8*np.ptp(t[longest])))
        freq = freq[(freq < 60/POINTING_MINUTES[1]) | (freq > 60/POINTING_MINUTES[0])]
        grid = freq
    else:
        grid = np.array([1/period])
    split = timed_split(t)
    if min(split.sum(), (~split).sum()) < 12 or not len(grid):
        return None
    if period is None:
        model = LombScargle(t[split], y[split], e[split])
        power = model.power(grid)
        if not np.isfinite(power).any():
            return None
        frequency = float(grid[np.nanargmax(power)])
        period = 1/frequency
    phase = 2*np.pi*t/period
    x = np.column_stack((np.sin(phase), np.cos(phase)))
    left = np.flatnonzero(split)
    if np.ptp(t[left])/period < 1.5 or np.ptp(t[~split])/period < 1.:
        return None
    coefficients = LombScargle(t[split], y[split], e[split]).model_parameters(1/period)[1:]
    if not np.linalg.norm(coefficients):
        return None
    direction = coefficients / np.linalg.norm(coefficients)
    predicted = x @ direction
    train = weighted_shape(t[split], y[split], e[split], predicted[split])
    test = weighted_shape(t[~split], y[~split], e[~split], predicted[~split])
    if train is None or test is None:
        return None
    bins = len(np.unique(np.floor((t[~split]/period % 1)*8).astype(int)))
    return dict(period_hours=period, train=train, witness=test, witness_phase_bins=bins,
                phase_radians=float(np.arctan2(direction[1], direction[0])),
                coherent=bool(train['z'] >= 5. and test['z'] >= 4. and bins >= 6))


def eclipse(t, y, e, period):
    split = timed_split(t)
    if min(split.sum(), (~split).sum()) < 15 or (period is not None and np.ptp(t) < 1.5*period):
        return None
    # Interleaved half-hour intervals provide a separate check at the locked
    # period and epoch. The catalog ephemeris itself may drift over years.
    model = BoxLeastSquares(t[split], y[split], dy=e[split])
    if period is None:
        limit = min(MAX_PERIOD, np.ptp(t)/2)
        if limit <= 1.5:
            return None
        periods = np.linspace(1.5, limit, 220)
        durations = [.10, .18, .28]
    else:
        periods = [period]
        durations = np.array([.06, .10, .15, .20])*period
    fit = model.power(periods, durations, objective='snr')
    if not np.isfinite(fit.power).any():
        return None
    winner = np.nanargmax(fit.power)
    p, duration, epoch = (float(getattr(fit, field)[winner]) for field in ('period', 'duration', 'transit_time'))
    phase = (t-epoch+p/2) % p - p/2
    box = abs(phase) <= duration/2
    cycles = np.rint((t-epoch)/p).astype(int)
    hit = [np.unique(cycles[box & mask], return_counts=True)[1] for mask in (split, ~split)]
    train = weighted_shape(t[split], y[split], e[split], -box[split].astype(float))
    test = weighted_shape(t[~split], y[~split], e[~split], -box[~split].astype(float))
    if train is None or test is None:
        return None
    secondary = abs((t-epoch) % p-p/2) <= duration/2
    second = weighted_shape(t, y, e, -secondary.astype(float))
    simple = sinusoid(t, y, e, p / 2)
    two_lobed_explanation = simple['witness']['z'] if simple else 0.
    event_counts = [int(np.count_nonzero(counts >= 2)) for counts in hit]
    combined_events = int(np.count_nonzero(np.unique(cycles[box], return_counts=True)[1] >= 2))
    return dict(period_hours=p, duration_minutes=duration*60, epoch_hours=epoch, train=train, witness=test,
                sampled_cycles_by_fold=event_counts, combined_sampled_cycles=combined_events, secondary=second,
                half_period_sine_witness_z=two_lobed_explanation,
                coherent=bool(combined_events >= 2 and min(event_counts) >= 1 and train['z'] >= 5. and test['z'] >= 4.))


def flare_events(t, y, e, raw_index):
    events = []
    for group in blocks(t, MAX_GAP):
        if len(group) < 16:
            continue
        values, times, errors = y[group], t[group], e[group]
        for index in range(6, len(group)-9):
            if values[index] < max(values[index-1], values[index+1]):
                continue
            before = np.arange(index-6, index-1)
            baseline = np.median(values[before])
            if (values[index]-baseline)/errors[index] < 5.:
                continue
            for count in (3, 4, 5, 6):
                post = np.arange(index+count, index+count+4)
                outside = np.r_[before, post]
                level = np.median(values[outside])
                core = np.arange(index, index+count)
                signal = values[core]-level
                z = signal/errors[core]
                if z[0] < 5. or (z >= 2.5).sum() < 3 or z[1] <= 2.5:
                    continue
                if abs(np.median(values[post])-baseline) > 3*np.median(errors[outside]):
                    continue
                delta = times[core]-times[index]
                sample = np.r_[before, index-1, core, post]
                y_test = values[sample]-level
                inv = errors[sample]**-2
                best = None
                for decay in (2., 4., 7., 11., 16.):
                    shape = np.zeros(len(sample))
                    shape[6:6+len(core)] = np.exp(-60.*delta/decay)
                    amplitude = np.sum(y_test*shape*inv)/np.sum(shape**2*inv)
                    improvement = np.sum((y_test**2-(y_test-amplitude*shape)**2)*inv)
                    if best is None or improvement > best[0]:
                        best = (improvement, decay, amplitude)
                if best[2] > 0 and signal[-1] < signal[0] and best[0] >= 36.:
                    events.append(dict(score=float(np.sqrt(best[0])), flare_decay_minutes=best[1],
                                       amplitude_fraction=float(best[2]), peak_hours=float(times[index]),
                                       peak_index=int(raw_index[group[index]]), duration_samples=count,
                                       core_indices=raw_index[group[core]].tolist(),
                                       shoulder_indices=raw_index[group[outside]].tolist(),
                                       excursion_z=z.tolist()))
    if not events:
        return None
    return max(events, key=lambda r: r['score'])


def match_at(catalog, positions, index):
    for kind, names, tree, lookup in catalog:
        distances, indices = tree.query(positions[index], k=2)
        arcsec = np.degrees(2*np.arcsin(np.clip(distances/2, 0, 1))) * 3600
        name = str(names[indices[0]])
        if arcsec[0] <= CATALOG_MATCH_ARCSEC and name in lookup:
            yield kind, name, float(arcsec[0]), lookup[name]


def scan(curves, catalog, record):
    candidates, known, flares = [], [], []
    series = {}
    counts = Counter()
    positions = sky_vectors(curves.sky)
    negative = []
    for i, source in enumerate(curves.sources):
        normalized = relative(curves, i)
        if normalized is None:
            continue
        t, y, e, indices = normalized
        source = int(source)
        counts['usable'] += 1
        identity = dict(field=curves.field, source=source, sky_deg=curves.sky[i].tolist(),
                        crowding=float(curves.crowding[i]), measured_visits=len(t))
        series[source] = normalized
        flare = flare_events(t, y, e, indices)
        if flare is not None:
            flares.append(dict(identity, **flare, peak_visit=str(curves.visits[flare['peak_index']])))
        reverse = flare_events(t, -y, e, indices)
        if reverse is not None:
            negative.append(dict(identity, **reverse))
        for kind, name, separation, period in match_at(catalog, positions, i):
            family = 'pulsator' if kind == 'dsct' else 'eclipsing_binary'
            fitted = (sinusoid if kind == 'dsct' else eclipse)(t, y, e, period)
            known.append(dict(identity, family=family, catalog_id=name, distance_arcsec=separation,
                              published_period_hours=period, fit=fitted))
        variability = float(np.mean(np.minimum((y/e)**2, 100)))
        candidates.append((variability, identity, i))
    blind = []
    for _, identity, i in sorted(candidates, key=lambda item: -item[0])[:40]:
        t, y, e, _ = series[identity['source']]
        associations = list(match_at(catalog, positions, i))
        for family, model in (('pulsator', sinusoid), ('eclipsing_binary', eclipse)):
            fitted = model(t, y, e, None)
            if fitted is not None and fitted['coherent']:
                blind.append(dict(identity, family=family, fit=fitted, short_catalog_matches=associations))
    record('stellar_candidate_screen', 'succeeded', field=curves.field, usable=counts['usable'],
           catalog_associations=len(known), coherent_periodic_leads=len(blind), positive_excursions=len(flares),
           inverted_excursions=len(negative))
    return known, blind, flares, negative, counts['usable']


class NativePatch:
    """Remeasure screened WFI01 leads with cached native pixels and both scene PSFs."""

    def __init__(self, curves):
        self.field = curves.field
        _, self.rows, self.paths, self.patch = inputs(DATA, METADATA, self.field)
        if [r['visit'] for r in self.rows] != list(curves.visits):
            raise ValueError('WFI01 native visits differ from the photometry checkpoint')
        with np.load(PREVIOUS / f'{self.field}_pixels.npz') as data:
            self.xy, self.sky, self.brightness, self.centers, self.flags, self.comparisons, self.factor = (
                data[k] for k in ('xy', 'sky', 'brightness', 'centers', 'flags', 'comparison_flags', 'factor'))
            self.persistence = {k: data[k] for k in ('time', 'saturated')}
            self.persistence.update(centers=self.centers, brightness=self.brightness)
            self.model = ImagePSF(data['fitted'], oversampling=4)
            self.witness = ImagePSF(data['truth'], oversampling=4)
        self.tree = cKDTree(self.xy)

    def source(self, source):
        neighbors = [j for j in self.tree.query_ball_point(self.xy[source], 8.)
                     if j != source and self.brightness[j] >= .025*self.brightness[source]]
        return [source, *sorted(neighbors, key=lambda j: -self.brightness[j])[:5]]

    def measure(self, sources, index):
        source = sources[0]
        path, row = self.paths[index], self.rows[index]
        if sha(path) != row['cutout_sha256']:
            raise ValueError('Native WFI01 input differs from its manifest')
        frame, wcs, origin = load(path, row, self.patch)
        predicted = np.asarray(wcs.invert(*self.sky[:, sources], with_bounding_box=False)).T - origin
        factor = self.factor[index]
        if not np.isfinite(predicted).all() or not np.isfinite(factor) or factor <= 0:
            return None
        predicted += self.centers[index, source] - origin - predicted[0]
        if not np.isfinite(predicted).all():
            return None
        scene = pixel_scene(frame, predicted, self.model, self.witness)
        if scene is None:
            return None
        shifted = local_fit(frame, predicted, self.model)
        rates, _, _, chi2 = scene
        return dict(visit=row['visit'], index=int(index), flux=(rates[0]/factor).tolist(),
                    error=(rates[1]/factor).tolist(), source_dq=int(self.flags[index, source]),
                    comparison_positive=float(self.comparisons[index, 1]),
                    shift_px=None if shifted is None else shifted[0].tolist(), reduced_chi2=chi2)


def native_wfi01_flares(flares, patch, record):
    selected = sorted(flares, key=lambda row: -row['score'])[:12]
    catalog = Table.read(EVIDENCE / 'catalogs' / f'{patch.field}_gaia_dr3_sources_0.ecsv', format='ascii.ecsv')
    sky = np.column_stack((catalog['RA_ICRS'], catalog['DE_ICRS']))
    motion = np.column_stack([np.ma.filled(np.ma.array(catalog[key]), 0.) for key in ('pmRA', 'pmDE')])
    motion[~np.isfinite(motion)] = 0.
    motion[:, 0] /= np.cos(np.deg2rad(sky[:, 1]))
    sky = sky + 10.9*motion/3.6e6
    gaia = cKDTree(sky_vectors(sky))
    evidence = []
    for candidate in selected:
        source = candidate['source']
        sources = patch.source(source)
        core, shoulders = candidate['core_indices'], candidate['shoulder_indices']
        minimum_events = 2 if candidate.get('two_visit_screen') else 3
        entries = []
        for index in sorted(core + shoulders):
            entry = patch.measure(sources, index)
            if entry is not None:
                entries.append(dict(entry, event=index in core))
        event = [r for r in entries if r['event']]
        baseline = [r for r in entries if not r['event']]
        separation, nearest = gaia.query(sky_vectors([candidate['sky_deg']])[0])
        arcsec = float(np.degrees(2*np.arcsin(np.clip(separation/2, 0, 1)))*3600)
        persistence = persistence_proxy(patch.persistence, source, core)
        summary = dict(candidate, native_event_visits=len(event), native_baseline_visits=len(baseline),
                       persistence=persistence, nearest_cached_gaia=dict(
                           source_id=str(catalog['Source'][nearest]), arcsec=arcsec))
        if len(event) >= minimum_events and len(baseline) >= 5:
            base, bright = [np.asarray([r['flux'] for r in group]) for group in (baseline, event)]
            reference = np.nanmedian(base[:, 0])
            if reference > 0:
                depth = (bright[:, 0]-reference)/reference
                errors = np.asarray([r['error'][0] for r in event])/reference
                empirical = scaled_mad(base[:, 0]/reference)
                z = depth / np.maximum(errors, empirical)
                neighbor_delta = 0.
                if base.shape[1] > 1:
                    changes = np.nanmedian(bright[:, 1:], axis=0) - np.nanmedian(base[:, 1:], axis=0)
                    neighbor_delta = float(np.nanmax(abs(changes), initial=0.) / reference)
                shifts = [[r['shift_px'] for r in group if r['shift_px'] is not None] for group in (event, baseline)]
                offset = float(np.linalg.norm(np.median(shifts[0], axis=0)-np.median(shifts[1], axis=0))) if min(map(len, shifts)) >= minimum_events else None
                floor = 5. if minimum_events == 2 else 2.5
                summary.update(native_event_delta=depth.tolist(), native_event_z=z.tolist(),
                               max_neighbor_delta_fraction=neighbor_delta, centroid_offset_px=offset,
                               native_support=bool((z >= floor).sum() >= minimum_events and max(z) >= 5. and
                                   abs(max(depth)) > 3*neighbor_delta and offset is not None and offset < .45 and
                                   max(r['comparison_positive'] for r in event) < .2 and
                                   not persistence['bright_footprint_overlaps'] and
                                   all(r['source_dq'] == 0 for r in event)))
        # Preserve undefined component measurements as JSON null.
        for entry in entries:
            for field in ('flux', 'error'):
                entry[field] = [value if np.isfinite(value) else None for value in entry[field]]
        name = f'flare_native_{source}' if patch.field == PATCH else f'flare_native_{patch.field}_{source}'
        if minimum_events == 2:
            name += '_two_visit'
        write_json(OUT / f'{name}.json', dict(summary=summary, measurements=entries))
        evidence.append(summary)
        record('flare_native_review', 'succeeded', source=source, native_visits=len(event),
               support=summary.get('native_support', False))
    return evidence


def native_period_pairs(curves, patch, candidates, record):
    selected = {}
    for family in ('pulsator', 'eclipsing_binary'):
        roster = [r for r in candidates if r['field'] == PATCH and r['family'] == family and
                  r['fit'] is not None and r['fit']['coherent']]
        for row in sorted(roster, key=lambda r: ('catalog_id' not in r, -r['fit']['witness']['z']))[:6]:
            selected.setdefault((row['source'], family), row)
    lookup = {int(source): i for i, source in enumerate(curves.sources)}
    result = []
    for (source, family), candidate in selected.items():
        fitted = candidate['fit']
        t, _, _, indices = relative(curves, lookup[source])
        p = fitted['period_hours']
        witness = ~timed_split(t)
        if family == 'pulsator':
            phase = np.sin(2*np.pi*t/p+fitted['phase_radians'])
            bright, dim = phase > .70, phase < -.70
        else:
            phase = abs((t-fitted['epoch_hours']+p/2) % p-p/2)
            bright, dim = phase > max(.16*p, fitted['duration_minutes']/60), phase < fitted['duration_minutes']/120
        hi, lo = np.flatnonzero(witness & bright), np.flatnonzero(witness & dim)
        offsets = patch.centers[indices, source]
        finite = np.isfinite(offsets).all(axis=1)
        pairs = []
        for low in lo[finite[lo]]:
            for high in hi[finite[hi]]:
                dt = abs(t[low]-t[high])
                if dt > min(.65*p, 1.5):
                    continue
                diff = offsets[low]-offsets[high]
                match = float(np.linalg.norm(diff-np.rint(diff)))
                if match <= .30:
                    pairs.append((match, dt, int(low), int(high)))
        used, measurements = set(), []
        sources = patch.source(source)
        for distance, _, low, high in sorted(pairs):
            if low in used or high in used:
                continue
            used.update((low, high))
            a, b = (patch.measure(sources, indices[j]) for j in (low, high))
            if a is None or b is None or a['source_dq'] or b['source_dq']:
                continue
            scale = (a['flux'][0]+b['flux'][0])/2
            if scale <= 0:
                continue
            delta = (b['flux'][0]-a['flux'][0])/scale
            neighbor = np.array(b['flux'][1:])-np.array(a['flux'][1:])
            measurements.append(dict(dim_visit=a['visit'], bright_visit=b['visit'],
                                     native_fractional_contrast=delta, phase_match_px=distance,
                                     native_formal_sigma=float(np.hypot(a['error'][0], b['error'][0])/scale),
                                     neighbor_fractional_contrast=np.where(np.isfinite(neighbor), neighbor/scale, 0.).tolist()))
            if len(measurements) >= 10:
                break
        contrasts = np.array([row['native_fractional_contrast'] for row in measurements])
        summary = dict(candidate, native_pairs=measurements, positive_native_pairs=int((contrasts > 0).sum()),
                       median_native_contrast=float(np.median(contrasts)) if len(contrasts) else None)
        result.append(summary)
        record('periodic_native_witness', 'succeeded', source=source, family=family, pairs=len(measurements),
               positive_pairs=summary['positive_native_pairs'])
    return result


def binary_catalog(record):
    path = OUT / f'{OGLE_BINARY}_I.dat'
    url = OGLE + f'ecl/phot/I/{OGLE_BINARY}.dat'
    if not path.exists():
        with urlopen(url, timeout=45) as response:
            payload = response.read(2_000_001)
        if len(payload) > 2_000_000:
            raise ValueError('OGLE photometry exceeds the single-target size limit')
        atomic_bytes(path, payload)
    data = np.loadtxt(path)
    if data.ndim != 2 or data.shape[1] != 3 or len(data) < 50:
        raise ValueError('No usable OGLE time-series validation measurement')
    write_json(OUT / 'binary_photometry_receipt.json', dict(url=url, sha256=sha(path), measurements=len(data)))
    record('ogle_binary_photometry_verified', 'succeeded', source=OGLE_BINARY, measurements=len(data),
           sha256=sha(path))


def confirmed_optical_binary(binary, record):
    path = OUT / f'{OGLE_BINARY}_I.dat'
    receipt = read_json(OUT / 'binary_photometry_receipt.json')
    if sha(path) != receipt['sha256']:
        raise ValueError('The OGLE time series changed after verification')
    rows = (OUT / 'ogle_lmc_ecl.dat').read_text().splitlines()
    line = next(line for line in rows if line.startswith(OGLE_BINARY + ' '))
    period, epoch = float(line[34:46]), float(line[48:60])
    data = np.loadtxt(path)
    heliocentric = data[:, 0] + (2_450_000 if np.median(data[:, 0]) < 2_000_000 else 0)
    phase = ((heliocentric-epoch)/period+.5) % 1. - .5
    tmag = data[:, 1]
    # Infer the primary half-width at half-depth from the published light curve,
    # keeping the OGLE period and epoch fixed.
    off = (abs(phase) > .15) & (abs(phase) < .35)
    level = float(np.median(tmag[off]))
    width_grid = np.arange(.005, .081, .005)
    primary = (abs(phase) < .015)
    peak = float(np.median(tmag[primary]))
    primary_depth = peak-level
    eligible = [w for w in width_grid if (abs(phase) < w).sum() >= 6 and
                np.median(tmag[abs(phase) < w])-level >= primary_depth*.5]
    width = float(max(eligible)) if eligible else .015
    # Find the secondary in an eccentric orbit with phase bins separated from
    # the known primary, using robust medians to reject isolated outliers.
    center_grid = np.r_[np.arange(-.49, -.105, .01), np.arange(.11, .50, .01)]
    secondary_options = [(float(np.median(tmag[abs(((phase-center+.5) % 1)-.5) < .028])), float(center))
                         for center in center_grid
                         if (abs(((phase-center+.5) % 1)-.5) < .028).sum() >= 6]
    sec_peak, sec_phase = max(secondary_options)
    vector = SkyCoord(*binary['sky_deg'], unit='deg')
    clock = dataset_clock(METADATA)
    curves = detector_curves('WFI03', clock)
    index = np.flatnonzero(curves.sources == binary['source'])[0]
    _, relative_flux, error, good = relative(curves, index)
    seconds = np.array([clock[v]['epoch'] for v in curves.visits[good]])+33.2
    iers.conf.auto_download = False
    time = Time(seconds, format='unix', scale='utc', location=EarthLocation.from_geocentric(0., 0., 0., u.m))
    hjd = time.jd + time.light_travel_time(vector, kind='heliocentric').to_value(u.day)
    phase_roman = ((hjd-epoch)/period+.5) % 1. - .5
    in_primary = abs(phase_roman) < width
    in_secondary = abs((phase_roman-sec_phase+.5) % 1. - .5) < .028
    result = dict(
        catalog_id=OGLE_BINARY, roman_source=binary['source'], separation_arcsec=binary['distance_arcsec'],
        period_days=period, epoch_hjd=epoch, ogle_points=len(data), primary_i_depth_mag=primary_depth,
        primary_half_width_cycles=width, secondary_i_depth_mag=sec_peak-level, secondary_phase=sec_phase,
        roman_visits=len(good), roman_phase_range=[float(phase_roman.min()), float(phase_roman.max())],
        roman_primary_visits=int(in_primary.sum()), roman_secondary_visits=int(in_secondary.sum()),
    )
    csv_output(OUT / 'binary_12603_roman_phases.csv',
               (dict(visit=str(v), phase=p, flux=f, e=e, primary=a, secondary=b)
                for v, p, f, e, a, b in zip(curves.visits[good], phase_roman, relative_flux, error,
                                            in_primary, in_secondary, strict=True)),
               fields=('visit', 'phase', 'flux', 'e', 'primary', 'secondary'))
    record('binary_ogle_phase_check', 'succeeded', **result)
    return result


def pulsator_separate_epochs(candidate):
    curves = patch_curves()
    index = int(np.flatnonzero(curves.sources == candidate['source'])[0])
    t, y, e, indices = relative(curves, index)
    period = candidate['fit']['period_hours']
    centers = 1/period
    results = []
    for group in blocks(t, 6.):
        span = np.ptp(t[group])
        if len(group) < 30 or span < 2*period:
            continue
        local = LombScargle(t[group], y[group], e[group])
        frequencies = np.linspace(centers-.1, centers+.1, 501)
        best = float(frequencies[np.nanargmax(local.power(frequencies))])
        prediction = local.model(t[group], best)
        shape = prediction-np.mean(prediction)
        check = weighted_shape(t[group], y[group], e[group], shape/np.max(np.abs(shape)))
        results.append(dict(period_hours=1/best, fixed_period_hours=period, visits=len(group), span_hours=float(span),
                            first_visit=str(curves.visits[indices[group[0]]]), amplitude=check,
                            rayleigh_width_frequency=float(1/span)))
    return results


def archived_flare_expansion(record):
    fields = ('wfi09-development', 'wfi09-holdout', 'wfi09-fresh')
    result, all_candidates = {}, []
    for field in fields:
        curves = patch_curves(field)
        positive, negative = [], []
        evaluated = 0
        for i, source in enumerate(curves.sources):
            normalized = relative(curves, i)
            if normalized is None:
                continue
            t, y, e, indices = normalized
            evaluated += 1
            for polarity, results in ((1., positive), (-1., negative)):
                candidate = flare_events(t, polarity*y, e, indices)
                if candidate is not None:
                    results.append(dict(candidate, field=field, source=int(source), sky_deg=curves.sky[i].tolist(),
                                        crowding=float(curves.crowding[i]), measured_visits=len(t),
                                        peak_visit=str(curves.visits[candidate['peak_index']])))
        all_candidates.extend(positive)
        result[field] = dict(evaluated=evaluated, positive=positive, inverted=negative)
        record('flare_additional_cached_field', 'succeeded', field=field, evaluated=evaluated,
               positive=len(positive), inverted=len(negative))
    counts = Counter(row['peak_visit'] for row in all_candidates)
    for field in fields:
        curves = patch_curves(field)
        positives = result[field]['positive']
        best = sorted(positives, key=lambda r: -r['score'])[:12]
        result[field]['native_review'] = native_wfi01_flares(best, NativePatch(curves), record) if best else []
        for row in result[field]['native_review']:
            row['coincident_excursion_count'] = counts[row['peak_visit']]
        export_curves([curves], best)
    return result


def followup(record):
    initial = read_json(OUT / 'stellar_search_report.json')
    binary = next(row for row in initial['catalog_associations'] if row['catalog_id'] == OGLE_BINARY)
    pulse = next(row for row in initial['blind_periodic'] if row['field'] == PATCH and row['source'] == 820)
    eb = confirmed_optical_binary(binary, record)
    period = pulsator_separate_epochs(pulse)
    record('pulsator_separate_epoch_check', 'succeeded', source=820, groups=period)
    flares = archived_flare_expansion(record)
    write_json(OUT / 'stellar_followup_report.json', dict(binary=eb, pulsator_separate_epochs=period,
                                                         archived_flare_expansion=flares, code_sha256=sha(Path(__file__))))


def two_visit_flare(t, y, e, indices):
    """Check shorter events with stricter per-visit amplitude requirements."""
    peaks = []
    for group in blocks(t, MAX_GAP):
        if len(group) < 13:
            continue
        left = np.arange(5, len(group)-6)
        before = group[left[:, None]+np.arange(-5, -1)]
        after = group[left[:, None]+np.arange(2, 7)]
        center = group[left]
        shoulder = np.column_stack((before, after))
        baseline = np.median(y[shoulder], axis=1)
        first, second = (y[center]-baseline)/e[center], (y[center+1]-baseline)/e[center+1]
        balanced = abs(np.median(y[before], axis=1)-np.median(y[after], axis=1)) <= 2.*np.median(e[shoulder], axis=1)
        choose = np.flatnonzero(balanced & (first >= 8.) & (second >= 5.) &
                                (y[center] > y[center+1]) & (y[center-1] < baseline+2.*e[center-1]))
        for j in choose:
            a = int(center[j])
            peaks.append(dict(two_visit_screen=True, score=float(np.hypot(first[j], second[j])),
                              amplitude_fraction=float(y[a]-baseline[j]), peak_hours=float(t[a]),
                              peak_index=int(indices[a]), core_indices=indices[[a, a+1]].tolist(),
                              shoulder_indices=indices[shoulder[j]].tolist(), duration_samples=2,
                              excursion_z=[float(first[j]), float(second[j])]))
    return max(peaks, key=lambda row: row['score']) if peaks else None


def published_binary_search(curves, clock, geometry, lookup):
    matches = []
    _, names, tree, periods = geometry
    d, candidates = tree.query(sky_vectors(curves.sky))
    distances = np.degrees(2*np.arcsin(np.clip(d/2, 0, 1)))*3600
    for index in np.flatnonzero(distances <= CATALOG_MATCH_ARCSEC):
        name = str(names[candidates[index]])
        if name not in periods or name not in lookup:
            continue
        normalized = relative(curves, index)
        if normalized is None:
            continue
        t, y, e, valid = normalized
        orbit = periods[name]/24
        epoch = lookup[name]
        seconds = np.array([clock[v]['epoch'] for v in curves.visits[valid]])+33.2
        iers.conf.auto_download = False
        time = Time(seconds, format='unix', scale='utc', location=EarthLocation.from_geocentric(0., 0., 0., u.m))
        sky = SkyCoord(*curves.sky[index], unit='deg')
        hjd = time.jd+time.light_travel_time(sky, kind='heliocentric').to_value(u.day)
        phase = ((hjd-epoch)/orbit+.5) % 1.-.5
        row = dict(field=curves.field, source=int(curves.sources[index]), catalog_id=name, orbit_days=orbit,
                   sky_deg=curves.sky[index].tolist(), separation_arcsec=float(distances[index]), measured=len(valid))
        for key, center in (('primary', 0.), ('secondary_half_phase', .5)):
            phase_diff = abs((phase-center+.5) % 1.-.5)
            in_eclipse = phase_diff <= .035
            keep = in_eclipse | (phase_diff >= .09)
            fit = weighted_shape(t[keep], y[keep], e[keep], -in_eclipse[keep].astype(float)) if in_eclipse.sum() else None
            row[key] = dict(in_window=int(in_eclipse.sum()), fit=fit, phase_window_half_width=.035,
                            strong=bool(in_eclipse.sum() >= 3 and fit is not None and fit['z'] >= 5.))
        matches.append(row)
    return matches


def archived_events(record):
    fields = (PATCH, 'wfi09-development', 'wfi09-holdout', 'wfi09-fresh')
    references = catalogs()
    geometry = next(x for x in references if x[0] == 'ecl')
    epoch = {line.split()[0]:float(line[48:60]) for line in (OUT/'ogle_lmc_ecl.dat').read_text().splitlines()
             if line.startswith('OGLE-LMC-ECL-') and line[48:60].strip() not in ('', '-')}
    clock = dataset_clock(METADATA)
    report = {}
    for field in fields:
        curves = patch_curves(field)
        binary = published_binary_search(curves, clock, geometry, epoch)
        event, reverse = [], []
        examined = 0
        for i, source in enumerate(curves.sources):
            # Avoid blended two-visit bumps in the shorter-flare search.
            if curves.crowding[i] > 1.:
                continue
            data = relative(curves, i)
            if data is None:
                continue
            t, y, e, valid = data
            examined += 1
            for sign, hits in ((1., event), (-1., reverse)):
                result = two_visit_flare(t, sign*y, e, valid)
                if result:
                    hits.append(dict(result, field=field, source=int(source), sky_deg=curves.sky[i].tolist(),
                                     crowding=float(curves.crowding[i]), measured_visits=len(t),
                                     peak_visit=str(curves.visits[result['peak_index']])))
        native = native_wfi01_flares(event, NativePatch(curves), record) if event else []
        report[field] = dict(binary_catalog_associations=binary, two_visit_flare=native, searched=examined,
                             two_visit_inverted_excursions=reverse)
        export_curves([curves], binary+event)
        record('archived_binary_and_short_flare_check', 'succeeded', field=field, binary_matches=len(binary),
               positive=len(event), inverse=len(reverse), screened=examined)
    write_json(OUT/'stellar_archived_events_report.json', dict(fields=report, code_sha256=sha(Path(__file__))))


def export_curves(fields, candidates):
    keys = {(row['field'], row['source']) for row in candidates}
    for curves in fields:
        for i, source in enumerate(curves.sources):
            if (curves.field, int(source)) not in keys:
                continue
            t, y, e, indices = relative(curves, i)
            rows = (dict(visit=str(curves.visits[j]), time_hours=a, relative_flux=b, error=c)
                    for j, a, b, c in zip(indices, t, y, e, strict=True))
            csv_output(OUT / f'lc_{curves.field}_{source}.csv', rows,
                       fields=('visit', 'time_hours', 'relative_flux', 'error'))


def search(record):
    clock = dataset_clock(METADATA)
    fields = [patch_curves(), *(detector_curves(sca, clock) for sca in ('WFI01', 'WFI02', 'WFI03'))]
    references = catalogs()
    known, blind, flares, negative = [], [], [], []
    usage = {}
    for curves in fields:
        k, b, f, n, count = scan(curves, references, record)
        known.extend(k)
        blind.extend(b)
        flares.extend(f)
        negative.extend(n)
        usage[curves.field] = count
    patch = NativePatch(fields[0])
    flare_review = native_wfi01_flares([f for f in flares if f['field'] == PATCH], patch, record)
    periodic_review = native_period_pairs(fields[0], patch, known + blind, record)
    for sequence in (flares, negative):
        sequence.sort(key=lambda row: -row['score'])
    export_curves(fields, known + blind + flares[:25])
    report = dict(fields=usage, catalog_associations=known, blind_periodic=blind,
                  flare_excursions=flares, inverted_excursions=negative, native_flare_review=flare_review,
                  native_periodic_review=periodic_review,
                  code_sha256=sha(Path(__file__)))
    write_json(OUT / 'stellar_search_report.json', report)
    record('stellar_search_report_written', 'succeeded', fields=usage, catalog_associations=len(known),
           blind_periodic=len(blind), flare_excursions=len(flares), native_flares=len(flare_review),
           sha256=sha(OUT / 'stellar_search_report.json'))


def seal():
    with TemporaryDirectory(dir=OUT) as directory:
        temp = Path(directory)
        with closing(sqlite3.connect(LEDGER)) as db, closing(sqlite3.connect(temp / 'progress.sqlite3')) as snapshot:
            db.backup(snapshot)
            if snapshot.execute('PRAGMA integrity_check').fetchall() != [('ok',)]:
                raise ValueError('Stellar search ledger failed integrity check')
        (temp / 'progress.sqlite3').replace(OUT / 'progress.sqlite3')
        paths = sorted(p for p in OUT.iterdir() if p.is_file() and p.name != 'SHA256SUMS')
        manifest = temp / 'SHA256SUMS'
        manifest.write_text(''.join(f'{sha(p)}  {p.name}\n' for p in paths))
        manifest.replace(OUT / 'SHA256SUMS')


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    stages = dict(catalog=prepare_catalog, search=search,
                  **{'followup-catalog': binary_catalog, 'followup': followup, 'archived-events': archived_events})
    parser.add_argument('stage', choices=stages)
    stage = parser.parse_args().stage
    with progress_run(LEDGER, f'roman_lmc_stellar_{stage}') as record, \
            resource_log(OUT / f'{stage}_resources.csv', working_set_guard=True) as resources:
        stages[stage](record)
        record('resource_monitor', 'succeeded', **resources)
    if stage in ('search', 'followup', 'archived-events'):
        seal()


if __name__ == '__main__':
    main()
