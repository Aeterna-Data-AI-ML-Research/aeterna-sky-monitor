"""Light curves from the official per-exposure source catalogs of any Roman program.

Reads the catalogs of one or more frozen exposure lists, matches sources between
exposures, and puts all exposures on one brightness scale using ordinary stars.
No image is opened here, so nothing in this module can show where in the pixels
a change came from.
"""
import hashlib
import json
from dataclasses import dataclass, replace
from pathlib import Path

import numpy as np
import pyarrow.parquet as pq
from scipy.spatial import cKDTree

AB_ZERO = 31.4                # AB magnitude of 1 nJy
DETECTOR_HALF = 2044.         # pixels
OFFSET_RADIUS = .15           # arcsec, for the small pointing offset between catalogs
MIN_OFFSET_MATCHES = 20
MERGE_RADIUS = .15            # arcsec: closer entries that no exposure shows together are one source
FAINT_MARGIN = .75            # magnitudes read beyond the limit, so noise does not decide who is matched
MIN_CALIBRATORS = 30
GAIN = .01                    # a correction must lower held-out scatter by at least this fraction


@dataclass
class Series:
    """Matched measurements. Matrices are sources x exposures, with NaN or False where nothing was measured."""
    flux: np.ndarray
    error: np.ndarray
    check: np.ndarray
    check_error: np.ndarray
    good: np.ndarray
    x: np.ndarray
    y: np.ndarray
    ra: np.ndarray
    dec: np.ndarray
    extended: np.ndarray
    nearest: np.ndarray
    time: np.ndarray          # mid-exposure, days
    filters: np.ndarray
    names: list
    rejected: dict

    def take(self, sources=slice(None), exposures=slice(None)):
        """A copy with only some sources or exposures."""
        matrices = {name: getattr(self, name)[sources][:, exposures]
                    for name in ('flux', 'error', 'check', 'check_error', 'good', 'x', 'y')}
        columns = {name: getattr(self, name)[sources] for name in ('ra', 'dec', 'extended', 'nearest')}
        return replace(self, **matrices, **columns, time=self.time[exposures], filters=self.filters[exposures],
                       names=np.array(self.names)[exposures].tolist())


def magnitude(flux):
    with np.errstate(divide='ignore', invalid='ignore'):
        return AB_ZERO-2.5*np.log10(np.where(flux > 0, flux, np.nan))


def sha256_file(path):
    digest = hashlib.sha256()
    with Path(path).open('rb') as stream:
        for block in iter(lambda: stream.read(1 << 20), b''):
            digest.update(block)
    return digest.hexdigest()


def verified_exposures(dataset_path, folder, partial=False):
    """Exposures of a frozen list, each catalog checked against its recorded checksum.

    A missing catalog is an error unless `partial` is set, because a search of half a list
    must not be mistaken for a search that found nothing.
    """
    dataset = json.loads(Path(dataset_path).read_text())
    body = json.dumps(dataset['exposures'], sort_keys=True, separators=(',', ':')).encode()
    if dataset.get('schema') != 'roman-dataset-1' or hashlib.sha256(body).hexdigest() != dataset['exposures_sha256']:
        raise ValueError(f'{dataset_path} is not an intact frozen exposure list')
    manifest = json.loads((Path(folder)/'manifest.json').read_text())
    if manifest['exposures_sha256'] != dataset['exposures_sha256']:
        raise ValueError(f'{folder} was downloaded for a different exposure list')
    names = [row['obs_id'] for row in dataset['exposures']]
    if len(set(names)) != len(names):
        raise ValueError(f'{dataset_path} repeats an exposure')
    ready = []
    for row in dataset['exposures']:
        product = row['obs_id']+'_cat.parquet'
        entry = manifest['files'].get(product)
        if entry is None:
            continue
        path = Path(folder)/product
        if sha256_file(path) != entry['sha256']:
            raise ValueError(f'{product} does not match its recorded checksum')
        ready.append(dict(row, path=path, filter=dataset['filter'], detector=dataset['detector']))
    missing = len(dataset['exposures'])-len(ready)
    if missing and not partial or not ready:
        raise ValueError(f"{missing} of {len(dataset['exposures'])} catalogs of {dataset['name']} are missing. Finish the download first")
    return dataset, ready


def flag_mask(names):
    from roman_datamodels.dqflags import pixel
    mask = 0
    for name in names:
        mask |= int(pixel[name])
    return mask


def read_catalog(path, rules):
    primary, check = rules['brightness']['primary'], rules['brightness']['check']
    columns = ['ra_psf', 'dec_psf', 'x_psf', 'y_psf', primary, primary+'_err', check, check+'_err',
               'image_flags', 'psf_flags', 'is_extended', 'nn_distance']
    table = pq.read_table(path, columns=columns)
    data = {name: table[name].to_numpy(zero_copy_only=False) for name in columns}
    limit = 10**(.4*(AB_ZERO-rules['magnitude_range'][1]-FAINT_MARGIN))
    keep = np.ones(len(data[primary]), bool)
    for name in ('ra_psf', 'dec_psf', 'x_psf', 'y_psf', primary, primary+'_err'):
        keep &= np.isfinite(data[name])
    keep &= (data[primary] > limit) & (data[primary+'_err'] > 0)
    data = {name: values[keep] for name, values in data.items()}
    psf_bits = 0
    for bit in rules['reject_psf_flags']:
        psf_bits |= bit
    flagged = (data['image_flags'].astype(np.int64) & flag_mask(rules['reject_image_flags'])) != 0
    poor = (data['psf_flags'].astype(np.int64) & psf_bits) != 0
    return dict(ra=data['ra_psf'].astype(float), dec=data['dec_psf'].astype(float),
                x=data['x_psf'].astype(np.float32), y=data['y_psf'].astype(np.float32),
                flux=data[primary].astype(np.float32), error=data[primary+'_err'].astype(np.float32),
                check=data[check].astype(np.float32), check_error=data[check+'_err'].astype(np.float32),
                good=~(flagged | poor), flagged=flagged, poor=poor,
                extended=data['is_extended'].astype(bool), nearest=data['nn_distance'].astype(np.float32))


def project(ra, dec, centre):
    """Tangent-plane offsets in arcsec."""
    a, d = np.radians(np.asarray(ra)-centre[0]), np.radians(dec)
    d0 = np.radians(centre[1])
    depth = np.sin(d0)*np.sin(d)+np.cos(d0)*np.cos(d)*np.cos(a)
    return np.degrees(np.c_[np.cos(d)*np.sin(a), np.cos(d0)*np.sin(d)-np.sin(d0)*np.cos(d)*np.cos(a)]/depth[:, None])*3600


def nearest_pairs(points, tree, radius):
    """Row index in the tree for each point, each used at most once, or -1."""
    distance, index = tree.query(points, distance_upper_bound=radius)
    found = np.full(len(points), -1)
    order = np.argsort(distance, kind='stable')
    order = order[np.isfinite(distance[order])]
    _, first = np.unique(index[order], return_index=True)
    found[order[first]] = index[order[first]]
    return found


def pointing_offset(points, tree, anchor):
    distance, index = tree.query(points, distance_upper_bound=OFFSET_RADIUS)
    near = np.isfinite(distance)
    if near.sum() < MIN_OFFSET_MATCHES:
        return np.zeros(2)
    return np.median(points[near]-anchor[index[near]], axis=0)


def merge(anchor, total, count, present):
    """Join entries that are one source: close together, yet never both seen in the same exposure.

    A faint source scatters by more than the match radius, so its outlying detections first
    become entries of their own.
    """
    pairs = cKDTree(anchor).query_pairs(MERGE_RADIUS, output_type='ndarray')
    if not len(pairs):
        return total, count
    order = np.lexsort((np.hypot(*(anchor[pairs[:, 0]]-anchor[pairs[:, 1]]).T), -count[pairs].max(1)))
    total, count, present, alive = total.copy(), count.copy(), present.copy(), np.ones(len(anchor), bool)
    for a, b in pairs[order]:
        if count[b] > count[a]:
            a, b = b, a
        if alive[a] and alive[b] and not (present[a] & present[b]).any():
            total[a] += total[b]
            count[a] += count[b]
            present[a] |= present[b]
            alive[b] = False
    return total[alive], count[alive]


def match(catalogs, radius):
    """Source list and, for each catalog, the source number of every row (-1 if none)."""
    everything = np.concatenate([c['ra'] for c in catalogs]), np.concatenate([c['dec'] for c in catalogs])
    first = everything[0][0]
    centre = first+np.median((everything[0]-first+180) % 360-180), np.median(everything[1])
    plane = [project(c['ra'], c['dec'], centre) for c in catalogs]
    anchor = np.empty((0, 2))
    for points in plane:
        if not len(points):
            continue
        if not len(anchor):
            anchor = points.copy()
            continue
        tree = cKDTree(anchor)
        points -= pointing_offset(points, tree, anchor)
        anchor = np.concatenate([anchor, points[nearest_pairs(points, tree, radius) < 0]])
    # Average each source's position over its members, join split sources, drop those seen once, and match again.
    tree = cKDTree(anchor)
    total, count, present = np.zeros_like(anchor), np.zeros(len(anchor)), np.zeros((len(anchor), len(plane)), bool)
    for j, points in enumerate(plane):
        index = nearest_pairs(points, tree, radius)
        total[index[index >= 0]] += points[index >= 0]
        count[index[index >= 0]] += 1
        present[index[index >= 0], j] = True
    total, count = merge(total/np.maximum(count, 1)[:, None], total, count, present)
    anchor = total[count >= 2]/count[count >= 2, None]
    if not len(anchor):
        return anchor, [np.full(len(points), -1) for points in plane]
    tree = cKDTree(anchor)
    return anchor, [nearest_pairs(points, tree, radius) for points in plane]


def assemble(exposures, rules, min_points):
    """Read and match catalogs. Exposures are dicts with path, filter, t_min, exptime and obs_id."""
    exposures = sorted(exposures, key=lambda row: (row['t_min'], row['obs_id']))
    catalogs = [read_catalog(row['path'], rules) for row in exposures]
    anchor, index = match(catalogs, rules['match_radius_arcsec'])
    shape = len(anchor), len(exposures)
    matrix = {name: np.full(shape, np.nan, np.float32) for name in ('flux', 'error', 'check', 'check_error', 'x', 'y')}
    good = np.zeros(shape, bool)
    sums = np.zeros((len(anchor), 4))
    nearest = np.full(len(anchor), np.inf)
    position = np.zeros((len(anchor), 2))
    reference = catalogs[0]['ra'][0]
    rejected = dict(image_flags=0, psf_flags=0, measurements=0)
    for j, (catalog, rows) in enumerate(zip(catalogs, index, strict=True)):
        used = rows >= 0
        where = rows[used]
        for name, values in matrix.items():
            values[where, j] = catalog[name][used]
        good[where, j] = catalog['good'][used]
        position[where] += np.c_[(catalog['ra'][used]-reference+180) % 360-180, catalog['dec'][used]]
        sums[where, 0] += 1
        sums[where, 1] += catalog['extended'][used]
        nearest[where] = np.minimum(nearest[where], catalog['nearest'][used])
        rejected['measurements'] += int(used.sum())
        rejected['image_flags'] += int(catalog['flagged'][used].sum())
        rejected['psf_flags'] += int((catalog['poor'] & ~catalog['flagged'])[used].sum())
    times = np.array([row['t_min']+.5*row['exptime']/86400 for row in exposures])
    count = np.maximum(sums[:, 0], 1)
    series = Series(good=good, ra=(reference+position[:, 0]/count) % 360, dec=position[:, 1]/count,
                    extended=sums[:, 1]/count > .5, nearest=nearest, time=times,
                    filters=np.array([row['filter'] for row in exposures]),
                    names=[row['obs_id'] for row in exposures], rejected=rejected, **matrix)
    return series.take(good.sum(1) >= min_points)


def filter_means(flux, good, filters):
    """Each source's median brightness per filter, spread over that filter's exposures."""
    level = np.full(flux.shape, np.nan)
    masked = np.where(good, flux, np.nan)
    for name in np.unique(filters):
        columns = filters == name
        rows = good[:, columns].any(1)
        level[np.ix_(rows, columns)] = np.nanmedian(masked[np.ix_(rows, columns)], axis=1)[:, None]
    return level


def star_magnitude(series):
    """One ordering magnitude per source: the median over its filters."""
    level = np.where(series.good, filter_means(series.flux, series.good, series.filters), np.nan)
    out = np.full(len(level), np.nan)
    seen = series.good.any(1)
    out[seen] = magnitude(np.nanmedian(level[seen], axis=1))
    return out


def offsets(flux, good, filters, calibrators, rounds=40):
    """One brightness factor per exposure, solved together with each source's own brightness."""
    factor = np.ones(flux.shape[1])
    use = good & calibrators[:, None]
    for _ in range(rounds):
        level = filter_means(flux/factor, good & calibrators[:, None], filters)
        ratio = np.where(use, flux/level, np.nan)
        enough = use.sum(0) >= MIN_CALIBRATORS
        new = np.where(enough, np.nanmedian(np.where(enough, ratio, 1.), axis=0), np.nan)
        for name in np.unique(filters):
            new[filters == name] /= np.nanmedian(new[filters == name])
        settled = np.nanmax(np.abs(new-factor), initial=0) < 1e-6
        factor = new
        if settled:
            break
    return factor


def design(x, y):
    return np.stack([np.ones_like(x), x/DETECTOR_HALF-1, y/DETECTOR_HALF-1], axis=-1).astype(float)


def tilts(residual, good, x, y, calibrators):
    """A tilted plane per exposure, fitted to the calibrators' residuals with one round of outlier removal."""
    plane = np.zeros((residual.shape[1], 3))
    for j in range(residual.shape[1]):
        rows = good[:, j] & calibrators & np.isfinite(residual[:, j])
        if rows.sum() < MIN_CALIBRATORS:
            continue
        A, r = design(x[rows, j], y[rows, j]), residual[rows, j]
        keep = np.abs(r-np.median(r)) < 4*1.4826*np.median(np.abs(r-np.median(r)))+1e-9
        plane[j] = np.linalg.lstsq(A[keep], r[keep], rcond=None)[0]
    return plane


def scatter(residual, good):
    """Robust scatter of each source about its own level."""
    masked = np.where(good, residual, np.nan)
    with np.errstate(invalid='ignore'):
        return 1.4826*np.nanmedian(np.abs(masked-np.nanmedian(masked, axis=1, keepdims=True)), axis=1)


def solve(series, flux, calibrators, halves):
    """Brightness factors for one flux column, with a tilt only if it helps stars that were not used to fit it."""
    factor = offsets(flux, series.good, series.filters, calibrators)
    lost = ~np.isfinite(factor)
    good = series.good & ~lost
    factor = np.where(lost, 1., factor)
    spread = float(np.std(factor[~lost]))
    with np.errstate(divide='ignore', invalid='ignore'):
        residual = flux/factor/filter_means(flux/factor, good, series.filters)-1
    good_residual = good & np.isfinite(residual)
    before = after = 0.
    for fit, test in (halves, halves[::-1]):
        plane = tilts(residual, good_residual, series.x, series.y, fit)
        model = np.einsum('ijk,jk->ij', np.nan_to_num(design(series.x[test], series.y[test])), plane)
        before += .5*np.nanmedian(scatter(residual[test], good_residual[test]))
        after += .5*np.nanmedian(scatter(residual[test]-model, good_residual[test]))
    use_tilt = bool(after < (1-GAIN)*before)
    if use_tilt:
        plane = tilts(residual, good_residual, series.x, series.y, calibrators)
        factor = factor*(1+np.einsum('ijk,jk->ij', np.nan_to_num(design(series.x, series.y)), plane))
    return factor, lost, dict(offset_scatter_percent=round(100*spread, 4), tilt_used=use_tilt,
                              held_out_scatter_percent=[round(100*float(before), 4), round(100*float(after), 4)])


def calibrate(series, rules, rng):
    """Put every exposure on one brightness scale, separately for the two flux columns."""
    mag = star_magnitude(series)
    low, high = rules['calibrator_magnitudes']
    calibrators = (mag >= low) & (mag <= high) & ~series.extended & (series.good.sum(1) >= 2)
    if calibrators.sum() < 2*MIN_CALIBRATORS:
        raise ValueError(f'Only {int(calibrators.sum())} calibration stars')
    order = rng.permutation(np.flatnonzero(calibrators & (series.good.sum(1) >= 4)))
    halves = [np.isin(np.arange(len(mag)), part) for part in (order[::2], order[1::2])]
    factor, lost, primary = solve(series, series.flux, calibrators, halves)
    check_factor, check_lost, check = solve(series, series.check, calibrators, halves)
    lost = lost | check_lost
    done = replace(series, good=series.good & ~lost,
                   flux=(series.flux/factor).astype(np.float32), error=(series.error/factor).astype(np.float32),
                   check=(series.check/check_factor).astype(np.float32),
                   check_error=(series.check_error/check_factor).astype(np.float32))
    return done, dict(calibrators=int(calibrators.sum()), exposures_without_calibration=int(lost.sum()),
                      primary=primary, check=check)


def relative(flux, error, good, filters):
    """Fractional change from each source's own level in each filter, and its quoted error."""
    level = filter_means(flux, good, filters)
    with np.errstate(divide='ignore', invalid='ignore'):
        change, noise = flux/level-1, error/level
    usable = good & np.isfinite(change) & np.isfinite(noise) & (noise > 0) & (level > 0)
    return np.where(usable, change, 0.), np.where(usable, noise, np.inf), usable


def error_scale(change, noise, usable, filters, mag, rules, fit):
    """Factor by which quoted errors must grow at each magnitude, learned from the sources in `fit`."""
    counts = np.zeros(change.shape)
    for name in np.unique(filters):
        columns = filters == name
        counts[:, columns] = usable[:, columns].sum(1)[:, None]
    with np.errstate(divide='ignore', invalid='ignore'):
        z = np.where(usable & (counts >= 2), change/noise*np.sqrt(counts/np.maximum(counts-1, 1)), np.nan)
    low, high = rules['magnitude_range']
    centres, factors = [], []
    for start in np.arange(low, high, rules['magnitude_bin']):
        rows = fit & (mag >= start) & (mag < start+rules['magnitude_bin'])
        values = z[rows][np.isfinite(z[rows])]
        if rows.sum() >= rules['min_stars_per_bin'] and len(values):
            centres.append(float(np.median(mag[rows])))
            factors.append(float(1.4826*np.median(np.abs(values))))
    if not centres:
        raise ValueError('Too few sources to measure the noise')
    return np.interp(mag, centres, factors), dict(magnitude=[round(c, 2) for c in centres],
                                                  factor=[round(f, 3) for f in factors])
