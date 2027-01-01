"""Small image cutouts around chosen stars, read as byte ranges from MAST, and a test of where a change comes from.

`fetch` needs the network and only reads the parts of each image that hold the stars.
`check` is offline. For every star it subtracts the faint exposures from the bright ones
and asks whether what remains sits on the star, has its shape, and is absent from ordinary
stars observed in the same exposures.
"""
import csv
import json
import os
import resource
import sys
import threading
import time
import warnings
from concurrent.futures import ThreadPoolExecutor
from pathlib import Path

import numpy as np

from code_version import code_version
from progress import file_sha256, network_disabled, write_sha256sums
from roman_few_visit import write_table

HALF = 15                     # pixels either side of the star
EACH = 12                     # bright and faint exposures per star
CORE = 2.5                    # pixels
RING = (8., 14.)
ATTEMPTS = 4
MIB = 1 << 20
BAD_BITS = ('DO_NOT_USE', 'SATURATED', 'DEAD', 'HOT', 'TELEGRAPH', 'NO_LIN_CORR')
MAX_OFFSET_PX = .15           # Stage 3 radius rule of the main protocol
MAX_CHI2_P = .0027            # Stage 3 consistency rule of the main protocol
NEIGHBOUR_PX, NEIGHBOUR_Z = 12., 2.   # Stage 3 rule on a shift toward a known neighbour
PEAK_SHARE = .75               # a star always spills light into the pixels around it; a faulty pixel does not
CLEAR, HINT = 5., 3.          # sigma: a change that can be placed, and one that is only suggested
COLUMNS = ('name', 'kind', 'for_star', 'magnitude', 'change_percent', 'catalog_percent', 'significance', 'dx_px', 'dy_px',
           'sigma_px', 'offset_px', 'offset_p', 'core_bad_pixels', 'neighbour_change', 'peak_share', 'verdict')


def plan(series, ranking, names, controls=3, each=EACH):
    """Exposures and pixel positions to read: each star at its brightest and faintest, with ordinary stars beside it."""
    table = {row['name']: row for row in ranking}
    rows = {name: k for k, name in enumerate(series['name'].tolist())}
    quiet = [row for row in ranking if float(row['score']) < np.median([float(r['score']) for r in ranking])
             and not row['notes'] and int(row['points']) > .9*len(series['exposures'])]
    jobs = []
    for name in names:
        star, k = table[name], rows[name]
        good = np.flatnonzero(series['good'][k])
        # Three-exposure averages keep single bad images from choosing the extremes.
        change = series['change'][k][good]
        smooth = np.convolve(change, np.ones(3)/3, mode='same')
        order = good[np.argsort(smooth, kind='stable')]
        low, high = np.sort(order[:each]), np.sort(order[-each:])
        x, y, mag = float(star['x']), float(star['y']), float(star['magnitude'])
        near = sorted((row for row in quiet if abs(float(row['y'])-y) < 100 and row['name'] != name
                       and abs(float(row['magnitude'])-mag) < .75 and float(row['nearest_arcsec']) > 1.),
                      key=lambda row: abs(float(row['y'])-y))[:controls]
        targets = [dict(name=name, kind='star', for_star=name, x=x, y=y, magnitude=mag,
                        catalog_percent=100*float(change[np.isin(good, high)].mean()-change[np.isin(good, low)].mean()))]
        targets += [dict(name=row['name'], kind='ordinary', for_star=name, x=float(row['x']), y=float(row['y']),
                         magnitude=float(row['magnitude']), catalog_percent=None) for row in near]
        targets = [row for row in targets if min(row['x'], row['y'], 4087-row['x'], 4087-row['y']) > HALF+1]
        if targets and targets[0]['kind'] == 'star':
            jobs += [dict(star=name, side=side, exposure=str(series['exposures'][j]), targets=targets)
                     for side, chosen in (('bright', high), ('faint', low)) for j in chosen]
    return jobs


def bounds(target):
    x, y, half = round(target['x']), round(target['y']), target.get('half', HALF)
    return x-half, y-half, x+half+1, y+half+1


def read_job(job, folder, budget):
    import requests

    from roman_lmc_17det_acquire import remote_object
    from roman_lmc_microstamps import YAML_END, TransportError
    from roman_lmc_microstamps_transport import read_stamps
    path = folder/f"{job['star']}_{job['side']}_{job['exposure']}.npz"
    if path.is_file():
        with np.load(path) as item:
            saved = json.loads(str(item['job']))
            if saved != job or 'data' not in item.files or 'dq' not in item.files:
                raise RuntimeError(f"{path.name}: cached cutout does not match this plan")
        return 0
    for attempt in range(1, ATTEMPTS+1):
        remote = None
        if budget['left'] <= 0:
            raise SystemExit('The byte limit for this run is used up')
        try:
            with requests.Session() as session:
                remote, _product, _cloud = remote_object(session, job['exposure']+'_cal.asdf')
                head = remote.read(0, 65536)
                while YAML_END.search(head) is None:
                    if len(head) > 262144:
                        raise ValueError('ASDF header is longer than expected')
                    head += remote.read(len(head), 16384)
                prefix = head[:YAML_END.search(head).end()]
                stamps = read_stamps(prefix, remote.read, remote.size, [bounds(row) for row in job['targets']],
                                     layers=('data', 'dq'))
            staged = path.with_name('.'+path.name)
            with staged.open('wb') as stream:
                np.savez_compressed(stream, data=stamps['data'].astype(np.float32), dq=stamps['dq'].astype(np.uint32),
                                    etag=remote.etag, job=json.dumps(job))
            staged.replace(path)
            return remote.transferred
        except (requests.RequestException, TransportError, RuntimeError) as error:
            # Messages can hold a signed link, so only the kind of failure is shown.
            if attempt == ATTEMPTS:
                raise RuntimeError(f"{job['exposure']}: {type(error).__name__} after {ATTEMPTS} attempts") from None
            time.sleep(2**attempt)
        finally:
            if remote is not None:
                with budget['lock']:
                    budget['left'] -= remote.transferred


def fetch():
    folder = Path('/stamps')
    jobs = json.loads((folder/'plan.json').read_text())
    budget = dict(left=int(os.environ['MAX_MB'])*MIB, lock=threading.Lock())
    limit = int(os.environ.get('LIMIT') or len(jobs))
    started, moved = time.time(), 0
    with ThreadPoolExecutor(3) as pool:
        for k, size in enumerate(pool.map(lambda job: read_job(job, folder, budget), jobs[:limit]), 1):
            moved += size
            if k % 20 == 0 or k == min(limit, len(jobs)):
                print(f'{k} of {len(jobs)} cutout sets, {moved/1e6:,.0f} MB, {time.time()-started:.0f} s', flush=True)


def background(image, good, radius):
    ring = good & (radius >= RING[0]) & (radius <= RING[1])
    values = image[ring]
    level = np.median(values)
    keep = np.abs(values-level) < 3*1.4826*np.median(np.abs(values-level))+1e-9
    return float(np.median(values[keep])), float(values[keep].std())


def combine(images, masks):
    """Average with single-pixel outliers removed, and the error of that average."""
    data = np.where(masks, images, np.nan)
    middle = np.nanmedian(data, axis=0)
    spread = 1.4826*np.nanmedian(np.abs(data-middle), axis=0)
    data = np.where(np.abs(data-middle) <= 4*spread+1e-9, data, np.nan)
    count = np.isfinite(data).sum(0)
    return np.nanmean(data, axis=0), np.nanstd(data, axis=0, ddof=1)/np.sqrt(np.maximum(count, 1)), count


def peak_share(image, radius):
    """Share of the light within 3 x 3 pixels that falls in the brightest one. Stars in F129 show 0.14 to 0.42."""
    y, x = np.unravel_index(np.nanargmax(np.where(radius <= CORE, image, np.nan)), image.shape)
    return float(image[y, x]/np.nansum(image[y-1:y+2, x-1:x+2]))


def locate(bright, faint, bright_ok, faint_ok, centre):
    """Size and position of the change, by fitting the star's own image and its two shifts to the difference."""
    yy, xx = np.mgrid[:bright.shape[1], :bright.shape[2]]
    radius = np.hypot(xx-centre[0], yy-centre[1])
    def level(stack, ok):
        return np.stack([image-background(image, good, radius)[0] for image, good in zip(stack, ok, strict=True)])
    bright, faint = level(bright, bright_ok), level(faint, faint_ok)
    (up, up_error, up_n), (down, down_error, down_n) = combine(bright, bright_ok), combine(faint, faint_ok)
    star, change = (up+down)/2, up-down
    error = np.hypot(up_error, down_error)
    use = (radius <= CORE) & (up_n >= 3) & (down_n >= 3) & np.isfinite(change) & (error > 0)
    if use.sum() < 9:
        return None
    dy, dx = np.gradient(np.nan_to_num(star))
    A = np.c_[star[use], -dx[use], -dy[use], np.ones(use.sum())]
    w = 1/error[use]
    try:
        cover = np.linalg.inv((A*w[:, None]).T@(A*w[:, None]))
    except np.linalg.LinAlgError:
        return None
    fit = cover@((A*w[:, None]).T@(change[use]*w))
    residual = (change[use]-A@fit)*w
    cover *= max(1., float(residual@residual)/max(use.sum()-4, 1))
    size, size_error = float(fit[0]), float(np.sqrt(cover[0, 0]))
    offset = fit[1:3]/size if size else np.array([np.nan, np.nan])
    sigma = np.sqrt(np.diag(cover)[1:3])/abs(size) if size else np.array([np.inf, np.inf])
    far = (radius > 4) & (radius <= 9) & np.isfinite(change) & (error > 0)
    peak = float(np.max(np.abs(change[far]/error[far]))) if far.any() else 0.
    core = (change/error)[use]
    return dict(change=size, significance=size/size_error, offset=offset, sigma=sigma,
                neighbour=peak/max(float(np.max(np.abs(core))), 1e-9), pixels=int(use.sum()),
                peak_share=peak_share(star, radius))


def toward_neighbour(result, neighbours):
    """Whether the change is shifted toward a known neighbour, by size and by significance."""
    for step in neighbours:
        unit = np.asarray(step)/np.hypot(*step)
        shift, sigma = float(result['offset']@unit), float(np.hypot(*(result['sigma']*unit)))
        if shift > MAX_OFFSET_PX and shift/sigma > NEIGHBOUR_Z:
            return True
    return False


def judge(result, bad, neighbours=()):
    """The location rules of Stage 3: the change must be on the star, and not stronger beside it."""
    if result is None:
        return 'NOT_MEASURED', None
    chi2 = float(np.sum((result['offset']/result['sigma'])**2))
    p = float(np.exp(-chi2/2))
    if abs(result['significance']) < CLEAR:
        return ('TOO_WEAK' if abs(result['significance']) >= HINT else 'NO_CHANGE'), p
    if bad:
        return 'BAD_PIXELS', p
    if result['peak_share'] > PEAK_SHARE:
        return 'SINGLE_PIXEL', p
    if np.hypot(*result['offset']) > MAX_OFFSET_PX and p < MAX_CHI2_P:
        return 'OFF_CENTRE', p
    if toward_neighbour(result, neighbours):
        return 'TOWARD_NEIGHBOUR', p
    return ('BESIDE_STAR' if result['neighbour'] > 1 else 'ON_STAR'), p


def check():
    if not network_disabled():
        raise SystemExit('Run the check in the offline container')
    from roman_catalog_photometry import flag_mask
    # Pixels that are bad in every exposure have no average. They are expected and stay empty.
    warnings.filterwarnings('ignore', category=RuntimeWarning, message='All-NaN slice|Mean of empty slice|Degrees of freedom')
    started, out = time.time(), Path('result')
    out.mkdir()
    hard = flag_mask(BAD_BITS)
    with Path('/ranking/ranking.csv').open() as stream:
        catalog = np.array([[float(row['x']), float(row['y'])] for row in csv.DictReader(stream)])
    stacks = {}
    paths = sorted(Path('/stamps').glob('[!.]*.npz'))
    for path in paths:
        with np.load(path) as item:
            job = json.loads(str(item['job']))
            for k, target in enumerate(job['targets']):
                entry = stacks.setdefault((job['star'], target['name']), dict(target=target, bright=[], faint=[]))
                entry[job['side']].append((item['data'][k], item['dq'][k]))
    rows, pictures = [], {}
    for (star, name), entry in sorted(stacks.items()):
        target = entry['target']
        if min(len(entry['bright']), len(entry['faint'])) < 3:
            continue
        sides = [(np.stack([d for d, _ in entry[side]]), np.stack([(q & hard) == 0 for _, q in entry[side]]))
                 for side in ('bright', 'faint')]
        sides = [(data, ok & np.isfinite(data)) for data, ok in sides]
        x0, y0, _x1, _y1 = bounds(target)
        centre = target['x']-x0, target['y']-y0
        yy, xx = np.mgrid[:2*HALF+1, :2*HALF+1]
        core = np.hypot(xx-centre[0], yy-centre[1]) <= CORE
        bad = int(sum((~ok[:, core]).any(0).sum() for _data, ok in sides))
        result = locate(sides[0][0], sides[1][0], sides[0][1], sides[1][1], centre)
        steps = catalog-np.array([target['x'], target['y']])
        far = np.hypot(*steps.T)
        verdict, p = judge(result, bad, steps[(far > 1) & (far <= NEIGHBOUR_PX)])
        row = dict(target, core_bad_pixels=bad, verdict=verdict, offset_p=None if p is None else round(p, 5))
        if result:
            row.update(change_percent=round(100*result['change'], 2), significance=round(result['significance'], 1),
                       dx_px=round(float(result['offset'][0]), 3), dy_px=round(float(result['offset'][1]), 3),
                       sigma_px=round(float(np.mean(result['sigma'])), 3),
                       offset_px=round(float(np.hypot(*result['offset'])), 3), neighbour_change=round(result['neighbour'], 2),
                       peak_share=round(result['peak_share'], 2))
        if row['catalog_percent'] is not None:
            row['catalog_percent'] = round(row['catalog_percent'], 2)
        rows.append(row)
        pictures[f'{star}|{name}'] = np.stack([np.nanmedian(np.where(ok, data, np.nan), axis=0) for data, ok in sides])
    rows.sort(key=lambda row: (row['for_star'], row['kind'] != 'star', row['name']))
    write_table(out/'stars.csv', rows, COLUMNS)
    np.savez_compressed(out/'cutouts.npz', **pictures)
    ordinary = [row for row in rows if row['kind'] == 'ordinary']
    summary = dict(
        batch=os.environ['BATCH'], image=os.environ['IMAGE'], code=code_version(), status='EXPLORATORY', dataset=os.environ['DATASETS'],
        ranking=os.environ['RANKING'], cutout_sets=len(paths),
        plan_sha256=file_sha256(Path('/stamps/plan.json')),
        stars={row['name']: row['verdict'] for row in rows if row['kind'] == 'star'},
        ordinary_stars=dict(checked=len(ordinary), showing_a_change=sum(
            row['verdict'] not in ('NO_CHANGE', 'TOO_WEAK', 'NOT_MEASURED') for row in ordinary)),
        wall_seconds=round(time.time()-started, 1),
        peak_rss_mib=round(resource.getrusage(resource.RUSAGE_SELF).ru_maxrss/1024, 1))
    (out/'summary.json').write_text(json.dumps(summary, indent=1, allow_nan=False)+'\n')
    write_sha256sums(out)
    print(json.dumps(summary, indent=1))


def make_plan():
    folder = Path('/ranking')
    with (folder/'ranking.csv').open() as stream:
        ranking = list(csv.DictReader(stream))
    with np.load(folder/'lightcurves.npz') as item:
        series = {name: item[name] for name in item.files}
    names = os.environ['STARS'].split()
    missing = [name for name in names if name not in set(series['name'].tolist())]
    if missing:
        raise SystemExit(f'No light curve for {missing[0]} in that ranking')
    jobs = plan(series, ranking, names)
    left = sorted(set(names)-{job['star'] for job in jobs})
    if left:
        print('Too close to the detector edge for a cutout: '+', '.join(left), file=sys.stderr)
    print(json.dumps(jobs, indent=1))


if __name__ == '__main__':
    dict(plan=make_plan, fetch=fetch, check=check)[sys.argv[1]]()
