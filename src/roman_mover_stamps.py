"""Stage M3 for moving objects: is there a trail at every predicted place, and nothing there at other times?

For each object the images are read at its predicted place, and again at the same pixels at least
an hour earlier or later, when it must be gone. The difference removes everything that stays in place.
The main test uses exposures in which the catalog did not list the object, because those played no part
in finding it. The same test runs on empty sky beside each object.
"""
import csv
import json
import os
import resource
import sys
import time
from pathlib import Path

import numpy as np
from scipy.optimize import minimize
from scipy.special import erf

from code_version import code_version
from progress import file_sha256, network_disabled, write_sha256sums
from roman_few_visit import write_table
from roman_stamps import BAD_BITS, bounds, fetch

RULES = Path('configs/moving_object_pixels_v1.json')
HALF = 24                     # pixels either side of the predicted place
SIZE = 4088
STAR_SIGMA = 8.               # pixels this far above the empty image's background are not used
COLUMNS = ('name', 'verdict', 'exposures', 'unlisted_exposures', 'signal_to_noise', 'signal_to_noise_unlisted', 'offset_px',
           'offset_error_px', 'length_px', 'length_error_px', 'length_expected_px', 'length_ratio', 'angle_off_deg',
           'angle_error_deg', 'flux', 'flux_unlisted', 'jump_share_on', 'jump_share_off', 'reasons')


def load_rules(path=RULES):
    rules = json.loads(Path(path).read_text())
    if rules.get('schema') != 'moving-object-pixels-1':
        raise ValueError(f'{path} is not a rules file for moving-object images')
    return rules


def path_of(rows):
    """Straight line in detector pixels through an object's catalog positions: place at the middle time, and speed."""
    when, x, y = (np.array([float(row[name]) for row in rows]) for name in ('time_mjd', 'x', 'y'))
    middle = float(when.mean())
    A = np.c_[np.ones(len(when)), (when-middle)*24]
    return middle, np.linalg.lstsq(A, np.c_[x, y], rcond=None)[0]


def spread(items, count):
    """At most `count` items, evenly spaced."""
    return [items[k] for k in np.unique(np.linspace(0, len(items)-1, min(count, len(items))).round().astype(int))] if items else []


def plan(name, rows, exposures, rules):
    """Places to read in every chosen exposure: the object's own, and those it holds in a distant exposure."""
    middle, line = path_of(rows)
    listed = {row['exposure'] for row in rows}
    margin = HALF+2+max(map(abs, rules['sky_shifts_px']))
    chosen = []
    for kind, count in (('listed', rules['listed_exposures']), ('unlisted', rules['unlisted_exposures'])):
        able = []
        for row in exposures:
            when = row['t_min']+row['exptime']/172800
            place = line[0]+line[1]*(when-middle)*24
            if (row['obs_id'] in listed) == (kind == 'listed') and HALF+2 < place[1] < SIZE-HALF-2 and margin < place[0] < SIZE-margin:
                able.append(dict(exposure=row['obs_id'], kind=kind, when=when, x=float(place[0]), y=float(place[1])))
        chosen += spread(able, count)
    chosen.sort(key=lambda row: row['when'])
    if len(chosen) < 4:
        return []
    half = len(chosen)//2
    jobs = {row['exposure']: dict(star=name, side='all', exposure=row['exposure'], targets=[]) for row in chosen}
    for k, row in enumerate(chosen):
        other = chosen[(k+half) % len(chosen)]
        if abs(other['when']-row['when'])*24 < rules['min_hours_to_empty_image']:
            continue
        for shift in [0]+rules['sky_shifts_px']:
            target = dict(x=row['x']+shift, y=row['y'], half=HALF, shift=shift, place_of=row['exposure'], kind=row['kind'])
            jobs[row['exposure']]['targets'].append(dict(target, state='on'))
            jobs[other['exposure']]['targets'].append(dict(target, state='off'))
    return [dict(job, speed_px_per_hour=line[1].tolist()) for job in jobs.values() if job['targets']]


def trail(dx, dy, length, angle, width):
    """An image of unit brightness: a point source drawn along a line, centred at (0, 0)."""
    along, across = dx*np.cos(angle)+dy*np.sin(angle), dy*np.cos(angle)-dx*np.sin(angle)
    half, scale = max(length, 1e-3)/2, np.sqrt(2)*width
    return np.exp(-(across/scale)**2)*(erf((along+half)/scale)-erf((along-half)/scale))/(4*half*np.sqrt(2*np.pi)*width)


def prepare(pair, rules):
    """Difference between the image with the object and the one without it, with its noise and usable pixels."""
    (on, on_ok), (off, off_ok) = pair['on'], pair['off']
    yy, xx = np.mgrid[:on.shape[0], :on.shape[1]]
    dx, dy = xx-pair['centre'][0], yy-pair['centre'][1]
    radius = np.hypot(dx, dy)
    ok = on_ok & off_ok & np.isfinite(on) & np.isfinite(off)
    if ok.sum() < 100:
        return None
    level = np.median(off[ok])
    noise = 1.4826*np.median(np.abs(off[ok]-level))
    ok &= off < level+STAR_SIGMA*noise
    near = radius <= rules['fit_radius_px']
    core = radius <= rules['fit_radius_px']/2
    if 1-ok[core].mean() > rules['max_masked_share']:
        return None
    change = on-off
    ring = ok & ~near
    change = change-np.median(change[ring])
    sigma = 1.4826*np.median(np.abs(change[ring]))
    use = ok & near
    return dict(dx=dx[use], dy=dy[use], change=change[use], sigma=float(sigma))


def brightness(items, length, angle, width, shift=(0., 0.)):
    """Best brightness of a trail of this shape, its error, and how much it lowers chi-squared."""
    top = bottom = 0.
    for item in items:
        shape = trail(item['dx']-shift[0], item['dy']-shift[1], length, angle, width)
        top += float(shape@item['change'])/item['sigma']**2
        bottom += float(shape@shape)/item['sigma']**2
    return top/bottom, bottom**-.5, top*top/bottom


def shape_of(items, length, angle, width):
    """Place, length and angle that fit the differences best."""
    def cost(p):
        flux, _error, gain = brightness(items, abs(p[2])*length, p[3], width, p[:2])
        return -gain if flux > 0 else gain
    best = minimize(cost, [0., 0., 1., angle], method='Nelder-Mead',
                    options=dict(initial_simplex=np.array([[0, 0, 1, angle], [1, 0, 1, angle], [0, 1, 1, angle],
                                                           [0, 0, .5, angle], [0, 0, 1, angle+.4]], float),
                                 xatol=.01, fatol=.05, maxiter=300))
    dx, dy, ratio, turned = best.x
    return np.array([dx, dy, abs(ratio)*length, np.degrees((turned-angle+np.pi/2) % np.pi-np.pi/2)])


def measure(items, kinds, length, angle, rules, rng):
    """Signal at the predicted place, in all exposures and in the unlisted ones, and the fitted shape with its errors."""
    width = rules['image_width_px']
    flux, error, _gain = brightness(items, length, angle, width)
    fresh = [item for item, kind in zip(items, kinds, strict=True) if kind == 'unlisted']
    out = dict(exposures=len(items), unlisted_exposures=len(fresh), flux=flux, signal_to_noise=flux/error)
    if fresh:
        flux, error, _gain = brightness(fresh, length, angle, width)
        out.update(flux_unlisted=flux, signal_to_noise_unlisted=flux/error)
    if rng is not None:
        shape = shape_of(items, length, angle, width)
        again = np.array([shape_of([items[k] for k in rng.integers(0, len(items), len(items))], length, angle, width)
                          for _ in range(rules['bootstrap'])])
        off = np.std(again, axis=0)
        out.update(offset_px=float(np.hypot(*shape[:2])), offset_error_px=float(np.hypot(*off[:2])), length_px=shape[2],
                   length_error_px=off[2], length_expected_px=length, length_ratio=shape[2]/length, angle_off_deg=shape[3],
                   angle_error_deg=off[3])
    return out


def judge(found, sky, rules):
    """PASS, FAIL or UNCLEAR under the frozen limits, with the reasons for anything but a pass."""
    if max((abs(row['signal_to_noise']) for row in sky), default=np.inf) > rules['max_sky_signal_to_noise']:
        return 'UNCLEAR', ['empty sky beside it shows a signal']
    low, high = rules['trail_length_ratio']
    reasons = []
    if found['signal_to_noise'] < rules['min_signal_to_noise']:
        return 'FAIL', ['no source at the predicted places']
    if found['unlisted_exposures'] < rules['min_unlisted_exposures']:
        return 'UNCLEAR', ['too few exposures that the track did not use']
    if found['signal_to_noise_unlisted'] < rules['min_signal_to_noise_unlisted']:
        reasons.append('not seen in exposures that the track did not use')
    if found['offset_px'] > rules['max_offset_px']:
        reasons.append('not at the predicted place')
    if not low <= found['length_ratio'] <= high:
        reasons.append('wrong trail length')
    if abs(found['angle_off_deg']) > rules['trail_angle_deg']:
        reasons.append('wrong trail angle')
    return ('FAIL' if reasons else 'PASS'), reasons


def load(folder, hard, jump):
    """Cutouts grouped by object, sideways shift and the exposure whose place they show."""
    groups, speeds = {}, {}
    for path in sorted(folder.glob('[!.]*.npz')):
        with np.load(path) as item:
            job = json.loads(str(item['job']))
            speeds[job['star']] = np.array(job['speed_px_per_hour'])
            for k, target in enumerate(job['targets']):
                x0, y0, _x1, _y1 = bounds(target)
                pair = groups.setdefault((job['star'], target['shift']), {}).setdefault(target['place_of'], dict(kind=target['kind']))
                pair[target['state']] = item['data'][k].astype(float), (item['dq'][k] & hard) == 0
                pair[target['state']+'_jump'] = (item['dq'][k] & jump) != 0
                pair['centre'] = target['x']-x0, target['y']-y0
    return groups, speeds


def check():
    if not network_disabled():
        raise SystemExit('Run the check in the offline container')
    from roman_catalog_photometry import flag_mask
    started, out, rules = time.time(), Path('result'), load_rules()
    out.mkdir()
    rng = np.random.default_rng(rules['seed'])
    groups, speeds = load(Path('/stamps'), flag_mask(BAD_BITS), flag_mask(('JUMP_DET',)))
    hours = json.loads(Path('configs/datasets', os.environ['DATASETS']+'.json').read_text())['exposures'][0]['exptime']/3600
    rows, sky_all, pictures = [], {}, {}
    for name, speed in speeds.items():
        length, angle = float(np.hypot(*speed)*hours), float(np.arctan2(speed[1], speed[0]))
        found, sky = None, []
        for shift in [0]+rules['sky_shifts_px']:
            pairs = [pair for _place, pair in sorted(groups.get((name, shift), {}).items()) if 'on' in pair and 'off' in pair]
            ready = [(prepare(pair, rules), pair) for pair in pairs]
            items, used = [a for a, _ in ready if a], [b for a, b in ready if a]
            if len(items) < 3:
                continue
            result = measure(items, [pair['kind'] for pair in used], length, angle, rules, rng if shift == 0 else None)
            if shift:
                sky.append(result)
                continue
            found = result
            on_path = [trail(*(np.mgrid[:2*HALF+1, :2*HALF+1][::-1]-np.array(pair['centre'])[:, None, None]), length, angle,
                             rules['image_width_px']) for pair in used]
            on_path = [shape > .2*shape.max() for shape in on_path]
            for state in ('on', 'off'):
                found[f'jump_share_{state}'] = float(np.mean([pair[state+'_jump'][core].mean() for pair, core in zip(used, on_path, strict=True)]))
            for kind in ('listed', 'unlisted'):
                # For the eye only: whole-pixel alignment, with fixed sources subtracted.
                stack = [pair['on'][0]-pair['off'][0] for pair in used if pair['kind'] == kind]
                if stack:
                    pictures[f'{name}|{kind}'] = np.nanmedian([image-np.nanmedian(image) for image in stack], axis=0)
        if found is None:
            rows.append(dict(name=name, verdict='UNCLEAR', reasons='too few usable cutouts'))
            continue
        verdict, reasons = judge(found, sky, rules)
        sky_all[name] = [round(row['signal_to_noise'], 1) for row in sky]
        rows.append(dict({key: round(value, 3) if isinstance(value, float) else value for key, value in found.items()},
                         name=name, verdict=verdict, reasons='; '.join(reasons)))
    write_table(out/'objects.csv', rows, COLUMNS)
    np.savez_compressed(out/'pictures.npz', **pictures)
    summary = dict(
        batch=os.environ['BATCH'], image=os.environ['IMAGE'], code=code_version(), status='EXPLORATORY', stage='M3', dataset=os.environ['DATASETS'],
        track_run=os.environ['RANKING'], rules_sha256=file_sha256(RULES), plan_sha256=file_sha256(Path('/stamps/plan.json')),
        objects={row['name']: row['verdict'] for row in rows}, sky_signal_to_noise=sky_all,
        wall_seconds=round(time.time()-started, 1),
        peak_rss_mib=round(resource.getrusage(resource.RUSAGE_SELF).ru_maxrss/1024, 1))
    (out/'summary.json').write_text(json.dumps(summary, indent=1, allow_nan=False)+'\n')
    write_sha256sums(out)
    print(json.dumps(summary, indent=1))


def make_plan():
    rules = load_rules()
    with Path('/ranking/detections.csv').open() as stream:
        rows = list(csv.DictReader(stream))
    exposures = json.loads(Path('configs/datasets', os.environ['DATASETS']+'.json').read_text())['exposures']
    jobs = []
    for name in os.environ['STARS'].split():
        mine = [row for row in rows if row['name'] == name]
        if not mine:
            raise SystemExit(f'No track named {name} in that run')
        part = plan(name, mine, exposures, rules)
        if not part:
            print(f'Too few places on the detector for {name}', file=sys.stderr)
        jobs += part
    print(json.dumps(jobs, indent=1))


if __name__ == '__main__':
    dict(plan=make_plan, fetch=fetch, check=check)[sys.argv[1]]()
