"""Moving objects in official catalogs of a fixed field, under the frozen rules of configs/moving_object_v1.json.

Sources that stay in place are removed. What is left is linked along straight lines at
steady speed. Shuffled exposure times give the number of tracks that chance produces.
See docs/protocols/MOVING_OBJECT_TRACK.md.
"""
import json
import os
import resource
import time
from pathlib import Path

import numpy as np
import pyarrow.parquet as pq
from scipy.spatial import cKDTree

from code_version import code_version
from progress import file_sha256, network_disabled, write_sha256sums
from roman_catalog_photometry import AB_ZERO, flag_mask, pointing_offset, project, verified_exposures
from roman_few_visit import write_table

RULES = Path('configs/moving_object_v1.json')
SIZE = 4088
MAX_SHIFT = .1                # arcsec between the recorded pointings of a fixed field
BATCH = 200_000
COLUMNS = ('name', 'ra_deg', 'dec_deg', 'time_mjd', 'rate_arcsec_per_hour', 'angle_deg', 'detections', 'exposures_possible',
           'span_hours', 'rms_arcsec', 'magnitude', 'magnitude_scatter', 'trail_ratio', 'trail_angle_off_deg', 'trail_check',
           'x_first', 'y_first', 'x_last', 'y_last', 'grade')


def load_rules(path=RULES):
    rules = json.loads(Path(path).read_text())
    if rules.get('schema') != 'moving-object-rules-1':
        raise ValueError(f'{path} is not a moving-object rules file')
    return rules


def read_catalog(path, rules):
    names = ['ra_centroid', 'dec_centroid', 'x_centroid', 'y_centroid', 'segment_flux', 'segment_flux_err', 'image_flags',
             'semimajor', 'semiminor', 'orientation_sky']
    table = pq.read_table(path, columns=names)
    data = {name: table[name].to_numpy(zero_copy_only=False).astype(float) for name in names if name != 'image_flags'}
    flags = table['image_flags'].to_numpy(zero_copy_only=False).astype(np.int64)
    keep = np.all([np.isfinite(values) for values in data.values()], axis=0)
    with np.errstate(divide='ignore', invalid='ignore'):
        keep &= data['segment_flux']/data['segment_flux_err'] >= rules['min_signal_to_noise']
    keep &= (flags & flag_mask(rules['reject_image_flags'])) == 0
    return {name: values[keep] for name, values in data.items()}


def require_still(exposures):
    """Refuse a series whose recorded pointing moved. Hot pixels and afterimages would look like moving objects."""
    ra, dec = (np.array([row[name] for row in exposures]) for name in ('ra', 'dec'))
    place = project(ra, dec, (float(ra[0]), float(np.median(dec))))
    if np.hypot(*(place-np.median(place, axis=0)).T).max() > MAX_SHIFT:
        raise ValueError('The telescope moved during this series. The rules need an afterimage check first')


def align(catalogs):
    """Tangent-plane positions in arcsec, with small pointing shifts between exposures removed."""
    centre = float(np.median(catalogs[0]['ra_centroid'])), float(np.median(catalogs[0]['dec_centroid']))
    plane = [project(c['ra_centroid'], c['dec_centroid'], centre) for c in catalogs]
    tree = cKDTree(plane[0])
    for points in plane[1:]:
        points -= pointing_offset(points, tree, plane[0])
    return centre, plane


def leftovers(plane, rules):
    """True for detections that almost no other exposure shows at the same place."""
    trees = [cKDTree(points) for points in plane]
    out = []
    for points in plane:
        seen = np.zeros(len(points), int)
        for tree in trees:
            seen += np.isfinite(tree.query(points, distance_upper_bound=rules['still_radius_arcsec'])[0])
        out.append(seen <= rules['max_detections_in_place'])
    return out


def seeds(points, hours, rules):
    """Start position, start time and velocity for every pair that moves at an allowed speed."""
    low, high = rules['rate_arcsec_per_hour']
    order = np.argsort(hours)
    trees = [cKDTree(p) if len(p) else None for p in points]
    for a, j in enumerate(order):
        for k in order[a+1:a+1+rules['seed_steps']]:
            step = hours[k]-hours[j]
            if trees[j] is None or trees[k] is None or step <= 0:
                continue
            pairs = trees[j].sparse_distance_matrix(trees[k], high*step, output_type='coo_matrix')
            keep = pairs.data >= low*step
            first, second = pairs.row[keep], pairs.col[keep]
            if len(first):
                start = points[j][first]
                yield start, np.full(len(first), hours[j]), (points[k][second]-start)/step, int(j), int(k)


def follow(start, when, speed, points, trees, hours, radius, columns):
    """Nearest leftover to each predicted place, or -1."""
    found = np.full((len(start), len(columns)), -1)
    for c, j in enumerate(columns):
        if trees[j] is None:
            continue
        place = start+speed*(hours[j]-when)[:, None]
        distance, index = trees[j].query(place, distance_upper_bound=radius)
        near = np.isfinite(distance)
        found[near, c] = index[near]
    return found


def fit(track, points, hours):
    """Straight line through one track: place at the mean time, speed and scatter."""
    j = np.flatnonzero(track >= 0)
    place = np.array([points[k][track[k]] for k in j])
    middle = hours[j].mean()
    A = np.c_[np.ones(len(j)), hours[j]-middle]
    line = np.linalg.lstsq(A, place, rcond=None)[0]
    rms = float(np.sqrt(np.mean(np.sum((place-A@line)**2, axis=1))))
    return line[0], middle, line[1], rms


def link(points, hours, rules, on_detector):
    """Distinct tracks that pass the cut, best supported first."""
    radius, need = rules['link_radius_arcsec'], rules['min_detections']
    trees = [cKDTree(p) if len(p) else None for p in points]
    order = np.argsort(hours)
    rank = np.empty(len(hours), int)
    rank[order] = np.arange(len(hours))
    good = []
    for start, when, speed, j, k in seeds(points, hours, rules):
        # A real track is seen again close to its seed, which removes most chance pairs early.
        near = [c for c in order[max(rank[j]-4, 0):rank[k]+5] if c not in (j, k)]
        for cut in range(0, len(start), BATCH):
            part = slice(cut, cut+BATCH)
            s, w, v = start[part], when[part], speed[part]
            alive = (follow(s, w, v, points, trees, hours, radius, near) >= 0).sum(1) >= min(3, len(near))
            if alive.any():
                hit = follow(s[alive], w[alive], v[alive], points, trees, hours, radius, range(len(hours)))
                good += [row for row in hit if (row >= 0).sum() >= need//2+1]
    tracks, low_high = [], rules['rate_arcsec_per_hour']
    for row in {tuple(row) for row in good}:
        track = np.array(row)
        for _ in range(4):
            place, middle, speed, rms = fit(track, points, hours)
            again = follow(place[None], np.array([middle]), speed[None], points, trees, hours, radius, range(len(hours)))[0]
            if (again == track).all() or (again >= 0).sum() < 2:
                break
            track = again
        used = np.flatnonzero(track >= 0)
        if len(used) < need:
            continue
        place, middle, speed, rms = fit(track, points, hours)
        rate, span = float(np.hypot(*speed)), float(np.ptp(hours[used]))
        inside = (hours >= hours[used].min()) & (hours <= hours[used].max())
        possible = int(on_detector(place+speed*(hours[inside]-middle)[:, None]).sum())
        if low_high[0] <= rate <= low_high[1] and span >= rules['min_span_hours'] and rms <= rules['max_rms_arcsec'] \
                and len(used) >= rules['min_share_of_exposures']*max(possible, 1):
            tracks.append(dict(track=track, place=place, middle=middle, speed=speed, rate=rate, rms=rms, span=span,
                               detections=len(used), possible=max(possible, len(used))))
    tracks.sort(key=lambda row: (-row['detections'], row['rms'], row['place'][0]))
    kept, taken = [], set()
    for row in tracks:
        members = {(j, int(i)) for j, i in enumerate(row['track']) if i >= 0}
        # Two tracks that share a third of their detections are one object.
        if len(members & taken) <= len(members)/3:
            kept.append(row)
            taken |= members
    return kept


def detector_map(catalog, points):
    """Linear map from the plane to detector pixels."""
    A = np.c_[np.ones(len(points)), points]
    return np.linalg.lstsq(A, np.c_[catalog['x_centroid'], catalog['y_centroid']], rcond=None)[0]


def trail(row, catalogs, index, exposure_hours, rules):
    """Median catalog size and angle against the trail the speed predicts."""
    length = row['rate']*exposure_hours
    if length < rules['trail_checked_above_arcsec']:
        return dict(trail_check='too slow')
    used = [(j, index[j][i]) for j, i in enumerate(row['track']) if i >= 0]
    major = np.median([catalogs[j]['semimajor'][i] for j, i in used])      # arcsec, one standard deviation
    expected = np.sqrt(.06**2+length**2/12)
    angle = np.degrees(np.arctan2(row['speed'][0], row['speed'][1]))
    off = np.array([(catalogs[j]['orientation_sky'][i]-angle+90) % 180-90 for j, i in used])
    off = float(np.median(np.abs(off)))
    low, high = rules['trail_length_ratio']
    agrees = low <= major/expected <= high and off <= rules['trail_angle_deg']
    return dict(trail_ratio=round(float(major/expected), 2), trail_angle_off_deg=round(off, 1),
                trail_check='agrees' if agrees else 'disagrees')


def deproject(point, centre):
    """Sky position of a tangent-plane offset in arcsec."""
    x, y = np.radians(np.asarray(point)/3600)
    d0 = np.radians(centre[1])
    depth = np.hypot(np.cos(d0)-y*np.sin(d0), x)
    return float((centre[0]+np.degrees(np.arctan2(x, np.cos(d0)-y*np.sin(d0)))) % 360), \
        float(np.degrees(np.arctan2(np.sin(d0)+y*np.cos(d0), depth)))


def plant(points, hours, rules, rng, half):
    """Add made-up objects to the leftovers. Returns the new lists and the members of each object."""
    low, high = np.log(rules['rate_arcsec_per_hour'])
    extra, members, speeds = [[] for _ in points], [], []
    middle = hours.mean()
    for _ in range(rules['planted_per_round']):
        rate, angle = np.exp(rng.uniform(low, high)), rng.uniform(0, 2*np.pi)
        speed, place = rate*np.array([np.sin(angle), np.cos(angle)]), rng.uniform(-half, half, 2)
        mine = set()
        for j, hour in enumerate(hours):
            spot = place+speed*(hour-middle)+rng.normal(0, rules['planted_position_noise_arcsec'], 2)
            if rng.random() < rules['planted_detection_chance'] and np.abs(spot).max() < half:
                mine.add((j, len(points[j])+len(extra[j])))
                extra[j].append(spot)
        members.append(mine)
        speeds.append(rate)
    mixed = [np.concatenate([p, np.array(e).reshape(-1, 2)]) for p, e in zip(points, extra, strict=True)]
    return mixed, members, np.array(speeds)


def linking_test(points, hours, rules, rng, on_detector, half):
    """Share of made-up objects found again, by speed."""
    bins, tries = (3, 10, 30, 60, 120), []
    for _ in range(rules['planted_rounds']):
        mixed, members, speeds = plant(points, hours, rules, rng, half)
        tracks = [{(j, int(i)) for j, i in enumerate(row['track']) if i >= 0} for row in link(mixed, hours, rules, on_detector)]
        for mine, rate in zip(members, speeds, strict=True):
            if len(mine) >= rules['min_detections']:
                tries.append((rate, any(len(mine & track) >= .7*len(track) for track in tracks)))
    rows = []
    for low, high in zip(bins, bins[1:]):
        hits = [found for rate, found in tries if low <= rate < high]
        rows.append(dict(rate_arcsec_per_hour=f'{low}-{high}', planted=len(hits), recovered=int(sum(hits)),
                         share=round(sum(hits)/len(hits), 3) if hits else None))
    return rows


def describe(row, catalogs, index, centre, times, exposure_hours, rules):
    used = [(j, index[j][i]) for j, i in enumerate(row['track']) if i >= 0]
    flux = np.array([catalogs[j]['segment_flux'][i] for j, i in used])
    ra, dec = deproject(row['place'], centre)
    first, last = used[0], used[-1]
    return dict(
        name=f'M{ra:.5f}{dec:+.5f}', ra_deg=round(ra, 6), dec_deg=round(dec, 6), time_mjd=round(times[0]+row['middle']/24, 6),
        rate_arcsec_per_hour=round(row['rate'], 3), angle_deg=round(float(np.degrees(np.arctan2(*row['speed'])) % 360), 2),
        detections=row['detections'], exposures_possible=row['possible'], span_hours=round(row['span'], 2),
        rms_arcsec=round(row['rms'], 3), magnitude=round(float(AB_ZERO-2.5*np.log10(np.median(flux))), 2),
        magnitude_scatter=round(float(1.0857*1.4826*np.median(np.abs(flux/np.median(flux)-1))), 2),
        x_first=round(catalogs[first[0]]['x_centroid'][first[1]], 1), y_first=round(catalogs[first[0]]['y_centroid'][first[1]], 1),
        x_last=round(catalogs[last[0]]['x_centroid'][last[1]], 1), y_last=round(catalogs[last[0]]['y_centroid'][last[1]], 1),
        **trail(row, catalogs, index, exposure_hours, rules))


def main():
    if not network_disabled():
        raise SystemExit('Run this search in the offline container')
    started, batch, out = time.time(), os.environ['BATCH'], Path('result')
    out.mkdir()
    rules, name = load_rules(), os.environ['DATASETS'].strip()
    dataset, exposures = verified_exposures(f'configs/datasets/{name}.json', f'/data/{name}/cat')
    exposures.sort(key=lambda row: row['t_min'])
    require_still(exposures)
    if len(exposures) < rules['min_detections']:
        raise ValueError('Too few exposures for this search')
    rng = np.random.default_rng(rules['seed'])
    catalogs = [read_catalog(row['path'], rules) for row in exposures]
    times = np.array([row['t_min']+.5*row['exptime']/86400 for row in exposures])
    hours = 24*(times-times[0])
    centre, plane = align(catalogs)
    moving = leftovers(plane, rules)
    points, index = [p[m] for p, m in zip(plane, moving, strict=True)], [np.flatnonzero(m) for m in moving]
    mapping, edge = detector_map(catalogs[0], plane[0]), rules['edge_px']

    def on_detector(place):
        xy = np.c_[np.ones(len(place)), place]@mapping
        return ((xy > edge) & (xy < SIZE-edge)).all(1)

    tracks = link(points, hours, rules, on_detector)
    print(f'{sum(map(len, points))} leftovers, {len(tracks)} tracks, {time.time()-started:.0f} s', flush=True)
    chance = [len(link(points, rng.permutation(hours), rules, on_detector)) for _ in range(rules['shuffles'])]
    half = float(np.median(np.abs(plane[0]).max(0)))*.95
    planted = linking_test(points, hours, rules, rng, on_detector, half)
    expected = float(np.mean(chance))
    powered = expected <= rules['max_expected_false']
    rows = [dict(describe(row, catalogs, index, centre, times, exposures[0]['exptime']/3600, rules),
                 grade='MOVING_CANDIDATE' if powered else 'UNGRADED') for row in tracks]
    write_table(out/'tracks.csv', rows, COLUMNS)
    detections = [dict(name=row['name'], exposure=exposures[j]['obs_id'], time_mjd=round(times[j], 7),
                       ra_deg=round(catalogs[j]['ra_centroid'][index[j][i]], 7), dec_deg=round(catalogs[j]['dec_centroid'][index[j][i]], 7),
                       x=round(catalogs[j]['x_centroid'][index[j][i]], 2), y=round(catalogs[j]['y_centroid'][index[j][i]], 2),
                       flux_njy=round(catalogs[j]['segment_flux'][index[j][i]], 2))
                  for row, track in zip(rows, tracks, strict=True) for j, i in enumerate(track['track']) if i >= 0]
    write_table(out/'detections.csv', detections, ('name', 'exposure', 'time_mjd', 'ra_deg', 'dec_deg', 'x', 'y', 'flux_njy'))
    summary = dict(
        batch=batch, image=os.environ['IMAGE'], code=code_version(), status='EXPLORATORY', dataset=name, exposures_sha256=dataset['exposures_sha256'],
        rules_version=rules['version'], rules_sha256=file_sha256(RULES), exposures=len(exposures),
        detections=int(sum(len(c['ra_centroid']) for c in catalogs)), leftovers=int(sum(map(len, points))),
        tracks=len(tracks), expected_false_tracks=round(expected, 3), shuffled_track_counts=chance,
        stages=dict(M0='PASS', M1='PASS', M2=('PASS' if rows else 'NO_CANDIDATES') if powered else 'UNDERPOWERED',
                    M3='NOT_RUN', M4='NOT_RUN', M5='NOT_RUN'),
        planted_objects=planted, wall_seconds=round(time.time()-started, 1),
        peak_rss_mib=round(resource.getrusage(resource.RUSAGE_SELF).ru_maxrss/1024, 1))
    (out/'summary.json').write_text(json.dumps(summary, indent=1, allow_nan=False)+'\n')
    write_sha256sums(out)
    print(json.dumps(summary, indent=1))


if __name__ == '__main__':
    main()
