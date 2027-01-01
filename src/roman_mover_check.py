"""Look for frozen tracks in catalogs that the search never read.

The expected place of each object comes only from the earlier track. Detections near it
are fitted as a new straight line, which must agree in place, speed and direction.
"""
import json
import os
import time
from pathlib import Path

import numpy as np

from code_version import code_version
from progress import file_sha256, network_disabled, write_sha256sums
from roman_catalog_photometry import project, verified_exposures
from roman_few_visit import write_table
from roman_movers import SIZE, align, describe, detector_map, leftovers, link, load_rules, read_catalog, require_still

MAX_PLACE = 2.                # arcsec at the middle of the new series
MAX_SPEED = .1                # share of the frozen speed
DECOYS = 200
COLUMNS = ('name', 'dataset', 'hours_later', 'expected_exposures', 'detections', 'place_off_arcsec', 'speed_off_percent',
           'rms_arcsec', 'magnitude', 'result')


def expected(track, times, centre):
    """Plane position of a frozen track at given times, in the plane around `centre`."""
    start = project([track['ra_deg']], [track['dec_deg']], centre)[0]
    angle = np.radians(track['angle_deg'])
    speed = track['rate_arcsec_per_hour']*np.array([np.sin(angle), np.cos(angle)])
    return start+speed*(24*(times-track['time_mjd']))[:, None], speed


def agree(place, speed, tracks, hours):
    """The new track closest to the expected place, if place and speed both agree."""
    best = None
    for row in tracks:
        here = row['place']+row['speed']*(hours.mean()-row['middle'])
        off, slip = float(np.hypot(*(here-place))), float(np.hypot(*(row['speed']-speed))/np.hypot(*speed))
        if off <= MAX_PLACE and slip <= MAX_SPEED and (best is None or off < best[1]):
            best = row, off, slip
    return best


def main():
    if not network_disabled():
        raise SystemExit('Run this check in the offline container')
    started, out, rules = time.time(), Path('result'), load_rules()
    out.mkdir()
    frozen = json.loads(Path(os.environ['TRACKS']).read_text())
    rng, rows, chance = np.random.default_rng(rules['seed']), [], {}
    for name in os.environ['DATASETS'].split():
        dataset, exposures = verified_exposures(f'configs/datasets/{name}.json', f'/data/{name}/cat')
        if dataset['exposures_sha256'] == frozen['exposures_sha256']:
            raise ValueError('These are the exposures the tracks were found in')
        exposures.sort(key=lambda row: row['t_min'])
        require_still(exposures)
        catalogs = [read_catalog(row['path'], rules) for row in exposures]
        times = np.array([row['t_min']+.5*row['exptime']/86400 for row in exposures])
        hours = 24*(times-times[0])
        centre, plane = align(catalogs)
        moving = leftovers(plane, rules)
        points, index = [p[m] for p, m in zip(plane, moving, strict=True)], [np.flatnonzero(m) for m in moving]
        mapping = detector_map(catalogs[0], plane[0])

        def on_detector(place, mapping=mapping):
            xy = np.c_[np.ones(len(place)), place]@mapping
            return ((xy > rules['edge_px']) & (xy < SIZE-rules['edge_px'])).all(1)

        tracks = link(points, hours, rules, on_detector)
        half = float(np.median(np.abs(plane[0]).max(0)))
        hits = 0
        for track in frozen['tracks']:
            path, speed = expected(track, times, centre)
            inside, middle = int(on_detector(path).sum()), path.mean(0)
            row = dict(name=track['name'], dataset=name, hours_later=round(24*float(times.mean()-track['time_mjd']), 1),
                       expected_exposures=inside)
            found = agree(middle, speed, tracks, hours)
            if inside < rules['min_detections']:
                row['result'] = 'LEFT_THE_FIELD'
            elif found is None:
                row['result'] = 'NOT_SEEN'
            else:
                new, off, slip = found
                seen = describe(new, catalogs, index, centre, times, exposures[0]['exptime']/3600, rules)
                row.update(detections=new['detections'], place_off_arcsec=round(off, 2), speed_off_percent=round(100*slip, 1),
                           rms_arcsec=round(new['rms'], 3), magnitude=seen['magnitude'], result='SEEN_AGAIN')
            rows.append(row)
            # Chance agreement: the same speed placed anywhere else on the detector.
            hits += sum(agree(rng.uniform(-half, half, 2), speed, tracks, hours) is not None for _ in range(DECOYS))
        chance[name] = dict(tracks_found=len(tracks), chance_match=round(hits/(DECOYS*len(frozen['tracks'])), 5))
    write_table(out/'seen_again.csv', rows, COLUMNS)
    summary = dict(batch=os.environ['BATCH'], image=os.environ['IMAGE'], code=code_version(), status='EXPLORATORY',
                   tracks_sha256=file_sha256(Path(os.environ['TRACKS'])), datasets=chance,
                   results={f"{row['name']} {row['dataset']}": row['result'] for row in rows},
                   wall_seconds=round(time.time()-started, 1))
    (out/'summary.json').write_text(json.dumps(summary, indent=1, allow_nan=False)+'\n')
    write_sha256sums(out)
    print(json.dumps(summary, indent=1))


if __name__ == '__main__':
    main()
