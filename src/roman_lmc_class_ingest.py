"""Build the canonical Roman time-series archive and freeze chronological splits."""
from collections import defaultdict
import hashlib
import json
import os
from pathlib import Path
import sqlite3

from astropy.time import Time
from astropy.utils import iers
import numpy as np
from scipy.spatial import cKDTree

from roman_lmc_class_io import csv_output, write_json
from roman_lmc_class_search import PATCH, LONG, OUT, get_field
from roman_lmc_confirmation import archived
from roman_lmc_discovery_pixels import save_npz
from roman_lmc_stellar_search import detector_curves, dataset_clock, METADATA, PREVIOUS
import roman_verification_archive as timing


RADIUS = 2*np.sin(np.deg2rad(.25/3600)/2)
SEED = 20261213
GUARD_HOURS = .5
JD_ZERO = 2461374.5
A4 = os.environ.get('ROMAN_CLASS_VARIANT') == 'a4'
A3 = A4 or os.environ.get('ROMAN_CLASS_VARIANT') == 'a3'
A2 = A3 or os.environ.get('ROMAN_CLASS_VARIANT') == 'a2'


def unit_vectors(sky):
    ra, dec = np.deg2rad(sky).T
    return np.column_stack((np.cos(dec)*np.cos(ra), np.cos(dec)*np.sin(ra), np.sin(dec)))


def sky_groups(keys, positions):
    """Deterministic complete-link merges within the frozen angular tolerance."""
    order = sorted(range(len(keys)), key=keys.__getitem__)
    vectors = unit_vectors(positions[order])
    pairs = cKDTree(vectors).query_pairs(RADIUS, output_type='ndarray')
    distances = np.linalg.norm(vectors[pairs[:, 0]]-vectors[pairs[:, 1]], axis=1)
    priorities = np.lexsort((pairs[:, 1], pairs[:, 0], distances))
    parent = list(range(len(order)))
    groups = {i: [i] for i in parent}
    for a,b in pairs[priorities]:
        p,q = sorted((parent[a],parent[b]))
        if p == q:
            continue
        left, right = groups[p], groups[q]
        if not np.all(np.linalg.norm(vectors[left, None]-vectors[None, right], axis=2) <= RADIUS):
            continue
        for j in right:
            parent[j] = p
        groups[p] = sorted(left+groups.pop(q))
    return [[order[i] for i in group] for _,group in sorted(groups.items())]


def split_hours(t, *, a2=False):
    """Use visit geometry and valid-pixel support alone to assign memberships."""
    arms = np.full(len(t), -1, dtype=np.int8)
    if len(t) < 24:
        return arms, 'too_few_total_visits'
    boundaries = np.flatnonzero(np.diff(t) > (24. if a2 else 6.))
    span = t[-1]-t[0]
    guard = .25 if a2 and span<6. else GUARD_HOURS
    if len(boundaries):
        edge = boundaries[0]+1
        arms[:edge], arms[edge:] = 0, 1
        rule = 'separate_epochs'
    elif a2 and span<6.:
        center = t[0]+.5*span
        arms[t <= center-.5*guard] = 0
        arms[t >= center+.5*guard] = 1
        rule = 'SHORT_PATCH'
    else:
        cutoff = t[0]+.60*(t[-1]-t[0])
        arms[t <= cutoff] = 0
        arms[t >= cutoff+GUARD_HOURS] = 1
        rule = 'contiguous_60pct'
    if min(np.count_nonzero(arms==0), np.count_nonzero(arms==1)) < 12:
        return arms, 'too_few_visits_in_split'
    assert t[arms==0].max()+guard <= t[arms==1].min()+1e-10
    return arms, rule


def clock_arrays(visits):
    iers.conf.auto_download = False
    timing.clock = {r['visit']:r for r in timing.rows(archived(timing.CLOCK/'clock.csv'))}
    staged = timing.STAGED_STATES
    archived(staged, staged.parents[1]/'SHA256SUMS')
    states = [timing.spacecraft(v, timing.clock[v]['sha256']) for v in visits]
    mid = Time([timing.clock[v]['mid_utc'] for v in visits], format='isot', scale='utc')
    epoch = Time([float(s[0]) for s in states], format='mjd', scale='utc')
    dt = (mid-epoch).sec
    if np.max(abs(dt)) >= 300:
        raise ValueError('Spacecraft state cannot be transported to an exposure midpoint')
    position = np.array([s[1] for s in states])+np.array([s[2] for s in states])*dt[:,None]
    return ((mid.tdb.jd1-JD_ZERO)+mid.tdb.jd2)*24, position/(299792.458*3600)


def read_fields():
    clock = dataset_clock(METADATA)
    for label in (*PATCH, *LONG):
        c = detector_curves(label, clock) if label in ('WFI01','WFI02','WFI03') else get_field(label)
        if label in PATCH:
            with np.load(PREVIOUS/f'{label}_pixels.npz') as note:
                if not np.array_equal(c.visits, note['visit']):
                    raise ValueError(f'Native quality-mask visit mismatch for {label}')
                bad = note['flags'][:,c.sources] != 0
                c.flux[bad] = np.nan
                c.error[bad] = np.nan
        if label == 'WFI09':
            lookup = {source:i for i,source in enumerate(c.sources)}
            c.flux[:] = np.nan
            c.error[:] = np.nan
            seen = set()
            for role in ('develop','holdout'):
                with np.load(archived(Path(f'/followup/{role}_flux.npz'))) as f:
                    if not np.array_equal(c.visits, f['visits']) or seen.intersection(f['source']):
                        raise ValueError('WFI09 archive cohort or visit parity changed')
                    seen.update(f['source'])
                    ix = [lookup[s] for s in f['source']]
                    rates = f['rates'][list(f['arms']).index('wcs')]
                    c.flux[:,ix], c.error[:,ix] = rates[:,0], rates[:,1]
        yield c


def normalize(flux, errors, arm, field_index, times):
    # Per-extraction zero points are trained on discovery. An extraction with
    # no discovery coverage has an independent holdout intercept only.
    relative, uncertainty = flux.copy(), errors.copy()
    epoch = np.r_[0, np.cumsum(np.diff(times)>6.)]
    for k in np.unique(field_index):
        for block in np.unique(epoch[field_index==k]):
            group = (field_index==k)&(epoch==block)
            support = group&(arm==0)
            base = np.median(flux[support]) if support.any() else np.median(flux[group])
            if base <= 0 or not np.isfinite(base):
                return None
            relative[group] = flux[group]/base-1
            uncertainty[group] = errors[group]/base
    return relative, uncertainty


def ingest(record):
    fields = list(read_fields())
    names = [c.field for c in fields]
    # Longest independently extracted series wins overlapping visits in a
    # provenance group. A DQ-masked row cannot displace a usable extraction.
    preference = sorted(range(len(fields)), key=lambda i:(-len(fields[i].visits), names[i]))
    priority = {i:j for j,i in enumerate(preference)}
    member = [(i,j) for i,c in enumerate(fields) for j in range(len(c.sources))]
    keys = [(names[i],str(fields[i].sources[j])) for i,j in member]
    positions = np.array([fields[i].sky[j] for i,j in member], dtype=float)
    if not np.isfinite(positions).all() or len(keys)!=len(set(keys)):
        raise ValueError('Invalid or duplicate source identity in the input archive')
    visits = sorted({str(v) for c in fields for v in c.visits})
    midpoint, place = clock_arrays(visits)
    lookup = {v:i for i,v in enumerate(visits)}
    field_rows = [np.array([lookup[v] for v in c.visits]) for c in fields]
    maps, states, excluded, freeze = [], [], [], []
    columns = defaultdict(list)
    offsets = [0]
    groups = sky_groups(keys, positions)
    for index,group in enumerate(groups):
        uid = 'S'+hashlib.sha256(json.dumps(sorted(keys[k] for k in group)).encode()).hexdigest()[:16]
        raid, dec = positions[group[0]]
        mer = sorted((member[k] for k in group), key=lambda pair:(priority[pair[0]],pair[1]))
        for k in group:
            maps.append(dict(star_uid=uid,field=keys[k][0],source=keys[k][1],ra_deg=positions[k,0],dec_deg=positions[k,1]))
        vi, flux, err, provenance, provenance_sources = [], [], [], [], []
        for i,j in mer:
            data = fields[i]
            y,e = data.flux[:,j],data.error[:,j]
            good = np.isfinite(y)&np.isfinite(e)&(e>0)
            vi.extend(field_rows[i][good]); flux.extend(y[good]); err.extend(e[good])
            provenance.extend([i]*int(good.sum()))
            provenance_sources.extend([int(data.sources[j])]*int(good.sum()))
        idx, first = np.unique(np.asarray(vi,dtype=int), return_index=True)
        bjd = midpoint[idx]+place[idx]@unit_vectors(np.array([[raid,dec]]))[0]
        sort = np.argsort(bjd,kind='stable')
        bjd, idx, first = bjd[sort], idx[sort], first[sort]
        arm, rule = split_hours(bjd, a2=A2)
        states.append(dict(star_uid=uid,ra_deg=raid,dec_deg=dec,visits=len(idx),rule=rule))
        if rule.startswith('too_few'):
            excluded.append(dict(star_uid=uid,reason=rule,total=len(idx),discovery=int((arm==0).sum()),holdout=int((arm==1).sum())))
            offsets.append(offsets[-1]); continue
        ids = np.asarray(visits)[idx]
        assert len(ids)==len(set(ids)) and set(ids[arm==0]).isdisjoint(ids[arm==1])
        guard = .25 if rule=='SHORT_PATCH' else GUARD_HOURS
        assert bjd[arm==0].max()+guard<=bjd[arm==1].min()+1e-10
        digest = hashlib.sha256(json.dumps([ids[arm==0].tolist(),ids[arm==1].tolist()]).encode()).hexdigest()
        prov = np.asarray(provenance)[first]
        normalized = normalize(np.asarray(flux)[first], np.asarray(err)[first], arm, prov, bjd)
        if normalized is None:
            reason = 'nonpositive_extraction_zero_point'
            states[-1]['rule'] = reason
            excluded.append(dict(star_uid=uid,reason=reason,total=len(idx),discovery=int((arm==0).sum()),holdout=int((arm==1).sum())))
            offsets.append(offsets[-1]); continue
        values, sigma = normalized
        freeze.append((uid,rule,int((arm==0).sum()),int((arm==1).sum()),
                       float(bjd[arm==0].max()),float(bjd[arm==1].min()),digest))
        for key, data in dict(visit=idx, t=bjd, arm=arm, y=values, error=sigma, field=prov,
                              source=np.asarray(provenance_sources)[first]).items():
            columns[key].append(data)
        offsets.append(offsets[-1]+len(idx))
    with sqlite3.connect(OUT/'progress.sqlite3') as db:
        db.execute('CREATE TABLE split_freeze (star_uid TEXT PRIMARY KEY, rule TEXT, discovery INTEGER, holdout INTEGER, '
                   'last_discovery_bjd_hours REAL, first_holdout_bjd_hours REAL, visit_lists_sha256 TEXT)')
        db.executemany('INSERT INTO split_freeze VALUES (?,?,?,?,?,?,?)',freeze)
    merged = {(r['field'],r['source']):r['star_uid'] for r in maps}
    if merged['wfi09-development','5025'] != merged['WFI09','180283']:
        raise ValueError('Required development 5025 / WFI09-180283 merge failed')
    save_npz(OUT/'canonical.npz',offsets=np.array(offsets),visits=np.array(visits),fields=np.array(names),
             **{k:np.concatenate(values) for k,values in columns.items()})
    csv_output(OUT/'star_provenance.csv',maps,fields=('star_uid','field','source','ra_deg','dec_deg'))
    csv_output(OUT/'excluded.csv',excluded,fields=('star_uid','reason','total','discovery','holdout'))
    summary = dict(series=len(member), unique_stars=len(groups), eligible=len(freeze), excluded=len(excluded),
                   measurements=offsets[-1], known_merge_uid=merged['WFI09','180283'], jd_zero=JD_ZERO,
                   time_scale='BJD_TDB', guard_minutes=30)
    if A2:
        summary.update(sprint='A3' if A3 else 'A2', short_patch_guard_minutes=15,
                       short_patch_eligible=sum(row['rule']=='SHORT_PATCH' for row in states))
    write_json(OUT/'ingest.json',dict(**summary, stars=states))
    record('canonical_splits', 'succeeded', **summary)
