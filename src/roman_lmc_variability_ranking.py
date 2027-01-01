"""Exploratory variability ranking of the archived Dataset M light curves.

Orders every star with enough measurements by how strongly it varies, whatever
the shape. It runs beside the production gate and changes nothing in it: no
threshold, tier, receipt or holdout is touched, and a high rank is a reason to
inspect a star, not a detection.
"""
import argparse
import csv
import json
import os
import resource
import sqlite3
import time
from collections import Counter
from contextlib import closing
from pathlib import Path

import numpy as np

from code_version import code_version
from progress import (file_sha256, network_disabled, parse_sha256sums, progress_run,
                      require_checkpointed_sqlite, write_sha256sums)

BASE = Path('outputs')
FIELD = BASE/'roman-lmc-class-search/20261213T174013Z'
GATE = BASE/'roman-lmc-class-search/20261213T192505Z'
DISCOVERY = BASE/'roman-lmc-discovery'
SPRINT1 = BASE/'roman-verification/20261218T092605Z-sprint1'
SEALS = {FIELD: '1bf2068bbe0e261c02df1d5974a27644ce642fe1bdb18b06428afbe0ee65147e',
         GATE: '1ad525def12a644bdfad4c95242582f49eb4bc81eeab98d5d8843e570ff9beea',
         DISCOVERY: '4ac63970c85ebf2459b966eb46296d43e7625a225362ea28bd4a193c561ec175',
         SPRINT1: 'ca4ccfb5d3721b0252d9d2508e6642e6e917ddf76f10d293ac508564d6b6c696'}

SEED = 20261222
MIN_POINTS = 40
MIN_EPOCH_POINTS = 10
ADJACENT_HOURS = 5/60
EPOCH_GAP_HOURS = 24.
NOISE_FLOOR = .001            # same fractional floor as the production scorer
CLIP = 50.
PERIODS = (.45, 12.)          # hours
OVERSAMPLE = 4
BLOCK_HOURS = .5
SHUFFLES = 99
MIN_BLOCKS = 6                # fewer half-hour blocks have too few orderings for a 1% test
STRUCTURED_P = .01
REVIEW_SHARE = .01
CUTS = (.005, .01, .02)
TREND_CORRELATION = .5
BLEND_ARCSEC, BLEND_CORRELATION = 2., .5
REVIEWED = {'wfi01-cadence-264': 'Sprint 5', 'WFI09-171961': 'Sprint 5'}
SHAPES = ('sine', 'sawtooth', 'eclipses', 'single dip')


def positive_range(low, high, kind=float):
    def parse(text):
        value = kind(text)
        if not low <= value <= high:
            raise argparse.ArgumentTypeError(f'{text} is outside {low} to {high}')
        return value
    return parse


def configure(argv=None):
    """Exploratory settings. The defaults are the published run; other values are recorded in the summary."""
    global PERIODS, MIN_POINTS, REVIEW_SHARE, CUTS, TREND_CORRELATION, SEED
    parser = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    parser.add_argument('--min-period-h', type=positive_range(.2, 6.), default=PERIODS[0])
    parser.add_argument('--max-period-h', type=positive_range(1., 48.), default=PERIODS[1])
    parser.add_argument('--min-points', type=positive_range(24, 400, int), default=MIN_POINTS)
    parser.add_argument('--review-percent', type=positive_range(.1, 5.), default=100*REVIEW_SHARE)
    parser.add_argument('--max-shared-trend', type=positive_range(.1, 1.), default=TREND_CORRELATION)
    parser.add_argument('--seed', type=positive_range(0, 2**31-1, int), default=SEED)
    defaults = vars(parser.parse_args([]))
    chosen = parser.parse_args(argv)
    if chosen.min_period_h*1.5 > chosen.max_period_h:
        parser.error('--max-period-h must be at least 1.5 times --min-period-h')
    PERIODS = (chosen.min_period_h, chosen.max_period_h)
    MIN_POINTS, SEED, TREND_CORRELATION = chosen.min_points, chosen.seed, chosen.max_shared_trend
    REVIEW_SHARE = round(chosen.review_percent/100, 6)
    CUTS = tuple(sorted({*CUTS, REVIEW_SHARE}))
    return dict(values=vars(chosen), changed=sorted(k for k, v in vars(chosen).items() if v != defaults[k]))


def mad(y):
    return float(1.4826*np.median(np.abs(y-np.median(y))))


def standardize(t, y):
    """Remove each epoch's level and divide by adjacent-frame noise."""
    epoch = np.r_[0, np.cumsum(np.diff(t) > EPOCH_GAP_HOURS)]
    y = y.astype(float).copy()
    for k in range(epoch[-1]+1):
        y[epoch == k] -= np.median(y[epoch == k])
    step = np.diff(y)[np.diff(t) <= ADJACENT_HOURS]
    if len(step) < 8:
        return None
    q = np.clip(y/max(mad(step)/np.sqrt(2), NOISE_FLOOR), -CLIP, CLIP)
    noise = np.mean(np.diff(q)[np.diff(t) <= ADJACENT_HOURS]**2)/2
    for k in range(epoch[-1]+1):
        q[epoch == k] -= q[epoch == k].mean()
    return q, float(np.log((q.var()+1e-9)/(noise+1e-9)))


def frequencies(t, epoch):
    span = max(np.ptp(t[epoch == k]) for k in np.unique(epoch))
    low, high = 1/PERIODS[1], 1/PERIODS[0]
    return np.linspace(low, high, max(40, int(np.ceil((high-low)*span*OVERSAMPLE))+1))


def sinusoid_scores(t, epoch, Q, W, f):
    """Best sinusoid S/N per star, with a free level, phase and amplitude in every epoch.

    Q holds standardized flux (stars x visits, zero where missing) and W the
    0/1 mask. The frequency grid resolves one epoch, not the gap between two, so
    a phase shared across the gap would cancel real signals. A sinusoid that a
    short series cannot separate from a constant is damped, so long trial
    periods act as a trend test on short coverage.
    """
    power = np.zeros((len(f), len(Q)))
    for k in np.unique(epoch):
        m = epoch == k
        q, w = Q[:, m].T, W[:, m].T
        n = w.sum(0)
        used = n >= MIN_EPOCH_POINTS
        n = np.maximum(n, 1)
        C, S = np.cos(2*np.pi*f[:, None]*t[m]), np.sin(2*np.pi*f[:, None]*t[m])
        c, s, mean = C@w, S@w, q.sum(0)/n
        a, b = C@q-c*mean, S@q-s*mean
        cc, ss, cs = (C*C)@w-c*c/n, (S*S)@w-s*s/n, (C*S)@w-c*s/n
        det = np.maximum(cc*ss-cs*cs, 1e-2*cc*ss+1e-9)
        power += used*(ss*a*a-2*cs*a*b+cc*b*b)/det
    best = np.argmax(power, axis=0)
    return np.sqrt(np.maximum(power[best, np.arange(len(Q))], 0)), 1/f[best]


def block_order(t, epoch, rng):
    """Visit order after shuffling half-hour blocks inside each epoch, the same for every star."""
    order = []
    for k in np.unique(epoch):
        rows = np.flatnonzero(epoch == k)
        blocks = np.split(rows, np.flatnonzero(np.diff(np.floor(t[rows]/BLOCK_HOURS)))+1)
        order += [blocks[i] for i in rng.permutation(len(blocks))]
    return np.concatenate(order)


def chance_structured(null, limit):
    """Stars expected to pass the score cut and the shuffle test by luck.

    Each shuffle takes a turn as the observed series and must beat all the others.
    """
    top = np.sort(null, axis=1)[:, -2:]
    return float(np.sum((top[:, 1] > top[:, 0]) & (top[:, 1] > limit))/null.shape[1])


def correlation(Q, W, other):
    """Correlation of each star with one shared series over that star's own visits."""
    n = np.maximum(W.sum(1), 1)
    x, y = W@other/n, Q.sum(1)/n
    cov = Q@other/n-x*y
    scale = np.sqrt(np.maximum((W@other**2/n-x*x)*((Q*Q).sum(1)/n-y*y), 1e-18))
    return cov/scale


def inject(t, rng):
    """One relative signal of random shape, size and period."""
    shape = int(rng.choice(4, p=(.4, .2, .2, .2)))
    size = float(np.exp(rng.uniform(np.log(.005), np.log(.3))))
    low, high = (8., 18.) if SHAPES[shape] == 'sawtooth' else (.6, 12.)
    period = float(np.exp(rng.uniform(np.log(low), np.log(high))))
    x = ((t-t[0])/period+rng.random()) % 1
    if SHAPES[shape] == 'sine':
        s = size*np.sin(2*np.pi*x)
    elif SHAPES[shape] == 'sawtooth':
        s = size*np.where(x < .15, x/.15, 1-(x-.15)/.85)
    elif SHAPES[shape] == 'eclipses':
        s = -size*(np.exp(-.5*(np.minimum(x, 1-x)/.06)**2)+.7*np.exp(-.5*((x-.5)/.06)**2))
    else:
        s = -size*np.exp(-.5*((t-rng.choice(t))/rng.uniform(.1, .6))**2)
    return s, shape, size


def stack(series, visits, column):
    """Turn (visit labels, values) pairs into value and mask matrices."""
    Q, W = np.zeros((len(series), len(visits))), np.zeros((len(series), len(visits)))
    for row, (v, q) in enumerate(series):
        where = column[v]
        Q[row, where], W[row, where] = q, 1.
    return Q, W


def rank_field(stars, rng, shuffles=SHUFFLES):
    """Score every star of one field. Each star is a dict with t, v, y and arm arrays."""
    kept, plain, planted = [], [], []
    for star in stars:
        base = standardize(star['t'], star['y'])
        if base is None:
            continue
        signal, shape, size = inject(star['t'], rng)
        altered = standardize(star['t'], (1+star['y'])*(1+signal)-1)
        if altered is None:
            continue
        kept.append(dict(star=star, excess=base[1], shape=shape, size=size))
        plain.append((star['v'], base[0]))
        planted.append((star['v'], altered[0]))
    if not kept:
        return []
    visits = np.unique(np.concatenate([v for v, _ in plain]))
    column = np.full(visits.max()+1, -1)
    column[visits] = np.arange(len(visits))
    clock, count = np.zeros(len(visits)), np.zeros(len(visits))
    for row in kept:
        np.add.at(clock, column[row['star']['v']], row['star']['t'])
        np.add.at(count, column[row['star']['v']], 1)
    clock /= count                 # barycentric times differ by well under a second here
    order = np.argsort(clock)
    visits, t = visits[order], clock[order]
    column[visits] = np.arange(len(visits))
    epoch = np.r_[0, np.cumsum(np.diff(t) > EPOCH_GAP_HOURS)]
    f = frequencies(t, epoch)
    Q, W = stack(plain, visits, column)
    score, period = sinusoid_scores(t, epoch, Q, W, f)
    injected, _ = sinusoid_scores(t, epoch, *stack(planted, visits, column), f)
    arms = []
    for arm in (0, 1):
        M = np.zeros_like(W)
        for row, entry in enumerate(kept):
            M[row, column[entry['star']['v'][entry['star']['arm'] == arm]]] = 1.
        arms.append(sinusoid_scores(t, epoch, Q*M, M, f)[0])
    beaten, null = np.zeros(len(kept)), []
    for _ in range(shuffles):
        move = block_order(t, epoch, rng)
        shuffled = sinusoid_scores(t, epoch, Q[:, move], W[:, move], f)[0]
        beaten += shuffled >= score
        null.append(shuffled)
    limited = np.clip(Q, -5, 5)
    shared = np.array([np.median(limited[W[:, j] > 0, j]) for j in range(len(t))])
    trend = correlation(limited, W, shared)
    for i, row in enumerate(kept):
        span = max(np.ptp(row['star']['t'][e]) for e in _epochs(row['star']['t']))
        blocks = len(np.unique(np.floor(row['star']['t']/BLOCK_HOURS)))
        row.update(score=float(score[i]), period_h=float(period[i]), cycles=float(span/period[i]),
                   injected=float(injected[i]), discovery=float(arms[0][i]), holdout=float(arms[1][i]),
                   blocks=blocks, shuffle_p=float((1+beaten[i])/(1+shuffles)) if blocks >= MIN_BLOCKS else None,
                   trend=float(trend[i]),
                   null=np.array([n[i] for n in null]), q=limited[i], w=W[i])
    return kept


def _epochs(t):
    return np.split(np.arange(len(t)), np.flatnonzero(np.diff(t) > EPOCH_GAP_HOURS)+1)


def mark_blends(rows, neighbors):
    """Name the higher-scoring star within 2 arcsec whose light curve this one follows."""
    for i, row in enumerate(rows):
        row['follows'] = ''
        best = row['score']
        for j in neighbors.get(i, ()):
            peer = rows[j]
            if peer['score'] <= best:
                continue
            both = (row['w'] > 0) & (peer['w'] > 0)
            if both.sum() >= 20 and np.corrcoef(row['q'][both], peer['q'][both])[0, 1] >= BLEND_CORRELATION:
                row['follows'], best = peer['name'], peer['score']


def check_inputs():
    if not network_disabled():
        raise ValueError('Offline required')
    digests = {}
    for root, seal in SEALS.items():
        if file_sha256(root/'SHA256SUMS') != seal:
            raise ValueError(f'{root} changed')
        manifest = parse_sha256sums((root/'SHA256SUMS').read_text())
        for path in sorted(root.rglob('*')):
            if path.is_file() and path.name != 'SHA256SUMS':
                digests[str(path)] = file_sha256(path)
                if manifest[str(path.relative_to(root))] != digests[str(path)]:
                    raise ValueError(f'{path} changed')
    for path in (*sorted(Path('data/ogle-lmc').glob('*-ident.dat')), *sorted(Path('src').glob('*.py')),
                 *sorted(Path('docs').rglob('*.*'))):
        digests[str(path)] = file_sha256(path)
    return digests


def load_stars():
    gate = {row['star_uid']: row for row in json.loads((GATE/'holdout_scores.json').read_text())}
    meta = json.loads((FIELD/'ingest.json').read_text())['stars']
    with np.load(FIELD/'canonical.npz') as data:
        a = {key: data[key] for key in ('offsets', 't', 'visit', 'y', 'arm', 'field', 'source', 'fields')}
    fields = {}
    for row, lo, hi in zip(meta, a['offsets'][:-1], a['offsets'][1:], strict=True):
        if hi-lo < MIN_POINTS or row['star_uid'] not in gate:
            continue
        labels, counts = np.unique(a['field'][lo:hi], return_counts=True)
        label = labels[np.argmax(counts)]
        field = str(a['fields'][label])
        source = int(a['source'][lo+np.flatnonzero(a['field'][lo:hi] == label)[0]])
        score = gate[row['star_uid']]
        passed = any((score.get(kind) or {}).get('passed') for kind in ('periodic', 'dip'))
        fields.setdefault(field, []).append(dict(
            name=f'{field}-{source}', uid=row['star_uid'], field=field, ra=row['ra_deg'], dec=row['dec_deg'],
            gate=bool(passed), t=a['t'][lo:hi], v=a['visit'][lo:hi], y=a['y'][lo:hi], arm=a['arm'][lo:hi]))
    return fields


def labels(sky):
    """Published variables and stars this project already reviewed, by position."""
    import astropy.units as u
    from astropy.coordinates import SkyCoord
    from astropy.table import Table
    from catalog_match import parse_catalog
    known, reviewed = [''] * len(sky), [''] * len(sky)

    def add(out, names, coords, radius):
        index, distance, _ = sky.match_to_catalog_sky(coords)
        for i in np.flatnonzero(distance.arcsec <= radius):
            out[i] = out[i] or str(names[index[i]])

    for path in (*sorted(Path('data/ogle-lmc').glob('*-ident.dat')), DISCOVERY/'catalogs/ogle_iii_lpv_ident.dat'):
        add(known, *parse_catalog(path.read_bytes()), .30)
    for kind, columns, prefix, radius in (
            ('gaia_dr3_variables', ('Source',), 'Gaia DR3 ', .30), ('eros2_periodic', ('EROS-ID',), 'EROS-2 ', 1.),
            ('macho_eclipsers', ('MACHO',), 'MACHO ', 1.), ('macho_variables', ('Field', 'Tile', 'Seqn'), 'MACHO ', 1.)):
        for path in sorted((DISCOVERY/'catalogs').glob(f'*_{kind}_0.ecsv')):
            table = Table.read(path, format='ascii.ecsv')
            if 'RA_ICRS' in table.colnames:
                coords = SkyCoord(np.asarray(table['RA_ICRS'], float), np.asarray(table['DE_ICRS'], float), unit='deg')
            elif table['RAJ2000'].dtype.kind in 'US':
                coords = SkyCoord(list(table['RAJ2000']), list(table['DEJ2000']), unit=(u.hourangle, u.deg))
            else:
                coords = SkyCoord(np.asarray(table['RAJ2000'], float), np.asarray(table['DEJ2000'], float), unit='deg')
            add(known, [prefix+'.'.join(str(row[c]) for c in columns) for row in table], coords, radius)
    past = [(r['candidate_id'], r['ra_deg'], r['dec_deg']) for r in
            json.loads((SPRINT1/'producer_summary.json').read_text())]
    with Path('docs/research/roman-lmc-classes/shortlist.csv').open() as stream:
        past += [(r['name'], float(r['ra_icrs_deg']), float(r['dec_icrs_deg'])) for r in csv.DictReader(stream)]
    for path in sorted(Path('docs/dataset').glob('zenodo_*/provenance/build.json')):
        build = json.loads(path.read_text())
        past.append((build['source'], build['ra_deg'], build['dec_deg']))
    vetting = json.loads((DISCOVERY/'candidate_vetting.json').read_text())['candidates']
    history = {f"{r['patch']}-{r['source']}": r['disposition'] for r in vetting}
    names, ra, dec = zip(*past)
    add(reviewed, names, SkyCoord(list(ra), list(dec), unit='deg'), .30)
    return known, reviewed, history


def recovery(rows):
    """Share of published variables and injections above each review cut."""
    score = np.array([r['score'] for r in rows])
    excess = np.array([r['excess'] for r in rows])
    injected = np.array([r['injected'] for r in rows])
    size, shape = np.array([r['size'] for r in rows]), np.array([r['shape'] for r in rows])
    null = np.array([r['null'] for r in rows])
    ogle = np.array([r['star']['known'].startswith('OGLE') for r in rows])
    quiet = np.array([not r['star']['known'] for r in rows])
    gate = np.array([r['star']['gate'] for r in rows])
    cuts = []
    for share in CUTS:
        limit = np.quantile(score, 1-share)
        hit = injected > limit
        cuts.append(dict(
            share=share, stars=int((score > limit).sum()), score=float(limit),
            ogle_recovered=int((score[ogle] > limit).sum()),
            ogle_recovered_by_scatter_alone=int((excess[ogle] > np.quantile(excess, 1-share)).sum()),
            unlisted_stars=int((score[quiet] > limit).sum()),
            unlisted_after_shuffle_mean=float((null[quiet] > limit).sum(0).mean()),
            injections_below_3pct=float(hit[size < .03].mean()), injections_from_3pct=float(hit[size >= .03].mean()),
            injections_by_shape={name: float(hit[shape == k].mean()) for k, name in enumerate(SHAPES)}))
    return dict(ogle_variables=int(ogle.sum()), ogle_passing_production_gate=int(gate[ogle].sum()),
                stars_passing_production_gate=int(gate.sum()), cuts=cuts)


def main():
    import astropy.units as u
    from astropy.coordinates import SkyCoord
    settings = configure()
    batch, out = os.environ['BATCH'], Path('result')
    started = time.time()
    out.mkdir()
    ledger = out/'progress.sqlite3'
    with progress_run(ledger, 'variability_ranking') as record:
        digests = check_inputs()
        (out/'inputs.json').write_text(json.dumps(
            dict(batch=batch, image=os.environ['IMAGE'], seed=SEED, sha256=digests), indent=1, sort_keys=True)+'\n')
        record('inputs', 'succeeded', files=len(digests))
        fields = load_stars()
        everyone = [star for stars in fields.values() for star in stars]
        sky = SkyCoord([star['ra'] for star in everyone], [star['dec'] for star in everyone], unit='deg')
        known, reviewed, history = labels(sky)
        for star, variable, past in zip(everyone, known, reviewed, strict=True):
            star.update(known=variable, reviewed=past or REVIEWED.get(star['name'], ''),
                        history=history.get(star['name'], ''))
        record('labels', 'succeeded', known=sum(bool(s['known']) for s in everyone),
               reviewed=sum(bool(s['reviewed']) for s in everyone))
        rng = np.random.default_rng(SEED)
        rows = []
        for field, stars in sorted(fields.items()):
            part = rank_field(stars, rng)
            for row in part:
                row['name'] = row['star']['name']
            if part:
                sky = SkyCoord([r['star']['ra'] for r in part], [r['star']['dec'] for r in part], unit='deg')
                neighbors = {}
                for i, j in zip(*(k.tolist() for k in sky.search_around_sky(sky, BLEND_ARCSEC*u.arcsec)[:2])):
                    if i != j:
                        neighbors.setdefault(i, []).append(j)
                mark_blends(part, neighbors)
            rows += part
            record('field', 'succeeded', field=field, stars=len(stars), scored=len(part))
            print(field, len(part), f'{time.time()-started:.0f} s', flush=True)
        report = recovery(rows)
        order = sorted(range(len(rows)), key=lambda i: (-rows[i]['score'], rows[i]['name']))
        table = []
        for rank, i in enumerate(order, 1):
            r = rows[i]
            table.append(dict(
                rank=rank, name=r['name'], star_uid=r['star']['uid'], ra_deg=r['star']['ra'], dec_deg=r['star']['dec'],
                points=len(r['star']['t']), score=round(r['score'], 3), scatter_excess=round(r['excess'], 3),
                discovery_score=round(r['discovery'], 3), holdout_score=round(r['holdout'], 3),
                blocks=r['blocks'], shuffle_p='' if r['shuffle_p'] is None else r['shuffle_p'], search_peak_h=round(r['period_h'], 4), cycles_covered=round(r['cycles'], 2),
                shared_trend=round(r['trend'], 3), follows=r['follows'], known_variable=r['star']['known'],
                previously_reviewed=r['star']['reviewed'], earlier_disposition=r['star']['history'],
                production_gate=r['star']['gate']))
        cut = next(c for c in report['cuts'] if c['share'] == REVIEW_SHARE)
        top = table[:cut['stars']]
        fresh = [r for r in top if not (r['known_variable'] or r['previously_reviewed'] or r['follows'])]
        review = [r for r in fresh if r['shuffle_p'] != '' and r['shuffle_p'] <= STRUCTURED_P
                  and abs(r['shared_trend']) < TREND_CORRELATION]
        tested = [r['null'] for r in rows if r['shuffle_p'] is not None and not r['star']['known']]
        for name, part in (('ranking.csv', table), ('review.csv', review)):
            with (out/name).open('w', newline='') as stream:
                writer = csv.DictWriter(stream, fieldnames=list(table[0]), lineterminator='\n')
                writer.writeheader()
                writer.writerows(part)
        summary = dict(
            batch=batch, status='EXPLORATORY', promotes_candidates=False, code=code_version(), settings=settings, seed=SEED, shuffles=SHUFFLES,
            min_points=MIN_POINTS, periods_h=PERIODS, stars_ranked=len(table), recovery=report,
            review=dict(stars_above_cut=len(top), known_variable=sum(bool(r['known_variable']) for r in top),
                        previously_reviewed=sum(bool(r['previously_reviewed']) for r in top),
                        follows_a_neighbor=sum(bool(r['follows']) for r in top), unlisted=len(fresh),
                        unlisted_too_few_blocks=sum(r['shuffle_p'] == '' for r in fresh),
                        structured=len(review), structured_expected_by_chance=chance_structured(
                            np.array(tested), cut['score']),
                        structured_by_earlier_disposition=dict(Counter(
                            r['earlier_disposition'] or 'never vetted' for r in review))),
            wall_seconds=round(time.time()-started, 1),
            peak_rss_mib=round(resource.getrusage(resource.RUSAGE_SELF).ru_maxrss/1024, 1))
        (out/'summary.json').write_text(json.dumps(summary, indent=1, allow_nan=False)+'\n')
        record('ranking', 'succeeded', stars=len(table), unlisted=len(fresh), review=len(review))
        print(json.dumps(summary, indent=1))
    with closing(sqlite3.connect(ledger)) as db:
        if db.execute('pragma integrity_check').fetchall() != [('ok',)]:
            raise ValueError('SQLite integrity')
    require_checkpointed_sqlite(ledger)
    write_sha256sums(out)


if __name__ == '__main__':
    main()
