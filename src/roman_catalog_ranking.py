"""First pass over a long series of official catalogs: rank variable stars, and test the few-visit method.

1. Ranks every star with the statistic of roman_lmc_variability_ranking, which looks for
   time-ordered change of any shape.
2. Splits the series into alternating half-hour blocks. The few-visit search sees a handful of
   exposures from one half, arranged like the wide survey's deep field. The other half, and
   signals planted beforehand, say which stars really vary.

Exploratory. Nothing here is a detection, and no pixels are opened.
"""
import json
import os
import resource
import time
from pathlib import Path

import numpy as np

import roman_lmc_variability_ranking as engine
from progress import network_disabled, write_sha256sums
from roman_catalog_photometry import (DETECTOR_HALF, GAIN, assemble, calibrate, project, relative, scatter, star_magnitude,
                                      verified_exposures)
from roman_few_visit import load_rules, search, write_table
from scipy.spatial import cKDTree

LONGEST_PERIOD_H = 24.
MAX_TRENDS = 3
BLOCK_H = .5
DRAWS = 12
PATTERN = (('A', (.00, .18)), ('B', (.22, .40)), ('C', (.44, .62)), ('D', (.66, .75, .84)), ('E', (.00, .50, 1.)))
PER_EPOCH = (2, 3)            # exposures in each epoch, about ten minutes apart
PLANTED_SHARE = .03          # few enough that planted stars do not set the chance level themselves
FALSE_ALLOWED = 2             # per draw, when comparing statistics at equal false alarms
EDGE_PX = 30.
BLEND_RISK_ARCSEC = .5
APERTURE_SHARE = .5           # the aperture score must reach this share of the PSF score
SIZES = (0, 1, 2, 4, 8, 100)  # percent
COLUMNS = ('rank', 'name', 'ra_deg', 'dec_deg', 'magnitude', 'extended', 'points', 'score', 'first_half_score',
           'second_half_score', 'aperture_score', 'notes', 'shuffle_p', 'search_peak_h', 'cycles_covered', 'scatter_percent', 'shared_trend',
           'follows', 'nearest_arcsec', 'x', 'y')


def trend(change, weight, rounds=30):
    """One shared trend over exposures and each star's response to it (Tamuz, Mazeh & Zucker 2005)."""
    course = np.ones(change.shape[1])
    for _ in range(rounds):
        response = (weight*change)@course/np.maximum(weight@course**2, 1e-300)
        course = response@(weight*change)/np.maximum(response**2@weight, 1e-300)
        course /= max(np.sqrt(np.mean(course**2)), 1e-300)
    return course


def responses(change, weight, course):
    return (weight*change)@course/np.maximum(weight@course**2, 1e-300)


def remove_trends(change, noise, usable, bright, rng):
    """Remove shared trends only while they lower the scatter of stars and exposures not used to find them."""
    early = np.arange(change.shape[1]) < .6*change.shape[1]
    half = rng.random(len(change)) < .5
    record = []
    for _ in range(MAX_TRENDS):
        weight = np.where(usable, 1/np.hypot(noise, .002)**2, 0.)
        clipped = np.clip(change, -5*np.where(usable, noise, 0), 5*np.where(usable, noise, 0))
        course = trend(clipped[half & bright], weight[half & bright])
        test = ~half & bright
        fitted = responses(change[test][:, early], weight[test][:, early], course[early])
        before = np.nanmedian(scatter(change[test][:, ~early], usable[test][:, ~early]))
        after = np.nanmedian(scatter(change[test][:, ~early]-fitted[:, None]*course[~early], usable[test][:, ~early]))
        keep = bool(after < (1-GAIN)*before)
        record.append(dict(held_out_scatter_percent=[round(100*float(before), 4), round(100*float(after), 4)], used=keep))
        if not keep:
            break
        course = trend(clipped[bright], weight[bright])
        change = np.where(usable, change-responses(change, weight, course)[:, None]*course, 0.)
    return change, record


def rank(series, change, usable, rng, shuffles=engine.SHUFFLES):
    """Scores for every star with enough measurements, using the archived-series engine unchanged."""
    hours = 24*(series.time-series.time[0])
    middle = hours[-1]/2
    stars = []
    for i in range(len(change)):
        seen = np.flatnonzero(usable[i])
        if len(seen) < engine.MIN_POINTS:
            continue
        stars.append(dict(t=hours[seen], v=seen, y=change[i, seen], arm=(hours[seen] > middle).astype(int), row=i,
                          name=f'J{series.ra[i]:.5f}{series.dec[i]:+.5f}'))
    # The engine measures noise from neighbouring frames and was written for a faster cadence.
    usual, engine.ADJACENT_HOURS = engine.ADJACENT_HOURS, max(engine.ADJACENT_HOURS, 1.5*np.median(np.diff(hours)))
    try:
        rows = engine.rank_field(stars, rng, shuffles)
    finally:
        engine.ADJACENT_HOURS = usual
    if not rows:
        raise ValueError('No star has enough neighbouring frames to rank')
    for row in rows:
        row['name'] = row['star']['name']
    where = [row['star']['row'] for row in rows]
    sky = project(series.ra[where], series.dec[where], (series.ra[where[0]], float(np.median(series.dec))))
    neighbors = {}
    for i, j in cKDTree(sky).query_pairs(engine.BLEND_ARCSEC):
        neighbors.setdefault(i, []).append(j)
        neighbors.setdefault(j, []).append(i)
    engine.mark_blends(rows, neighbors)
    return sorted(rows, key=lambda row: (-row['score'], row['name']))


def review_list(rows):
    """Top 1% by score that is time-ordered and follows neither the field nor a stronger neighbour."""
    top = rows[:max(1, round(engine.REVIEW_SHARE*len(rows)))]
    return [row for row in top if row['shuffle_p'] is not None and row['shuffle_p'] <= engine.STRUCTURED_P
            and abs(row['trend']) < engine.TREND_CORRELATION and not row['follows']]


def notes(row, series, i):
    """Reasons to doubt a star that the catalogs alone can show."""
    seen = series.good[i]
    x, y = np.median(series.x[i, seen]), np.median(series.y[i, seen])
    out = []
    if row['aperture'] < APERTURE_SHARE*row['score']:
        out.append('aperture disagrees')
    if series.nearest[i] < BLEND_RISK_ARCSEC:
        out.append('blend')
    if min(x, y, 2*DETECTOR_HALF-x, 2*DETECTOR_HALF-y) < EDGE_PX:
        out.append('detector edge')
    return '; '.join(out)


def table(rows, series, mag, spread):
    out = []
    for number, row in enumerate(rows, 1):
        i = row['star']['row']
        seen = series.good[i]
        out.append(dict(
            rank=number, name=row['name'], ra_deg=round(float(series.ra[i]), 6), dec_deg=round(float(series.dec[i]), 6),
            magnitude=round(float(mag[i]), 2), extended=int(series.extended[i]), points=len(row['star']['t']),
            score=round(row['score'], 3), first_half_score=round(row['discovery'], 3),
            second_half_score=round(row['holdout'], 3), aperture_score=round(row['aperture'], 3),
            notes=notes(row, series, i), shuffle_p='' if row['shuffle_p'] is None else row['shuffle_p'],
            search_peak_h=round(row['period_h'], 4), cycles_covered=round(row['cycles'], 2),
            scatter_percent=round(100*float(spread[i]), 3), shared_trend=round(row['trend'], 3), follows=row['follows'],
            nearest_arcsec=round(float(series.nearest[i]), 2), x=round(float(np.median(series.x[i, seen])), 1),
            y=round(float(np.median(series.y[i, seen])), 1)))
    return out


def together(rows, limit=.7):
    """Share of star pairs whose half-hour averages rise and fall together, or in mirror image."""
    if len(rows) < 3:
        return None
    Q, W = np.array([row['q'] for row in rows]), np.array([row['w'] for row in rows])
    groups = np.array_split(np.arange(Q.shape[1]), max(3, Q.shape[1]//6))
    binned = np.stack([(Q[:, g]*W[:, g]).sum(1)/np.maximum(W[:, g].sum(1), 1) for g in groups], axis=1)
    r = np.corrcoef(binned)
    return round(float(np.mean(np.abs(r[np.triu_indices(len(r), 1)]) > limit)), 4)


def draw_exposures(hours, blocks, pool, rng):
    """Exposures arranged like the deep field: five filters in turn, each with two or three short epochs."""
    chosen, names, used = [], [], set()
    shift = rng.uniform(0, .1)
    for name, starts in PATTERN:
        for start in starts:
            target = min(start+shift, 1.)*hours[-1]
            options = [b for b in np.unique(blocks[pool]) if b not in used and (blocks[pool] == b).sum() >= 5]
            if not options:
                raise ValueError('Not enough half-hour blocks for a draw')
            block = min(options, key=lambda b: abs((b+.5)*BLOCK_H-target))
            used.add(block)
            inside = np.flatnonzero(pool & (blocks == block))[::2][:int(rng.choice(PER_EPOCH))]
            chosen += inside.tolist()
            names += [name]*len(inside)
    order = np.argsort(chosen)
    return np.array(chosen)[order], np.array(names)[order]


def caught(score, wanted, ordinary, allowed=FALSE_ALLOWED):
    """Share of the wanted stars that outrank all but a few ordinary ones."""
    if not wanted.any() or ordinary.sum() <= allowed:
        return None
    return float(np.mean(score[wanted] > np.sort(score[ordinary])[::-1][allowed]))


def nuisance_score(series, rows, mag, plain, k=30):
    """What brightness, crowding and detector position alone predict for each star's raw scatter."""
    with np.errstate(all='ignore'):
        x = np.nanmedian(np.where(series.good[rows], series.x[rows], np.nan), axis=1)
        y = np.nanmedian(np.where(series.good[rows], series.y[rows], np.nan), axis=1)
    features = np.c_[mag[rows], np.log(np.clip(series.nearest[rows], .1, 20)), x/1000, y/1000]
    features = (features-features.mean(0))/features.std(0)
    _, near = cKDTree(features).query(features, k=k+1)
    return np.median(plain[near[:, 1:]], axis=1)


def few_visit_test(series, truth, blocks, rules, rng):
    """Run the frozen few-visit search on small draws and compare it with what is known from the rest."""
    hours = 24*(series.time-series.time[0])
    pool = blocks % 2 == 1
    planted = {k: [0, 0] for k in range(len(SIZES)-1)}
    draws = []
    for _ in range(DRAWS):
        chosen, names = draw_exposures(hours, blocks, pool, rng)
        small = series.take(exposures=chosen)
        small.filters = names
        mag = star_magnitude(small)
        eligible = np.flatnonzero((mag >= rules['magnitude_range'][0]) & (mag < rules['magnitude_range'][1])
                                  & (small.good.sum(1) >= 2*rules['min_epochs']) & ~np.isin(np.arange(len(mag)), truth))
        marked = rng.choice(eligible, int(PLANTED_SHARE*len(eligible)), replace=False)
        sizes = {}
        for i in marked:
            signal, _shape, _size = engine.inject(hours[chosen], rng)
            small.flux[i] *= 1+signal
            small.check[i] *= 1+signal
            sizes[i] = 100*float(np.std(signal))
        result = search(small, rules, rng)
        if result['state'] != 'OK':
            raise ValueError('The few-visit draw was underpowered')
        found = {row['row'] for row in result['candidates'] if row['passed']}
        for i, size in sizes.items():
            if i in result['rows']:
                k = int(np.searchsorted(SIZES, size, side='right'))-1
                planted[k][0] += i in found
                planted[k][1] += 1
        rows = result['rows']
        change, noise, usable = relative(small.flux, small.error, small.good, small.filters)
        plain = (np.where(usable, (change/noise)**2, 0).sum(1)/np.maximum(usable.sum(1), 1))[rows]
        positive = np.isin(rows, [i for i, size in sizes.items() if size >= 2])
        negative = ~np.isin(rows, [*sizes, *truth])
        nuisance = nuisance_score(small, rows, mag, plain)
        unexplained = sorted(found-set(sizes)-set(truth.tolist()))
        draws.append(dict(
            exposures=len(chosen), trials=result['trials'], expected_false=round(result['shuffled_expected'], 2),
            held_out_share_below_5_percent=result['held_out_share_below_5_percent'], vetoed=len(result['vetoed']),
            truth_found=sum(i in found for i in truth if i in rows), truth_scored=int(np.isin(rows, truth).sum()),
            unexplained=len(unexplained),
            unexplained_stars=[f'J{series.ra[i]:.5f}{series.dec[i]:+.5f}' for i in unexplained],
            unexplained_blends=sum(bool(series.nearest[i] < BLEND_RISK_ARCSEC) for i in unexplained),
            caught_at_equal_false_alarms=dict(
                few_visit=caught(result['score'], positive, negative), quoted_errors=caught(plain, positive, negative),
                brightness_crowding_position=caught(nuisance, positive, negative))))
    recovered = [dict(rms_percent=f'{SIZES[k]}-{SIZES[k+1]}' if SIZES[k+1] < 100 else f'above {SIZES[k]}',
                      planted=n, recovered=hit, share=round(hit/n, 3) if n else None)
                 for k, (hit, n) in planted.items()]
    def mean(name):
        return round(float(np.mean([row[name] for row in draws])), 3)
    return dict(
        draws=draws, planted_signals=recovered, mean_unexplained=mean('unexplained'), mean_expected_false=mean('expected_false'),
        truth=dict(found=sum(row['truth_found'] for row in draws), scored=sum(row['truth_scored'] for row in draws)),
        false_alarms_allowed=FALSE_ALLOWED,
        caught_at_equal_false_alarms={
            name: round(float(np.mean([row['caught_at_equal_false_alarms'][name] for row in draws])), 3)
            for name in draws[0]['caught_at_equal_false_alarms']})


def main():
    if not network_disabled():
        raise SystemExit('Run this search in the offline container')
    started, batch, out = time.time(), os.environ['BATCH'], Path('result')
    out.mkdir()
    rules = load_rules()
    name = os.environ['DATASETS'].strip()
    dataset, exposures = verified_exposures(f'configs/datasets/{name}.json', f'/data/{name}/cat')
    engine.configure(['--max-period-h', str(LONGEST_PERIOD_H)])
    rng = np.random.default_rng(rules['seed'])
    series = assemble(exposures, rules, engine.MIN_POINTS)
    print(f'{len(exposures)} exposures, {len(series.ra)} sources, {time.time()-started:.0f} s', flush=True)
    series, calibration = calibrate(series, rules, rng)
    mag = star_magnitude(series)
    low, high = rules['magnitude_range']
    bright = (mag >= low) & (mag < 22)
    series = series.take(sources=(mag >= low) & (mag < high))
    bright, mag = bright[(mag >= low) & (mag < high)], mag[(mag >= low) & (mag < high)]
    change, noise, usable = relative(series.flux, series.error, series.good, series.filters)
    clean, trends = remove_trends(change, noise, usable, bright, rng)
    spread = scatter(np.where(usable, clean, np.nan), usable)
    rows = rank(series, clean, usable, rng)
    other, _noise, other_usable = relative(series.check, series.check_error, series.good, series.filters)
    aperture = {row['star']['row']: row['score'] for row in rank(series, other, other_usable, rng, shuffles=1)}
    for row in rows:
        row['aperture'] = aperture.get(row['star']['row'], 0.)
    chosen = review_list(rows)
    print(f'{len(rows)} ranked, {len(chosen)} to review, {time.time()-started:.0f} s', flush=True)
    everything = table(rows, series, mag, spread)
    names = {row['name'] for row in chosen}
    write_table(out/'ranking.csv', everything, COLUMNS)
    write_table(out/'review.csv', [row for row in everything if row['name'] in names], COLUMNS)

    hours = 24*(series.time-series.time[0])
    blocks = np.floor(hours/BLOCK_H).astype(int)
    truth_rows = rank(series.take(exposures=blocks % 2 == 0), clean[:, blocks % 2 == 0], usable[:, blocks % 2 == 0], rng)
    truth = np.array([row['star']['row'] for row in review_list(truth_rows)], int)
    test = few_visit_test(series, truth, blocks, rules, rng)
    test['truth_stars'] = len(truth)

    keep = [row['star']['row'] for row in rows[:max(200, len(chosen))]]
    np.savez_compressed(out/'lightcurves.npz', time=series.time, exposures=np.array(series.names),
                        name=np.array([row['name'] for row in rows[:len(keep)]]), change=clean[keep].astype(np.float32),
                        noise=np.where(usable, noise, np.nan)[keep].astype(np.float32), good=usable[keep])
    steady = {f'{a}-{a+1}': round(100*float(np.median(spread[(mag >= a) & (mag < a+1)])), 3)
              for a in range(19, 25) if ((mag >= a) & (mag < a+1)).sum() >= 10}
    ordinary = [row for row in rows[len(rows)//4:] if row['shuffle_p'] is not None][:200]
    summary = dict(
        batch=batch, status='EXPLORATORY', promotes_candidates=False, dataset=name, image=os.environ['IMAGE'],
        exposures_sha256=dataset['exposures_sha256'], exposures=len(exposures), exposures_in_list=dataset['count'],
        span_h=round(float(hours[-1]), 2), periods_h=engine.PERIODS, seed=rules['seed'], calibration=calibration,
        rejected=series.rejected, shared_trends=trends, scatter_percent_by_magnitude=steady, trials=len(rows),
        review=len(chosen), review_without_notes=sum(row['name'] in names and not row['notes'] for row in everything),
        review_expected_by_chance=round(engine.chance_structured(
            np.array([row['null'] for row in rows if row['shuffle_p'] is not None]),
            rows[max(1, round(engine.REVIEW_SHARE*len(rows)))-1]['score']), 2),
        pairs_moving_together=dict(review=together(chosen), ordinary=together(ordinary)),
        planted_signals=engine_recovery(rows), few_visit_test=test,
        wall_seconds=round(time.time()-started, 1),
        peak_rss_mib=round(resource.getrusage(resource.RUSAGE_SELF).ru_maxrss/1024, 1))
    (out/'summary.json').write_text(json.dumps(summary, indent=1, allow_nan=False)+'\n')
    write_sha256sums(out)
    print(json.dumps({k: v for k, v in summary.items() if k != 'few_visit_test'}, indent=1))
    print(json.dumps({k: v for k, v in test.items() if k != 'draws'}, indent=1))


def engine_recovery(rows):
    """Share of planted signals that score above the review cut, by size."""
    cut = rows[max(1, round(engine.REVIEW_SHARE*len(rows)))-1]['score']
    out = []
    for low, high in ((.005, .01), (.01, .02), (.02, .05), (.05, .3)):
        part = [row for row in rows if low <= row['size'] < high]
        out.append(dict(size_percent=f'{100*low:g}-{100*high:g}', planted=len(part),
                        share=round(float(np.mean([row['injected'] >= cut for row in part])), 3) if part else None))
    return out


if __name__ == '__main__':
    main()
