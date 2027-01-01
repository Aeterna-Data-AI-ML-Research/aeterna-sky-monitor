"""Few-visit variability search on official catalogs, under the frozen rules of configs/few_visit_v1.json.

Asks whether a star's epoch averages differ by more than its noise. Exposures taken
minutes apart must agree with each other, which single bad images do not. The chance
level comes from shuffling exposures between epochs, the same way for every star.
See docs/protocols/FEW_VISIT_TRACK.md.
"""
import csv
import hashlib
import json
import os
import resource
import time
from dataclasses import replace
from pathlib import Path

import numpy as np

from code_version import code_version
from progress import network_disabled, write_sha256sums
from roman_catalog_photometry import (assemble, calibrate, error_scale, relative, star_magnitude,
                                      verified_exposures)
from roman_lmc_variability_ranking import inject

RULES = Path('configs/few_visit_v1.json')
MAX_VETO_ROUNDS = 3
PLANT_ROUNDS = 6
PLANTED_SHARE = .03           # few enough that planted stars do not set the chance level themselves
PLANT_SIZES = (0, 1, 2, 4, 8, 100)   # rms, percent
COLUMNS = ('name', 'ra_deg', 'dec_deg', 'magnitude', 'epochs', 'exposures', 'change_percent', 'p', 'q', 'check_p',
           'worst_leave_one_out_p', 'grade')


def load_rules(path=RULES):
    rules = json.loads(Path(path).read_text())
    if rules.get('schema') != 'few-visit-rules-1':
        raise ValueError(f'{path} is not a few-visit rules file')
    return rules


def epoch_labels(times, filters, gap_minutes):
    """An epoch number per exposure. Exposures of one filter closer than the gap share an epoch."""
    labels, used = np.zeros(len(times), int), 0
    for name in np.unique(filters):
        columns = np.flatnonzero(filters == name)
        columns = columns[np.argsort(times[columns], kind='stable')]
        labels[columns] = used+np.r_[0, np.cumsum(np.diff(times[columns])*1440 > gap_minutes)]
        used = labels.max()+1
    return labels


def epoch_statistic(change, weight, labels, filters, prior):
    """Scatter of epoch averages about each source's own level in each filter, as a standard score.

    It is divided by the scatter inside epochs, steadied by `prior` degrees of freedom of
    the expected noise. A star that changes a lot therefore looks ordinary once its
    exposures are shuffled, and does not raise the chance level for its neighbours. The
    ratio becomes a normal score by Paulson's cube root, so that sources with different
    numbers of epochs share one scale. The intrinsic value is the scatter left after the
    noise is subtracted.
    """
    epochs = np.arange(labels.max()+1)
    member = (labels[:, None] == epochs).astype(float)
    owner = np.array([filters[labels == k][0] for k in epochs])
    W = weight@member
    total = (weight*change)@member
    mean = np.divide(total, W, out=np.zeros_like(total), where=W > 0)
    square, freedom, lever = np.zeros(len(change)), np.zeros(len(change)), np.zeros(len(change))
    for name in np.unique(filters):
        part = owner == name
        w = W[:, part]
        whole = np.maximum(w.sum(1), 1e-300)
        level = (w*mean[:, part]).sum(1)/whole
        lever += w.sum(1)-(w*w).sum(1)/whole
        square += (w*(mean[:, part]-level[:, None])**2).sum(1)
        freedom += np.maximum((w > 0).sum(1)-1, 0)
    inner = np.maximum((weight*change**2).sum(1)-(W*mean**2).sum(1), 0)
    inner_freedom = (weight > 0).sum(1)-(W > 0).sum(1)+prior
    n, m = 2/(9*np.maximum(freedom, 1)), 2/(9*inner_freedom)
    ratio = (square/np.maximum(freedom, 1)/((inner+prior)/inner_freedom))**(1/3)
    score = ((1-m)*ratio-(1-n))/np.sqrt(m*ratio**2+n)
    return dict(score=np.where(freedom > 0, score, -np.inf), epochs=(W > 0).sum(1),
                intrinsic=np.sqrt(np.maximum(square-freedom, 0)/np.maximum(lever, 1e-300)))


def null_scores(change, weight, labels, filters, prior, shuffles, rng):
    """Scores after moving exposures between epochs of the same filter, one shuffle for all sources."""
    null = np.empty((shuffles, len(change)), np.float32)
    groups = [np.flatnonzero(filters == name) for name in np.unique(filters)]
    for k in range(shuffles):
        order = np.arange(len(labels))
        for columns in groups:
            order[columns] = rng.permutation(columns)
        null[k] = epoch_statistic(change[:, order], weight[:, order], labels, filters, prior)['score']
    return null


def pooled_p(score, null, mag, size):
    """Chance of each score among shuffled sources of similar magnitude."""
    order = np.argsort(mag, kind='stable')
    p = np.ones(len(score))
    for part in np.array_split(order, max(1, len(order)//size)):
        values = np.sort(null[:, part].ravel())
        p[part] = (1+len(values)-np.searchsorted(values, score[part], side='left'))/(1+len(values))
    return p


def smallest_p(null, size, sources):
    """The lowest p-value that `pooled_p` can give with this many shuffles and sources."""
    return 1/(1+len(null)*(sources//max(1, sources//size)))


def benjamini_hochberg(p):
    if not len(p):
        return p.copy()
    order = np.argsort(p)
    q = p[order]*len(p)/np.arange(1, len(p)+1)
    out = np.empty(len(p))
    out[order] = np.minimum(1, np.minimum.accumulate(q[::-1])[::-1])
    return out


def scored(flux, error, good, filters, mag, rules, rng, labels):
    """Scores, chance levels and noise scale for one flux column."""
    change, noise, usable = relative(flux, error, good, filters)
    fit = rng.random(len(mag)) < .5
    factor, scale = error_scale(change, noise, usable, filters, mag, rules, fit)
    weight = np.where(usable, 1/(np.hypot(noise*factor[:, None], rules['fractional_error_floor'])**2), 0.)
    prior = rules['noise_prior_freedom']
    measured = epoch_statistic(change, weight, labels, filters, prior)
    null = null_scores(change, weight, labels, filters, prior, rules['shuffles'], rng)
    p = pooled_p(measured['score'], null, mag, rules['null_stars_per_bin'])
    return dict(measured, change=change, weight=weight, usable=usable, null=null, p=p, scale=scale, fit=fit)


def p_of(score, null, mag, which, size):
    """Chance level of altered scores for a few sources, against their neighbours in magnitude."""
    out = np.ones(len(which))
    for k, i in enumerate(which):
        near = np.argsort(np.abs(mag-mag[i]), kind='stable')[:size]
        out[k] = (1+(null[:, near] >= score[k]).sum())/(1+null[:, near].size)
    return out


def shufflable(labels, filters):
    """Whether moving exposures between epochs can change anything at all."""
    return any(len(np.unique(labels[filters == name])) > 1 and np.bincount(labels[filters == name]).max() > 1
               for name in np.unique(filters))


def search(series, rules, rng):
    """One blind pass over calibrated measurements. Returns trials, candidates and diagnostics."""
    mag = star_magnitude(series)
    labels = epoch_labels(series.time, series.filters, rules['epoch_gap_minutes'])
    low, high = rules['magnitude_range']
    keep = np.ones(len(series.time), bool)
    vetoed = []
    def nothing(rows):
        return dict(state='UNDERPOWERED', trials=int(len(rows)), candidates=[], vetoed=vetoed, rows=rows, mag=mag)

    while True:
        part = series.take(exposures=keep)
        now = epoch_labels(part.time, part.filters, rules['epoch_gap_minutes'])
        member = part.good.astype(float)@(now[:, None] == np.arange(now.max()+1)) > 0
        owner = np.array([part.filters[now == k][0] for k in range(now.max()+1)])
        beyond = sum(np.maximum(member[:, owner == name].sum(1)-1, 0) for name in np.unique(owner))
        rows = np.flatnonzero((mag >= low) & (mag < high) & (member.sum(1) >= rules['min_epochs'])
                              & (beyond >= rules['min_epochs_beyond_filters']))
        if not shufflable(now, part.filters) or len(rows) < 2*rules['min_stars_per_bin']:
            return nothing(rows)
        part = part.take(sources=rows)
        main = scored(part.flux, part.error, part.good, part.filters, mag[rows], rules, rng, now)
        q = benjamini_hochberg(main['p'])
        found = np.flatnonzero(q <= rules['false_discovery_rate'])
        if len(found) < rules['dominant_exposure_min_candidates']:
            break
        pull = np.abs(main['change'][found])*np.sqrt(main['weight'][found])
        share = np.bincount(np.argmax(pull, axis=1), minlength=part.flux.shape[1])/len(found)
        if share.max() <= rules['dominant_exposure_share']:
            break
        if len(vetoed) == MAX_VETO_ROUNDS:
            return nothing(rows)                    # Single exposures still make the candidates. None can be trusted.
        bad = np.flatnonzero(keep)[int(np.argmax(share))]
        vetoed.append(series.names[bad])
        keep[bad] = False
    size = rules['null_stars_per_bin']
    if not len(found) and smallest_p(main['null'], size, len(rows))*len(rows) > rules['false_discovery_rate']:
        return nothing(rows)                        # Too many sources for one changing star to stand out.
    check = scored(part.check, part.check_error, part.good, part.filters, mag[rows], rules, rng, now)
    worst = np.ones(len(found))
    for k, i in enumerate(found):
        weight = np.repeat(main['weight'][i:i+1], len(now), axis=0)
        np.fill_diagonal(weight, 0)
        used = main['weight'][i] > 0
        scores = epoch_statistic(np.repeat(main['change'][i:i+1], len(now), axis=0), weight, now,
                                 part.filters, rules['noise_prior_freedom'])['score'][used]
        worst[k] = p_of(scores.min(keepdims=True), main['null'], mag[rows], [i], size)[0]
    candidates = []
    for k, i in enumerate(found):
        passed = check['p'][i] <= rules['check_column_p'] and worst[k] <= rules['leave_one_out_p']
        candidates.append(dict(
            row=int(rows[i]), name=f'J{part.ra[i]:.5f}{part.dec[i]:+.5f}', ra_deg=round(float(part.ra[i]), 6),
            dec_deg=round(float(part.dec[i]), 6), magnitude=round(float(mag[rows[i]]), 2),
            epochs=int(main['epochs'][i]), exposures=int(main['usable'][i].sum()),
            change_percent=round(100*float(main['intrinsic'][i]), 2), p=float(main['p'][i]), q=float(q[i]),
            check_p=float(check['p'][i]), worst_leave_one_out_p=float(worst[k]), passed=bool(passed)))
    candidates.sort(key=lambda row: (row['p'], row['name']))
    held = ~main['fit']
    return dict(state='OK', trials=int(len(rows)), candidates=candidates, vetoed=vetoed, rows=rows, mag=mag,
                p=main['p'], q=q, score=main['score'], check_p=check['p'], labels=labels, noise_scale=main['scale'],
                check_noise_scale=check['scale'],
                held_out_share_below_5_percent=round(float(np.mean(main['p'][held] < .05)), 4),
                shuffled_expected=expected_false(main['null'], mag[rows], rules))


def expected_false(null, mag, rules, trials=20):
    """Mean number of sources that pass the same cut when shuffled data play the part of the real data."""
    counts = []
    for k in range(min(trials, len(null))):
        others = np.delete(null, k, axis=0)
        p = pooled_p(null[k], others, mag, rules['null_stars_per_bin'])
        counts.append(int((benjamini_hochberg(p) <= rules['false_discovery_rate']).sum()))
    return float(np.mean(counts))


def plant(series, rows, rng, times=None):
    """Multiply made-up variations into both brightness columns. Returns their rms in percent by row."""
    hours = 24*(series.time-series.time[0]) if times is None else times
    sizes = {}
    for i in rows:
        signal, _shape, _size = inject(hours, rng)
        series.flux[i] *= 1+signal
        series.check[i] *= 1+signal
        sizes[int(i)] = 100*float(np.std(signal))
    return sizes


def found_alone(result, sizes, rules):
    """Planted rows that pass every cut, also when each is the only planted one.

    Many planted changes at once loosen the false-discovery cut for each other, so counting
    them together would overstate what a field with few real variables can show.
    """
    others = result['p'][~np.isin(result['rows'], list(sizes))]
    return {row['row'] for row in result['candidates'] if row['passed'] and row['row'] in sizes
            and benjamini_hochberg(np.r_[others, row['p']])[-1] <= rules['false_discovery_rate']}


def recovered_by_size(tries):
    """Share of planted signals that passed every cut, from (rms percent, found) pairs."""
    out = []
    for low, high in zip(PLANT_SIZES, PLANT_SIZES[1:]):
        hits = [found for size, found in tries if low <= size < high]
        out.append(dict(rms_percent=f'{low}-{high}' if high < 100 else f'above {low}', planted=len(hits),
                        recovered=int(sum(hits)), share=round(sum(hits)/len(hits), 3) if hits else None))
    return out


def sensitivity(series, result, rules, rng, rounds=PLANT_ROUNDS):
    """What the same search finds when a few sources are made variable. Runs after the blind search and cannot change it."""
    taken = {row['row'] for row in result['candidates']}
    free = np.array([i for i in result['rows'] if i not in taken])
    tries = []
    for _ in range(rounds):
        copy = replace(series, flux=series.flux.copy(), check=series.check.copy())
        sizes = plant(copy, rng.choice(free, max(1, int(PLANTED_SHARE*len(free))), replace=False), rng)
        again = search(copy, rules, rng)
        found = found_alone(again, sizes, rules) if again['state'] == 'OK' else set()
        tries += [(size, i in found) for i, size in sizes.items()]
    return recovered_by_size(tries)


def receipt(result, datasets, exposures, batch, image, rules_path=RULES):
    """The record required by docs/protocols/few_visit_schema.json. F3 and F4 need pixels and later data."""
    passed = [row for row in result['candidates'] if row['passed']]
    state = 'UNDERPOWERED' if result['state'] != 'OK' else 'PASS' if passed else 'NO_CANDIDATES'
    share, (low, high) = result.get('held_out_share_below_5_percent'), load_rules(rules_path)['held_out_share_limits']
    hygiene = share is None or low <= share <= high
    if not hygiene:
        passed = []
    return dict(
        schema='few-visit-receipt-1', rules_version=load_rules(rules_path)['version'],
        rules_sha256=hashlib.sha256(Path(rules_path).read_bytes()).hexdigest(), batch=batch, image=image,
        dataset=[row['name'] for row in datasets], exposures_sha256=[row['exposures_sha256'] for row in datasets],
        exposures=len(exposures), trials=result['trials'], false_discovery_rate=.05,
        expected_false_candidates=result.get('shuffled_expected', 0.),
        stages=dict(F0='PASS', F1='PASS' if hygiene else 'FAIL', F2=state if hygiene else 'NO_CANDIDATES', F3='NOT_RUN', F4='NOT_RUN'),
        candidates=[dict({name: row[name] for name in COLUMNS[:-1]}, grade='FEW_VISIT_CANDIDATE') for row in passed])


def write_table(path, rows, columns):
    with Path(path).open('w', newline='') as stream:
        writer = csv.DictWriter(stream, fieldnames=columns, extrasaction='ignore', lineterminator='\n')
        writer.writeheader()
        writer.writerows(rows)


def main():
    """Search the datasets mounted under /data, one folder per frozen list."""
    if not network_disabled():
        raise SystemExit('Run this search in the offline container')
    started, batch, out = time.time(), os.environ['BATCH'], Path('result')
    out.mkdir()
    rules = load_rules()
    datasets, exposures = [], []
    for name in os.environ['DATASETS'].split():
        dataset, ready = verified_exposures(f'configs/datasets/{name}.json', f'/data/{name}/cat')
        datasets.append(dataset)
        exposures += ready
    if len({row['obs_id'] for row in exposures}) != len(exposures):
        raise ValueError('An exposure appears in more than one list')
    rng = np.random.default_rng(rules['seed'])
    series = assemble(exposures, rules, rules['min_epochs'])
    print(f'{len(exposures)} exposures, {len(series.ra)} sources, {time.time()-started:.0f} s', flush=True)
    series, calibration = calibrate(series, rules, rng)
    result = search(series, rules, rng)
    used = [name for name, good in zip(series.names, series.good.any(0), strict=True) if good]
    record = receipt(result, datasets, used, batch, os.environ['IMAGE'])
    planted = sensitivity(series, result, rules, rng) if result['state'] == 'OK' else None
    (out/'few_visit_receipt.json').write_text(json.dumps(record, indent=1, allow_nan=False)+'\n')
    write_table(out/'candidates.csv', result['candidates'], (*COLUMNS[:-1], 'passed'))
    chosen = [row['row'] for row in result['candidates']]
    np.savez_compressed(out/'lightcurves.npz', time=series.time, filters=series.filters, exposures=np.array(series.names),
                        name=np.array([row['name'] for row in result['candidates']]), flux=series.flux[chosen],
                        error=series.error[chosen], check=series.check[chosen], good=series.good[chosen])
    summary = dict(
        batch=batch, status='EXPLORATORY', code=code_version(), datasets=[row['name'] for row in datasets], exposures=len(exposures), exposures_used=len(used),
        sources_matched=len(series.ra), trials=result['trials'], calibration=calibration, rejected=series.rejected,
        noise_scale=result.get('noise_scale'), vetoed_exposures=result['vetoed'],
        held_out_share_below_5_percent=result.get('held_out_share_below_5_percent'),
        significant=len(result['candidates']), passed=len(record['candidates']),
        expected_false_candidates=result.get('shuffled_expected'), planted_signals=planted, stages=record['stages'],
        wall_seconds=round(time.time()-started, 1),
        peak_rss_mib=round(resource.getrusage(resource.RUSAGE_SELF).ru_maxrss/1024, 1))
    (out/'summary.json').write_text(json.dumps(summary, indent=1, allow_nan=False)+'\n')
    write_sha256sums(out)
    print(json.dumps(summary, indent=1))


if __name__ == '__main__':
    main()
