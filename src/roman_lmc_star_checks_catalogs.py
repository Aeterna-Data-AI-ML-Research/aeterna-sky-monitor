"""Search the 25-catalog roster around ranked stars.

    bash scripts/run_roman_lmc_star_check_catalogs.sh [NAME ...]

Uses RANKING, or the newest sealed folder under outputs/roman-lmc-variability-ranking/.
Only positions are sent out. Saves every receipt; decides nothing about the stars.
The pixel star-check runner stays offline and does not launch this catalog search.
"""
import json
import sys
from pathlib import Path

from progress import file_sha256, parse_sha256sums, write_sha256sums

RANKING_ROOT = Path('outputs/roman-lmc-variability-ranking')
STARS = ('WFI09-243430', 'WFI03-80941', 'WFI09-244831')
CONTEXT, ASSOCIATION = 5., 2.


def ranking_archive():
    """Newest sealed ranking, unless RANKING names one run folder."""
    import os
    import re
    chosen = os.environ.get('RANKING', '').strip()
    if chosen:
        path = Path(chosen)
        if not path.is_absolute():
            path = RANKING_ROOT/chosen if '/' not in chosen else Path(chosen)
        if not (path/'SHA256SUMS').is_file():
            raise ValueError(f'{path} is not a sealed ranking archive')
        return path
    runs = sorted(path for path in RANKING_ROOT.iterdir()
                  if re.fullmatch(r'\d{8}T\d{6}Z', path.name) and (path/'SHA256SUMS').is_file())
    if not runs:
        raise ValueError('No sealed ranking archive')
    return runs[-1]


def targets(names):
    import csv
    ranking = ranking_archive()
    sums = parse_sha256sums((ranking/'SHA256SUMS').read_text())
    if sums['ranking.csv'] != file_sha256(ranking/'ranking.csv'):
        raise ValueError('Ranking changed after it was sealed')
    with (ranking/'ranking.csv').open() as stream:
        rows = {r['name']: r for r in csv.DictReader(stream) if r['name'] in names}
    missing = [name for name in names if name not in rows]
    if missing:
        raise ValueError(f'{missing[0]} is not in that ranking')
    return {name: rows[name] for name in names}


def main():
    import roman_lmc_repeat_catalogs as repeat
    import roman_lmc_source_820_catalogs as q
    from roman_lmc_class_b_catalogs import ROSTER
    # Same radii as Sprint 7: 5 arcsec context, 2 arcsec association. OGLE-IV lists are matched offline.
    q.CLASSES, q.RADIUS, repeat.RADIUS = (), CONTEXT, CONTEXT/3600
    summary = {}
    for name, row in targets(sys.argv[1:] or STARS).items():
        out = Path('result')/name
        out.mkdir(parents=True)
        q.OUT, q.RECEIPTS = out, out/'catalog_receipts'
        star = dict(patch=row['name'].split('-')[0], source=int(name.split('-')[1]),
                    ra_deg=float(row['ra_deg']), dec_deg=float(row['dec_deg']))
        ranking = ranking_archive()
        q.evidence = lambda star=star, ranking=ranking: (star, None, None, {'ranking': file_sha256(ranking/'ranking.csv')})
        q.query(lambda *a, **k: None)
        report = json.loads((out/'catalog_queries.json').read_text())
        if len(report['catalogs']) != 18 or not set(report['catalogs']) <= ROSTER:
            raise ValueError('Catalog roster changed')
        summary[name] = {k: dict(status=r['status'], error=r.get('error', '')[:160],
                                 separations_arcsec=[round(float(m['separation_arcsec']), 3) for m in r['matches']])
                         for k, r in report['catalogs'].items()}
        for k, r in summary[name].items():
            print(name, k, r['status'], r['separations_arcsec'][:4], r['error'][:90], flush=True)
    (Path('result')/'remote_summary.json').write_text(json.dumps(summary, indent=1)+'\n')
    write_sha256sums(Path('result'))


if __name__ == '__main__':
    main()
