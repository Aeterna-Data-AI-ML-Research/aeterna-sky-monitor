"""Search the 25-catalog roster around ranked stars: python roman_lmc_star_checks_catalogs.py [NAME ...]

Only positions are sent out. Saves every receipt; decides nothing about the stars.
"""
import json
import sys
from pathlib import Path

from progress import file_sha256, parse_sha256sums

RANKING = Path('outputs/roman-lmc-variability-ranking/20261222T105129Z')
STARS = ('WFI09-243430', 'WFI03-80941', 'WFI09-244831')
CONTEXT, ASSOCIATION = 5., 2.


def targets(names):
    import csv
    sums = parse_sha256sums((RANKING/'SHA256SUMS').read_text())
    if sums['ranking.csv'] != file_sha256(RANKING/'ranking.csv'):
        raise ValueError('Ranking changed after it was sealed')
    with (RANKING/'ranking.csv').open() as stream:
        rows = {r['name']: r for r in csv.DictReader(stream) if r['name'] in names}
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
        q.evidence = lambda star=star: (star, None, None, {'ranking': file_sha256(RANKING/'ranking.csv')})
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


if __name__ == '__main__':
    main()
