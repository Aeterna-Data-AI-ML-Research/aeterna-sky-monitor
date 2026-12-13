"""Bounded calibration and archive-metadata retrieval for the solar audit."""
from concurrent.futures import ThreadPoolExecutor
import io
import json
from pathlib import Path
from astropy.io.votable import parse_single_table
import requests

from expanded_sample import write_json
from progress import progress_run
from real_photometry import resource_log
from roman_dense_cutouts import sha
from roman_lmc_confirmation import archived

CATALOG = Path('/repo/tmp/roman-lmc-solar-l4/20261213T082252Z/combined')
OUT = Path('/work/results')
SVO = ('https://svo2.cab.inta-csic.es/theory/fps/fps.php',
       'https://svo.cab.inta-csic.es/theory/fps/fps.php')
NEW_BANDS = ('F087', 'F146', 'F184')


def bandpass(band):
    errors = []
    identifier = f'Roman/WFI.{band}'
    for url in SVO:
        try:
            response = requests.get(url, params={'ID': identifier}, timeout=(8, 15))
            response.raise_for_status()
            table = parse_single_table(io.BytesIO(response.content))
            keys = {p.name: p.value for p in table.params}
            if keys['filterID'] != identifier or int(keys['DetectorType']) != 1:
                raise ValueError('Filter identity or detector type mismatch')
            return dict(band=band, status='verified', url=url, identifier=identifier), response.content
        except (requests.RequestException, ValueError, KeyError) as error:
            errors.append(type(error).__name__)
    return dict(band=band, status='unavailable', errors=errors), None


def overlaps(field, targets):
    ra = sum(x['ra_icrs_deg'] for x in targets)/len(targets)
    dec = sum(x['dec_icrs_deg'] for x in targets)/len(targets)
    criteria = dict(ra_deg=ra, dec_deg=dec, radius_deg=.10, collections=['HST', 'JWST'],
                    data_product_type='image', data_rights='PUBLIC')
    names = ('obsid', 'obs_id', 'obs_collection', 'instrument_name', 'filters', 's_region')
    url = 'https://mast.stsci.edu/api/v0/invoke'
    req = dict(service='Mast.Caom.Filtered.Position', format='json', pagesize=2000, page=1,
               params=dict(columns='*', position=f'{ra},{dec},0.10', filters=[
                   dict(paramName='obs_collection', values=['HST', 'JWST']),
                   dict(paramName='dataproduct_type', values=['image']),
                   dict(paramName='dataRights', values=['PUBLIC'])]))
    try:
        response = requests.post(url, data={'request': json.dumps(req)}, timeout=(8, 18))
        response.raise_for_status()
        payload = response.json()
        if payload.get('status') != 'COMPLETE' or not isinstance(payload.get('data'), list):
            return dict(field=field, status='unavailable', criteria=criteria,
                        error=payload.get('status', 'No terminal archive status'))
        if payload.get('paging', {}).get('pagesFiltered', 1) > 1:
            return dict(field=field, status='unavailable', criteria=criteria, error='Incomplete pagination')
        rows = [{key: r.get(key) for key in names} for r in payload['data']]
        return dict(field=field, status='queried', criteria=criteria, rows=rows, endpoint=url)
    except (ValueError, OSError, requests.RequestException) as error:
        return dict(field=field, status='unavailable', criteria=criteria, error=type(error).__name__)


def main():
    sample = [row for row in json.loads(archived(CATALOG/'comparison.json').read_text())['candidates']
              if row['verdict'] == 'sun_like_photometry_supported']
    if len(sample) != 13:
        raise ValueError('Unexpected solar verification sample')
    fields = {field: [r for r in sample if r['field'] == field]
              for field in sorted({r['field'] for r in sample})}
    with progress_run(OUT/'progress.sqlite3', 'solar-verification-auxiliary-metadata') as record:
        with resource_log(OUT/'resources.csv', working_set_guard=True):
            with ThreadPoolExecutor(max_workers=4) as pool:
                bands = [pool.submit(bandpass, name) for name in NEW_BANDS]
                footprints = [pool.submit(overlaps, field, stars) for field, stars in fields.items()]
                band_rows = []
                for job in bands:
                    row, payload = job.result()
                    if payload is not None:
                        path = OUT/(row['band']+'.xml')
                        path.write_bytes(payload)
                        row['sha256'] = sha(path)
                    band_rows.append(row)
                    record('SVO_filter_profile', 'succeeded', query=row)
                geometry = [job.result() for job in footprints]
                for row in geometry:
                    record('public_HST_JWST_footprint_query', 'succeeded', field=row['field'],
                           result=row['status'], response_rows=len(row.get('rows', [])))
            write_json(OUT/'archive_metadata.json', dict(bandpasses=band_rows, footprints=geometry))
    (OUT/'SHA256SUMS').write_text(''.join(f'{sha(path)}  {path.name}\n' for path in sorted(OUT.iterdir())))


if __name__ == '__main__':
    main()
