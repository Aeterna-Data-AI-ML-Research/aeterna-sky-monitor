"""Search public archives for classification evidence for LMC1272-field-58."""
import argparse
from concurrent.futures import ThreadPoolExecutor
from contextlib import closing
import csv
import io
import json
from pathlib import Path
import re
import shutil
import sqlite3
import warnings
from urllib.parse import parse_qs, urlsplit

import numpy as np
import requests
from astropy import units as u
from astropy.coordinates import SkyCoord
from astropy.io.votable import parse_single_table
from astroquery.exceptions import TimeoutError as AstroqueryTimeoutError

from expanded_sample import write_json
from progress import progress_run
from real_photometry import resource_log
from roman_dense_cutouts import sha
from roman_lmc_confirmation import archived

ROOT = Path('/repo/tmp')
CATALOG = ROOT/'roman-lmc-solar-l4/20261213T082252Z/combined'
PREVIOUS = ROOT/'roman-lmc-solar-verify/20261213T083847Z/verify'
BASE = Path('/work/results')
INPUT = Path('/receipt/archive')
RETRY = Path('/receipt/retry')
PHOTOMETRY = Path('/receipt/photometry')
SPECTRUM = Path('/receipt/spectrum')
REGISTRATION = Path('/receipt/register')
DIRECT = Path('/receipt/photometry-direct')
RA, DEC = 80.08332823535241, -69.21715530266471
CONE_SEC = 5.
MATCH_SEC = .40
POINT = f"POINT('ICRS',{RA},{DEC})"
CIRCLE = f"CIRCLE('ICRS',{RA},{DEC},{CONE_SEC/3600.})"
SIA = 'https://mast.stsci.edu/vo-sia/api/v0.1/query'
CAOM = 'https://mast.stsci.edu/vo-tap/api/v0.1/caom/sync'
NOIR = 'https://datalab.noirlab.edu/tap/sync'
ESO = 'https://archive.eso.org/tap_obs/sync'
GAIA = 'https://gea.esac.esa.int/tap-server/tap/sync'
SIMBAD = 'https://simbad.cds.unistra.fr/simbad/sim-tap/sync'
VIZIER_HOSTS = ('https://vizier.cfa.harvard.edu/viz-bin/asu-tsv',
                'https://vizier.cds.unistra.fr/viz-bin/asu-tsv')
OBS_COLUMNS = ('obs_collection,instrument_name,obs_id,obs_publisher_did,dataproduct_type,'
               's_ra,s_dec,s_fov,s_region,t_min,t_max,em_min,em_max,em_res_power,'
               'calib_level,access_url,access_format,access_estsize')


def clean(value):
    if np.ma.is_masked(value):
        return None
    if isinstance(value, np.generic):
        value = value.item()
    if isinstance(value, float) and not np.isfinite(value):
        return None
    if isinstance(value, bytes):
        return value.decode('utf-8', errors='replace')
    return value


def votable(data):
    document_text = data[:12000].lower()
    if b'<votable' not in document_text:
        raise ValueError('Expected a VOTable response')
    import xml.etree.ElementTree as ET
    for info in ET.fromstring(data).findall('.//{*}INFO'):
        if info.get('name') == 'QUERY_STATUS' and info.get('value') != 'OK':
            raise ValueError(f'Archive VOTable {info.get("value")}: {(info.text or "")[:170]}')
    with warnings.catch_warnings():
        warnings.simplefilter('ignore')
        v = parse_single_table(io.BytesIO(data))
        table = v.to_table()
    for info in v.infos:
        if info.name == 'QUERY_STATUS' and info.value != 'OK':
            raise ValueError(f'Archive VOTable status {info.value}')
    return [{key: clean(row[key]) for key in table.colnames} for row in table]


def csv_table(data):
    if b'<VOTABLE' in data[:500].upper():
        return votable(data)
    if data.lstrip().startswith(b'<'):
        raise ValueError('Expected CSV or VOTable, received markup')
    return list(csv.DictReader(io.StringIO(data.decode('utf-8-sig'))))


def vizier_table(data):
    lines = data.decode('utf-8-sig').splitlines()
    if any(line.startswith('#ERROR') for line in lines):
        raise ValueError(next(line[:180] for line in lines if line.startswith('#ERROR')))
    table = [line for line in lines if line.strip() and not line.startswith('#')]
    if not table:
        if any(line.startswith('#Table') for line in lines):
            return []
        raise ValueError('VizieR did not identify a table')
    return list(csv.DictReader([table[0], *table[3:]], delimiter='\t'))


def query(name, url, params, parse, allow_post=False, headers=None):
    # Limit individual public archive requests and preserve raw payload digests.
    result = dict(name=name, endpoint=url, params=params)
    try:
        if allow_post:
            r = requests.post(url, data=params, timeout=(8, 24))
        else:
            r = requests.get(url, params=params, headers=headers, timeout=(8, 24))
        if r.ok or len(r.content) <= 64*1024:
            raw = BASE/(name+'.response')
            raw.write_bytes(r.content)
            result['response_sha256'] = sha(raw)
        r.raise_for_status()
        rows = parse(r.content)
        return dict(result, status='queried', rows=rows, row_count=len(rows))
    except (requests.RequestException, ValueError, OSError, AstroqueryTimeoutError) as error:
        message = '{0} {1}'.format(type(error).__name__, str(error).split(' for url:')[0][:220])
        return dict(result, status='unavailable', error=message)


def tap(name, url, adql, *, fmt='votable', post=False):
    return query(name, url, dict(REQUEST='doQuery', LANG='ADQL', FORMAT=fmt,
                                MAXREC=400, QUERY=adql),
                 csv_table if fmt=='csv' else votable, post)


def sia(name, collection, radius):
    return query(name, SIA, dict(COLLECTION=collection, POS=f'CIRCLE {RA} {DEC} {radius/3600.}',
                                MAXREC=400), votable)


def cat_where(ra='ra', dec='dec'):
    return f"CONTAINS(POINT('ICRS',{ra},{dec}),{CIRCLE})=1"


def vizier(name, table):
    results = []
    for endpoint in VIZIER_HOSTS:
        result = query(name, endpoint, {'-source':table, '-c':f'{RA} {DEC}',
                                       '-c.rs':str(CONE_SEC), '-out':'**',
                                       '-out.add':'_r,_RAJ2000,_DEJ2000', '-out.max':'100'}, vizier_table)
        if result['status']=='queried':
            if results:
                result['earlier_errors'] = results
            return result
        results.append(dict(endpoint=endpoint, error=result['error']))
    return dict(result, earlier_errors=results)


def acquisition(record, stage):
    mast = (f"SELECT TOP 350 {OBS_COLUMNS} FROM ivoa.obscore WHERE "
            f"obs_collection IN ('HST','JWST') AND CONTAINS({POINT},s_region)=1")
    eso = (f"SELECT TOP 250 {OBS_COLUMNS.replace('obs_collection,','')} FROM ivoa.ObsCore WHERE "
           f"INTERSECTS(CIRCLE('ICRS',{RA},{DEC},{.2/3600.}),s_region)=1 AND "
           "dataproduct_type IN ('spectrum','cube')")
    gaia = ("SELECT TOP 100 source_id,ra,dec,ref_epoch,parallax,parallax_error,"
            "pmra,pmra_error,pmdec,pmdec_error,radial_velocity,radial_velocity_error,"
            f"ruwe,phot_g_mean_mag,bp_rp,astrometric_params_solved FROM gaiadr3.gaia_source WHERE {cat_where()}")
    jobs = {
        'mast_hst_sia_exact':lambda: sia('mast_hst_sia_exact','HST',.20),
        'mast_jwst_sia_exact':lambda: sia('mast_jwst_sia_exact','JWST',.20),
        'mast_hst_sia_context':lambda: sia('mast_hst_sia_context','HST',120.),
        'mast_jwst_sia_context':lambda: sia('mast_jwst_sia_context','JWST',120.),
        'mast_caom':lambda: tap('mast_caom',CAOM,mast),
        'esa_jwst':lambda: tap('esa_jwst','https://jwst.esac.esa.int/server/tap/sync',
            f"SELECT TOP 250 {OBS_COLUMNS} FROM ivoa.obscore WHERE INTERSECTS(CIRCLE('ICRS',{RA},{DEC},{.2/3600.}),s_region)=1"),
        'esa_hst':lambda: tap('esa_hst','https://hst.esac.esa.int/tap-server/tap/sync',
            f"SELECT TOP 250 {OBS_COLUMNS} FROM ivoa.obscore WHERE CONTAINS({POINT},s_region)=1"),
        'eso_spectra_and_cubes':lambda: tap('eso_spectra_and_cubes',ESO,eso),
        'gaia_dr3':lambda: tap('gaia_dr3',GAIA,gaia,fmt='csv'),
        'simbad':lambda: tap('simbad',SIMBAD, f"SELECT TOP 100 main_id,ra,dec,otype,sp_type,"
                             f"plx_value,pmra,pmdec,rvz_radvel FROM basic WHERE {cat_where()}",fmt='csv'),
        'hsc_v3':lambda: query('hsc_v3','https://catalogs.mast.stsci.edu/api/v0.1/hsc/v3/summary/magaper2.csv',
                            dict(ra=RA,dec=DEC,radius=CONE_SEC/3600.,pagesize=200),csv_table),
        'vmc_dr6':lambda: vizier('vmc_dr6','II/375/vmc_dr6'),
        'des_vizier':lambda: vizier('des_vizier','II/371/des_dr2'),
        'smash_deep':lambda: tap('smash_deep',NOIR, f"SELECT TOP 100 * FROM smash_dr2.deep WHERE {cat_where()}",fmt='csv'),
        'smash_dr2':lambda: tap('smash_dr2',NOIR, f"SELECT TOP 100 * FROM smash_dr2.object WHERE {cat_where()}",fmt='csv'),
        'nsc_dr2':lambda: tap('nsc_dr2',NOIR, f"SELECT TOP 100 * FROM nsc_dr2.object WHERE {cat_where()}",fmt='csv'),
    }
    if stage == 'retry':
        cadc = 'https://ws.cadc-ccda.hia-iha.nrc-cnrc.gc.ca/argus/sync'
        cadc_select = ('SELECT TOP 150 obs_collection, instrument_name, obs_id, obs_publisher_did, '
                       'dataproduct_type, s_ra, s_dec, s_region, t_min, em_min, em_max, access_url '
                       'FROM ivoa.ObsCore WHERE ')
        jobs = {
            'cadc_hst':lambda: tap('cadc_hst',cadc, cadc_select+f"obs_collection='HST' AND INTERSECTS(s_region,CIRCLE('ICRS',{RA},{DEC},{.2/3600.}))=1",fmt='csv'),
            'cadc_jwst':lambda: tap('cadc_jwst',cadc, cadc_select+f"obs_collection='JWST' AND INTERSECTS(s_region,CIRCLE('ICRS',{RA},{DEC},{.2/3600.}))=1",fmt='csv'),
            'cadc_context':lambda: tap('cadc_context',cadc,cadc_select+f"obs_collection IN ('HST','JWST') AND INTERSECTS(s_region,CIRCLE('ICRS',{RA},{DEC},{120./3600.}))=1",fmt='csv'),
            'hla_exact':lambda: query('hla_exact','https://hla.stsci.edu/cgi-bin/hlaSIAP.cgi',
                                     dict(POS=f'{RA},{DEC}',SIZE=.2/3600.,imagetype='best',proprietary='false'),votable),
            'mast_caom_short':lambda: tap('mast_caom_short',CAOM,
                f"SELECT TOP 100 obs_collection,obs_id,instrument_name,dataproduct_type,s_ra,s_dec,s_region FROM ivoa.obscore WHERE CONTAINS({POINT},s_region)=1 AND (obs_collection='HST' OR obs_collection='JWST')",fmt='csv'),
            'eso_spectra_retry':lambda: tap('eso_spectra_retry',ESO,
                f"SELECT TOP 100 instrument_name,obs_id,dataproduct_type,s_ra,s_dec,em_min,em_max,s_region,access_url FROM ivoa.ObsCore WHERE INTERSECTS(CIRCLE('ICRS',{RA},{DEC},{.2/3600.}),s_region)=1 AND (dataproduct_type='spectrum' OR dataproduct_type='cube')",fmt='csv',post=True),
            'simbad_cfa':lambda: tap('simbad_cfa','https://simbad.cfa.harvard.edu/simbad/sim-tap/sync',
                f"SELECT TOP 100 main_id,ra,dec,otype,sp_type,plx_value,pmra,pmdec,rvz_radvel FROM basic WHERE {cat_where()}",fmt='csv'),
        }
    if stage == 'photometry':
        near = f"'t'=Q3C_RADIAL_QUERY(ra,dec,{RA},{DEC},{CONE_SEC/3600.})"
        jobs = {name: (lambda name=name, table=table: tap(name, NOIR,
                    f"SELECT TOP 100 * FROM {table} WHERE {near}",fmt='csv'))
                for name,table in [('smash_deep_q3c','smash_dr2.deep'),
                                   ('smash_dr2_q3c','smash_dr2.object'),
                                   ('nsc_dr2_q3c','nsc_dr2.object')]}
    if stage == 'photometry-direct':
        url='https://datalab.noirlab.edu/query/query'
        cone=f'Q3C_RADIAL_QUERY(ra,dec,{RA},{DEC},{CONE_SEC/3600.})'
        jobs = {name: (lambda name=name,table=table: query(name,url,
                    dict(sql=f'SELECT * FROM {table} WHERE {cone} LIMIT 100',ofmt='csv',
                         out='',**{'async':'False','drop':'False'}),csv_table,
                    headers={'X-DL-AuthToken':'anonymous.0.0.anon_access'}))
                for name,table in [('smash_deep_sql','smash_dr2.deep'),
                                   ('smash_dr2_sql','smash_dr2.object'),
                                   ('nsc_dr2_sql','nsc_dr2.object')]}
    with ThreadPoolExecutor(max_workers=5) as pool:
        submitted = {name: pool.submit(func) for name,func in jobs.items()}
        results = {}
        for name, job in submitted.items():
            row = job.result()
            results[name] = row
            record('archival_query', 'succeeded', **{k:v for k,v in row.items() if k!='rows' and k!='status'},
                   archive_status=row['status'])
            print(name, row['status'], row.get('row_count', row.get('error')), flush=True)
    write_json(BASE/'archive_queries.json', results)


def get_muse(record):
    from astropy.io import fits
    import xml.etree.ElementTree as ET
    retried = json.loads(archived(RETRY/'archive_queries.json').read_text())
    match = [row for row in retried['eso_spectra_retry'].get('rows', [])
             if row['instrument_name']=='MUSE' and row['dataproduct_type']=='cube']
    if len(match) != 1:
        raise ValueError('Expected the single footprint-verified MUSE cube for source 58')
    row = match[0]
    landing = urlsplit(row['access_url'])
    if landing.scheme!='https' or landing.hostname!='archive.eso.org':
        raise ValueError('Unexpected ESO DataLink domain')
    ivoid = parse_qs(landing.query)['ID'][0]
    response = requests.get(row['access_url'], timeout=(10,30))
    response.raise_for_status()
    datalink = BASE/'muse_datalink.xml'
    datalink.write_bytes(response.content)
    document = ET.fromstring(response.content)
    services = [{p.get('name'):p.get('value') for p in group.findall('{*}PARAM')}
                for group in document.findall('.//{*}RESOURCE')]
    descriptor = next(s for s in services if s.get('standardID','').startswith('ivo://ivoa.net/std/SODA#sync'))
    url = descriptor['accessURL']
    remote = urlsplit(url)
    if remote.scheme!='https' or remote.hostname!='dataportal.eso.org':
        raise ValueError('Unexpected ESO SODA domain')
    angle = 4.8
    payload = dict(ID=ivoid, CIRCLE=f'{RA} {DEC} {angle/3600.}')
    limit = 86*1024**2
    partial = BASE/'muse_cutout.fits.part'
    final = BASE/'muse_cutout.fits'
    extent = 0
    with requests.get(url, params=payload, stream=True, timeout=(10,70)) as download:
        download.raise_for_status()
        advertised = int(download.headers.get('Content-Length') or 0)
        if advertised > limit:
            raise OSError('MUSE cutout exceeds the configured byte budget')
        with partial.open('wb') as handle:
            for chunk in download.iter_content(1024**2):
                extent += len(chunk)
                if extent > limit:
                    raise OSError('MUSE cutout exceeded the streaming byte budget')
                handle.write(chunk)
    if advertised and extent!=advertised:
        raise OSError('Truncated ESO cutout')
    with fits.open(partial, memmap=True) as hdus:
        hdus.verify('exception')
        shape = list(hdus['DATA'].shape)
        if len(shape)!=3 or shape[1]>65 or shape[2]>65 or hdus['STAT'].shape!=tuple(shape):
            raise ValueError('ESO response is not the expected bounded MUSE data and variance cube')
    partial.replace(final)
    receipt = dict(parent=row, ivoid=ivoid, datalink_sha256=sha(datalink), endpoint=url,
                   circle_arcsec=angle, cutout_sha256=sha(final), bytes=extent, shape=shape)
    write_json(BASE/'muse_receipt.json',receipt)
    record('verify_bounded_MUSE_cutout','succeeded',ivoid=ivoid,sha256=receipt['cutout_sha256'],bytes=extent)


def registration_inputs(record):
    from astropy.io import fits
    links = archived(SPECTRUM/'muse_datalink.xml').read_bytes()
    white_links = [r for r in votable(links) if any(isinstance(v,str) and
                   v == 'ANCILLARY.IMAGE.WHITELIGHT' for v in r.values())]
    if len(white_links) != 1 or not white_links[0]['access_url'].startswith('https://dataportal.eso.org/dataPortal/file/'):
        raise ValueError('Expected one public MUSE white-light image from ESO DataLink')
    url = white_links[0]['access_url']
    response = requests.get(url, timeout=(8,40))
    response.raise_for_status()
    if len(response.content) > 2*1024**2:
        raise ValueError('MUSE white-light image exceeds the bounded request')
    white = BASE/'muse_white.fits'
    white.write_bytes(response.content)
    with fits.open(white, memmap=True) as f:
        if not any(h.data is not None and h.data.ndim==2 for h in f):
            raise ValueError('ESO white-light image FITS has no two-dimensional image')
    near = f"CIRCLE('ICRS',{RA},{DEC},{25/3600.})"
    gaia = tap('gaia_reference_cone',GAIA,
               'SELECT TOP 300 source_id,ra,dec,ref_epoch,pmra,pmdec,phot_g_mean_mag '
               f"FROM gaiadr3.gaia_source WHERE CONTAINS(POINT('ICRS',ra,dec),{near})=1 ",fmt='csv')
    if gaia['status'] != 'queried' or gaia['row_count'] < 6:
        raise ValueError('Insufficient public Gaia astrometric references for the wider MUSE frame')
    write_json(BASE/'registration_inputs.json',dict(white_eso_url=url,white_sha256=sha(white),gaia=gaia))
    record('verify_MUSE_white_and_Gaia_reference_inputs','succeeded',references=gaia['row_count'],white_sha256=sha(white))


def value(row, *keys):
    lowered = {str(key).lower(): v for key,v in row.items() if key is not None}
    for key in keys:
        x = lowered.get(key.lower())
        if x is not None and str(x).strip():
            return x
    return None


def positional_catalog(queries, name, sky):
    query_result = queries[name]
    if query_result['status'] != 'queried':
        return dict(status='unavailable', error=query_result['error'])
    rows = []
    for item in query_result['rows']:
        a,d = value(item, 'ra','_raj2000','raj2000','matchra'), value(item, 'dec','_dej2000','dej2000','matchdec')
        if a is None or d is None:
            continue
        center = SkyCoord(float(a),float(d),unit='deg')
        separation = float(center.separation(sky).arcsec)
        if name=='gaia_dr3' and item.get('pmra') and item.get('pmdec'):
            from roman_lmc_source_58_muse import gaia_position
            propagated = gaia_position(item, 2026.86)
            separation_epoch = float(propagated.separation(sky).arcsec)
        else:
            separation_epoch = separation
        rows.append(dict(id=str(value(item,'source_id','sourceid','srcid','vmc','vsource','id','main_id','MatchID') or ''),
                         separation_catalog_arcsec=separation, separation_arcsec=separation_epoch,
                         candidate_consistent=bool(separation_epoch<=MATCH_SEC), row=item))
    if len(rows) != len(query_result['rows']):
        raise ValueError(f'{name} rows omitted due to unrecognized coordinate schema')
    rows.sort(key=lambda r:r['separation_arcsec'])
    return dict(status='queried', count=len(rows), matches=sum(r['candidate_consistent'] for r in rows), rows=rows)


def point_to_region(text):
    if not text or not text.strip().upper().startswith('POLYGON'):
        return None
    coords = re.findall(r'[-+]?(?:\d*\.\d+|\d+)(?:[eE][-+]?\d+)?',text)
    if 'J2000' in text:
        return point_to_region(text.replace('J2000','ICRS'))
    points = (np.array(coords,dtype=float).reshape(-1,2)-[RA,DEC])*[3600*np.cos(np.deg2rad(DEC)),3600]
    if len(points)<3:
        return None
    ends = np.roll(points,-1,axis=0)
    crosses = ((points[:,1]>0)!=(ends[:,1]>0))
    x_cross = points[crosses,0] - points[crosses,1]*(ends[crosses,0]-points[crosses,0])/(ends[crosses,1]-points[crosses,1])
    if np.sum(x_cross>0)%2:
        return 0.
    edges=ends-points
    length=np.sum(edges**2,axis=1)
    t=np.clip(-np.sum(points*edges,axis=1)/np.where(length>0,length,1.),0,1)
    return float(np.min(np.linalg.norm(points+t[:,None]*edges,axis=1)))


def archive_results():
    results = {}
    for folder in (INPUT, RETRY, PHOTOMETRY, DIRECT):
        stage = json.loads(archived(folder/'archive_queries.json').read_text())
        for name,row in stage.items():
            if row.get('response_sha256'):
                path = archived(folder/(name+'.response'))
                if sha(path) != row['response_sha256']:
                    raise ValueError(f'Archive response checksum changed: {name}')
                if name in {'smash_deep','smash_dr2','nsc_dr2'}:
                    try:
                        row['rows'] = csv_table(path.read_bytes())
                        row['row_count'] = len(row['rows'])
                    except ValueError as error:
                        row = dict(row,status='unavailable',error=str(error),rows=[],row_count=0)
            results[name] = row
    return results


def analysis(record, candidate):
    from roman_lmc_source_58_muse import muse_audit
    q = archive_results()
    sky = SkyCoord(RA,DEC,unit='deg')
    keys = ('gaia_dr3','vmc_dr6','hsc_v3','des_vizier','simbad_cfa',
            'smash_deep_sql','smash_dr2_sql','nsc_dr2_sql')
    catalogs = {name: positional_catalog(q,name,sky) for name in keys}
    cadc = q['cadc_context']
    context = []
    for row in cadc.get('rows',[]):
        distance = point_to_region(row.get('s_region'))
        if distance is not None:
            context.append(dict(row, nearest_footprint_edge_arcsec=distance))
    context.sort(key=lambda row:row['nearest_footprint_edge_arcsec'])
    coverage = {name: {k:v for k,v in q[name].items() if k in ('status','error','row_count')}
                for name in ('cadc_hst','cadc_jwst','cadc_context','hla_exact','mast_hst_sia_exact',
                             'mast_jwst_sia_exact','mast_caom_short','esa_hst','esa_jwst','eso_spectra_retry')}
    receipt = json.loads(archived(SPECTRUM/'muse_receipt.json').read_text())
    if point_to_region(receipt['parent']['s_region']) != 0.:
        raise ValueError('ESO footprint does not enclose source 58')
    reg = json.loads(archived(REGISTRATION/'registration_inputs.json').read_text())
    white = archived(REGISTRATION/'muse_white.fits')
    if sha(white) != reg['white_sha256']:
        raise ValueError('The astrometric reference image checksum changed')
    optical_neighbors = [item for item in catalogs['smash_dr2_sql'].get('rows', [])
                         if .40 < item['separation_arcsec'] < 2.5 and
                         any(0 < float(item['row'].get(band) or 99.99) < 23.2
                             for band in ('gmag','rmag','imag'))]
    muse = muse_audit(archived(SPECTRUM/'muse_cutout.fits'),receipt,reg['gaia']['rows'],sky,
                      BASE,record,white,optical_neighbors)
    dist_mod = 18.477
    extinction = (.0,.60)
    m = candidate['l4_f106_ab']
    absolute = [m-dist_mod-.37*a for a in reversed(extinction)]
    static = dict(f106_ab=m,f106_ab_error=candidate['bands']['F106']['l4_ab_error'],
                  lmc_distance_modulus=dist_mod, av_scenario=extinction,
                  f106_absolute_at_lmc_ab=absolute, solar_ab=4.51,
                  inband_luminosity_solar=[10**(-.4*(a-4.51)) for a in reversed(absolute)])
    result = dict(coordinates=dict(ra=RA,dec=DEC),catalogs=catalogs,archive_coverage=coverage,
                  nearby_hst_or_jwst=context,muse=muse,muse_receipt=receipt,conditional_luminosity=static)
    write_json(BASE/'source58_archive_report.json',result)
    with (BASE/'catalog_matches.csv').open('w',newline='') as stream:
        fields=['catalog','status','id','separation_arcsec','candidate_consistent','phot_g_mean_mag','sp_type']
        writer=csv.DictWriter(stream,fieldnames=fields)
        writer.writeheader()
        for name, group in catalogs.items():
            items=group.get('rows',[])
            if not items:
                writer.writerow(dict(catalog=name,status=group['status']))
            for item in items:
                writer.writerow(dict(catalog=name,status=group['status'],id=item['id'],
                                     separation_arcsec=item['separation_arcsec'],
                                     candidate_consistent=item['candidate_consistent'],
                                     phot_g_mean_mag=item['row'].get('phot_g_mean_mag'),
                                     sp_type=item['row'].get('sp_type')))
    record('summarize_membership_evidence','succeeded',catalog_matches={name:r.get('matches') for name,r in catalogs.items()},
           hst=coverage['cadc_hst'],jwst=coverage['cadc_jwst'],
           muse_velocity_and_gravity_usable=muse['velocity_and_gravity_usable'])


def main(stage):
    raw = json.loads(archived(CATALOG/'comparison.json').read_text())
    candidate = next(c for c in raw['candidates'] if c['field']=='LMC-1272-field' and c['source_id']==58)
    if (candidate['ra_icrs_deg'],candidate['dec_icrs_deg']) != (RA,DEC):
        raise ValueError('Sealed Roman coordinates changed')
    previous_history = {'archive':PREVIOUS, 'retry':INPUT, 'photometry':RETRY,
                        'spectrum':PHOTOMETRY,'register':SPECTRUM,
                        'photometry-direct':REGISTRATION,'analysis':DIRECT}[stage]/'progress.sqlite3'
    ledger = BASE/'progress.sqlite3'
    shutil.copyfile(archived(previous_history), ledger)
    with progress_run(ledger, f'roman-source-58-{stage}') as record:
        record('verify_target_identity', 'succeeded', ra_deg=RA, dec_deg=DEC,
               sha256=sha(CATALOG/'comparison.json'))
        with resource_log(BASE/'resources.csv',working_set_guard=True) as resources:
            if stage in {'archive','retry','photometry','photometry-direct'}:
                acquisition(record, stage)
            elif stage == 'spectrum':
                get_muse(record)
            elif stage == 'register':
                registration_inputs(record)
            else:
                analysis(record, candidate)
        write_json(BASE/'peaks.json', resources)
    with closing(sqlite3.connect(ledger.as_uri()+'?mode=ro',uri=True)) as db:
        if db.execute('PRAGMA integrity_check').fetchall() != [('ok',)] or db.execute('PRAGMA foreign_key_check').fetchall():
            raise ValueError('SQLite integrity check failed')
    (BASE/'SHA256SUMS').write_text(''.join(f'{sha(p)}  {p.name}\n' for p in sorted(BASE.iterdir()) if p.is_file()))


if __name__=='__main__':
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument('stage',choices=('archive','retry','photometry','spectrum','register','photometry-direct','analysis'))
    main(p.parse_args().stage)
