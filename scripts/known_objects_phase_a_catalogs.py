"""Freeze the locked Phase A catalog cones without exposing identities to Phase B."""
import csv
from concurrent.futures import ThreadPoolExecutor
from functools import lru_cache
from io import BytesIO
import json
from xml.etree import ElementTree

from astropy.coordinates import SkyCoord
from astropy.time import Time
from astropy.io.votable import parse_single_table
import numpy as np
import requests

from catalog_match import parse_catalog
from roman_lmc_17det_catalogs import request_receipt, tap_cone
from roman_lmc_class_b_catalogs import OGLE_CLASSES, ROSTER, coords, variable_type
from roman_lmc_class_io import write_json
from roman_lmc_repeat_catalogs import SIMBAD, VSX
import roman_lmc_source_820_catalogs as source_catalogs


EPOCH = Time('2026-11-30T00:00:00', scale='utc')
CONTEXT = 5.
SIMBAD_MIRRORS = ('https://simbad.idia.ac.za/simbad/sim-tap/sync',*SIMBAD)
VIZIER_MIRRORS = ('https://vizier.idia.ac.za/viz-bin/asu-tsv',
                  'https://vizier.cfa.harvard.edu/viz-bin/asu-tsv',
                  'https://vizier.nao.ac.jp/viz-bin/asu-tsv')
OGLE_CONE = 'https://skvo.science.upjs.sk/ogle/o/ogle-objects/scs.xml'


def numeric(text):
    try:
        return float(text)
    except ValueError:
        return None


@lru_cache(maxsize=len(OGLE_CLASSES))
def public_ogle(kind, root):
    endpoints = source_catalogs.OGLE_PUBLIC
    data = request_receipt(tuple(f'{uri}{kind}/ident.dat' for uri in endpoints),None,
                           root,f'ogle-iv-{kind}-ident')
    names, locations = parse_catalog(data.encode('latin1'))
    minimum = dict(dsct=15000,ecl=63252,rrlyr=38000).get(kind,10)
    if len(names) < minimum:
        raise ValueError(f'OGLE-IV {kind} has only {len(names)} parsed rows')
    photometry = {}
    for table in ({'dsct':('dsct',),'ecl':('ecl','ell'),
                   'rrlyr':('RRab','RRc','RRd','aRRd')}.get(kind,())):
        body = request_receipt(tuple(f'{uri}{kind}/{table}.dat' for uri in endpoints),None,
                               root,f'ogle-iv-{table}-parameters')
        photometry.update({line.split()[0]:(table,line) for line in body.splitlines() if line.startswith('OGLE-')})
    return names, locations, photometry


def ogle_cone(kind,target,root):
    names,locations,photometry = public_ogle(kind,root)
    target_pos = SkyCoord(target['ra_deg'],target['dec_deg'],unit='deg')
    separation = target_pos.separation(locations).arcsec
    matches = []
    for i in np.flatnonzero(separation<=CONTEXT):
        name = names[i]
        row = dict(id=name,ra_deg=float(locations[i].ra.deg),dec_deg=float(locations[i].dec.deg))
        if name in photometry:
            table,line = photometry[name]
            bounds = {'dsct':((36,46),(104,114),(172,182)),
                      'RRab':((37,46),), 'RRc':((37,46),),
                      'RRd':((37,46),(103,112)), 'aRRd':((37,46),(103,112)),
                      'ecl':((34,46),), 'ell':((34,46),)}[table]
            row.update(photometry_record=line,periods_days=[value for a,b in bounds
                       if (value:=numeric(line[a:b])) is not None and value>0])
        matches.append(row)
    return dict(matches=matches,total_catalog_rows=len(names))


def unified_ogle(target,root):
    try:
        return source_catalogs.ogle_tap(target)
    except (ValueError,RuntimeError,requests.RequestException) as error:
        body = request_receipt((OGLE_CONE,),dict(RA=target['ra_deg'],DEC=target['dec_deg'],
                               SR=CONTEXT/3600,VERB=3,MAXREC=1000),root,'ogle-ocvs-scs')
        tree = ElementTree.fromstring(body)
        if any(node.attrib.get('value','').upper() in ('ERROR','OVERFLOW') or
               node.attrib.get('name','').casefold()=='error' for node in tree.iter()):
            raise ValueError('OGLE OCVS cone reported an error or overflow') from error
        table = parse_single_table(BytesIO(body.encode())).to_table()
        if not {'object_id','raj2000','dej2000'}<=set(table.colnames) or len(table)>=1000:
            raise ValueError('OGLE OCVS returned an incomplete or unrecognized cone') from error
        matches = []
        for row in table:
            fields = {name:row[name].item() if isinstance(row[name],np.generic) else row[name]
                      for name in table.colnames if not np.ma.is_masked(row[name])}
            matches.append(dict(fields,ra=fields['raj2000'],dec=fields['dej2000']))
        return dict(matches=matches,endpoint=OGLE_CONE,tap_failure=str(error))


def vsx(target,root):
    body = request_receipt((VSX,),dict(view='api.list',ra=f'{target["ra_deg"]:.9f}',
                           dec=f'{target["dec_deg"]:.9f}',radius=f'{CONTEXT/3600:.12f}',format='xml'),
                           root,'aavso_vsx')
    parsed = ElementTree.fromstring(body)
    if 'VSXObject' not in parsed.tag:
        raise ValueError(f'Unexpected AAVSO VSX XML root {parsed.tag}')
    return dict(matches=[{item.tag.rsplit('}',1)[-1]:item.text for item in row} for row in parsed
                         if row.tag.rsplit('}',1)[-1] in ('VSXObject','Object')])


def cone(name,fetch,target):
    try:
        data = fetch()
        if name == 'gaia_dr3' and any(r['status']!='queried' for r in data['metadata'].values()):
            raise ValueError(f'Incomplete Gaia variability subtables: {data["metadata"]}')
        center = SkyCoord(target['ra_deg'],target['dec_deg'],unit='deg')
        matches = []
        for row in data['matches']:
            sky, propagated = coords(row,catalog=name,epoch=EPOCH)
            distance = float(sky.separation(center).arcsec)
            if distance<=CONTEXT+1e-6:
                matches.append(dict(row,separation_arcsec=distance,proper_motion_propagated=propagated,
                                    within_association=distance<=2.,variable_flag=variable_type(name,row)))
        data['matches'] = sorted(matches,key=lambda row:row['separation_arcsec'])
        return dict(status='queried',**data)
    except (OSError,RuntimeError,ValueError,ElementTree.ParseError,requests.RequestException) as error:
        return dict(status='unavailable',error=f'{type(error).__name__}: {error}')


def freeze(output,roster,log):
    private = output/'private'
    raw = private/'catalog_raw'
    public = raw/'ogle_iv'
    public.mkdir(parents=True,exist_ok=True)
    cones = private/'catalog_cones'
    cones.mkdir(exist_ok=True)
    source_catalogs.VIZIER_MIRRORS = VIZIER_MIRRORS
    unavailable = []
    for target in roster:
        alias = target['alias']
        root = raw/alias
        root.mkdir(exist_ok=True)
        source_catalogs.RECEIPTS = root
        checkpoint = cones/f'{alias}.json'
        prior = {}
        if checkpoint.is_file():
            prior = json.loads(checkpoint.read_text())['catalogs']
        calls = dict(gaia_dr3=lambda:source_catalogs.gaia(target),
                     ogle_ocvs=lambda:unified_ogle(target,root),
                     simbad=lambda:dict(matches=tap_cone(SIMBAD_MIRRORS,'basic AS a',
                         'a.main_id,a.ra,a.dec,a.otype,a.pmra,a.pmdec,2000.0 AS ref_epoch',
                         'a.ra,a.dec',target,root,'simbad',radius=30.)),
                     aavso_vsx=lambda:vsx(target,root))
        calls.update({f'ogle_iv_{kind}':lambda k=kind:ogle_cone(k,target,public) for kind in OGLE_CLASSES})
        calls.update({name:lambda n=name,t=table:source_catalogs.vizier_cone(n,t,target)
                      for name,table in source_catalogs.VIZIER_TABLES.items()})
        assert set(calls)==ROSTER and len(ROSTER)==25
        results = dict(prior)
        todo = [(name,call) for name,call in calls.items() if prior.get(name,{}).get('status')!='queried']
        with ThreadPoolExecutor(max_workers=5) as pool:
            futures = {name:pool.submit(cone,name,call,target) for name,call in todo}
            for name,task in futures.items():
                results[name] = task.result()
                log('catalog_group','succeeded' if results[name]['status']=='queried' else 'failed',
                    alias=alias,catalog=name,availability=results[name]['status'],error=results[name].get('error'))
        missing = sorted(k for k,v in results.items() if v['status']!='queried')
        write_json(checkpoint,dict(alias=alias,target=dict(ra_deg=target['ra_deg'],dec_deg=target['dec_deg']),
                                  reference_epoch_utc=EPOCH.isot,context_radius_arcsec=CONTEXT,
                                  association_radius_arcsec=2.,complete_groups=25-len(missing),
                                  unavailable_groups=missing,catalogs=results))
        if missing:
            unavailable.append((alias,missing))
        print(f'{alias} {25-len(missing)}/25',flush=True)
    if unavailable:
        raise RuntimeError(f'Incomplete frozen catalog coverage: {unavailable}')
