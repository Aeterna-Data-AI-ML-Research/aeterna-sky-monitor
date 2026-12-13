"""Cross-match the independently measured Roman WFI01 source 820."""

import argparse
from collections import defaultdict
from concurrent.futures import ThreadPoolExecutor
import csv
from datetime import datetime, timezone
import io
from pathlib import Path

import asdf
from astropy.coordinates import SkyCoord
import numpy as np
import requests
from xml.etree import ElementTree

from catalog_match import CLASSES, parse_catalog
from expanded_sample import write_json
from progress import progress_run
from real_photometry import resource_log
from roman_dense_cutouts import sha
from roman_lmc_17det_catalogs import request_receipt, tap_cone, VIZIER_MIRRORS
from roman_lmc_17det_report import read_json
from roman_lmc_confirmation import archived
from roman_lmc_repeat_catalogs import GAIA, OGLE, OGLE_III, SIMBAD, official_vsx, separation
from roman_lmc_source_820_independent import sealed_stage
from roman_lmc_source_820_q import seal_results
from validate_source import csv_output

OUT, TIMING, COLORS, STELLAR = map(Path, ('/output', '/timing', '/colors', '/stellar'))
LEDGER = Path('/shared/progress.sqlite3')
RECEIPTS = OUT/'catalog_receipts'
RADIUS = 2.
CONTEXT = 5.
OGLE_PUBLIC = ('https://www.astrouw.edu.pl/ogle/ogle4/OCVS/lmc/',
               'https://ogle.astrouw.edu.pl/ogle/ogle4/OCVS/lmc/')
VIZIER_TABLES = {
    **{f'ogle_iii_{i+1}':table for i, table in enumerate(OGLE_III)},
    'macho_variables':'II/247', 'macho_eclipsing':'J/ApJ/663/249',
    'eros2':'J/A+A/566/A43', 'asas_sn':'II/366/catv2021', 'vsx_vizier':'B/vsx/vsx',
    'vista_vmc':'II/375/vmc_dr6',
}


def evidence():
    timing_path = archived(TIMING/'independent_period_report.json')
    colors_path = archived(COLORS/'colors.json')
    timing, colors = read_json(timing_path), read_json(colors_path)
    ra, dec = timing['sky_deg']
    expected = np.array([80.37408444303405, -69.53226684743163])
    if timing['source'] != 820 or not np.allclose([ra, dec], expected, atol=1e-9, rtol=0):
        raise ValueError('Verified timing archive does not refer to WFI01 source 820')
    return dict(patch='wfi01-cadence', source=820, ra_deg=ra, dec_deg=dec), timing, colors, {
        'timing_sha256':sha(timing_path), 'colors_sha256':sha(colors_path),
    }


def gaia(row):
    cols = ('a.source_id,a.ra,a.dec,a.pmra,a.pmdec,a.parallax,a.parallax_error,a.pmra_error,a.pmdec_error,'
            'a.ruwe,a.bp_rp,a.phot_g_mean_mag,a.phot_variable_flag,v.source_id AS vari_summary_id')
    rows = tap_cone((GAIA,), 'gaiadr3.gaia_source AS a LEFT OUTER JOIN gaiadr3.vari_summary AS v '
                    'ON a.source_id=v.source_id', cols, 'a.ra,a.dec', row, RECEIPTS, 'gaia_dr3', radius=30.)
    for match in rows:
        dec = float(match['dec'])
        ra = float(match['ra'])
        dt = 10.91
        if match.get('pmra') and match.get('pmdec'):
            dec += dt*float(match['pmdec'])/3_600_000
            ra += dt*float(match['pmra'])/(3_600_000*np.cos(np.deg2rad(float(match['dec']))))
        match['separation_epoch_2016_arcsec'] = match['separation_arcsec']
        match['separation_arcsec'] = separation(row, ra, dec)
        match['roman_epoch_radec_deg'] = [ra, dec]
    nearby = sorted(rows, key=lambda r:r['separation_arcsec'])
    matches = [r for r in nearby if r['separation_arcsec'] <= CONTEXT]
    ids = [str(int(s['source_id'])) for s in matches]
    details = {}
    if ids:
        tables = {
            'vari_classifier_result':'source_id,best_class_name,best_class_score',
            'vari_eclipsing_binary':'source_id,frequency,frequency_error',
            'vari_short_timescale':'source_id,frequency',
            'vari_ms_oscillator':'source_id,frequency1,fap_g_freq1,amplitude_g_freq1',
            'vari_long_period_variable':'source_id,frequency,frequency_error,amplitude',
            'vari_rrlyrae':'source_id,pf,p1_o',
            'vari_cepheid':'source_id,pf,p1_o',
        }
        for table, fields in tables.items():
            try:
                query = f'SELECT {fields} FROM gaiadr3.{table} WHERE source_id IN ({",".join(ids)})'
                body = request_receipt((GAIA,),dict(REQUEST='doQuery',LANG='ADQL',FORMAT='csv',QUERY=query),
                                       RECEIPTS,f'gaia-{table}')
                reader = csv.DictReader(io.StringIO(body))
                if not reader.fieldnames or 'source_id' not in reader.fieldnames:
                    raise ValueError('No Gaia DR3 source identifier in TAP response')
                details[table] = dict(status='queried',rows=list(reader))
            except (ValueError, RuntimeError, requests.RequestException) as error:
                details[table] = dict(status='unavailable',error=str(error)[:350])
    return dict(matches=matches, nearest=nearby[0] if nearby else None, metadata=details, search_radius_arcsec=30.)


def ogle_tap(row):
    result = tap_cone((OGLE,), 'ogle.objects_all AS a',
                      'a.object_id,a.raj2000 AS ra,a.dej2000 AS dec,a.ogle_vartype,a.subtype,a.period',
                      'a.raj2000,a.dej2000', row, RECEIPTS, 'ogle-ocvs', radius=CONTEXT)
    return dict(matches=sorted(result, key=lambda r:r['separation_arcsec']))


def ogle_public(kind, row):
    payload = request_receipt(tuple(f'{root}{kind}/ident.dat' for root in OGLE_PUBLIC), None,
                              RECEIPTS, f'ogle-iv-{kind}-ident').encode('latin1')
    names, positions = parse_catalog(payload)
    minimum = {'dsct':15_000, 'ecl':63_252}.get(kind, 10)
    if len(names) < minimum:
        raise ValueError(f'Incomplete official {kind} catalogue with {len(names)} rows')
    origin = SkyCoord(row['ra_deg'], row['dec_deg'], unit='deg')
    distances = origin.separation(positions).arcsec
    best = int(np.argmin(distances))
    indices = np.flatnonzero(distances <= CONTEXT)
    matches = [dict(id=names[i], separation_arcsec=float(distances[i]),
                    ra_deg=float(positions[i].ra.deg),dec_deg=float(positions[i].dec.deg)) for i in indices]
    if matches and kind in ('dsct', 'ecl'):
        tables = ('dsct',) if kind == 'dsct' else ('ecl','ell')
        for table in tables:
            body = request_receipt(tuple(f'{root}{kind}/{table}.dat' for root in OGLE_PUBLIC), None,
                                   RECEIPTS, f'ogle-iv-{table}-periods')
            entries = {line.split()[0]:line for line in body.splitlines() if line.startswith('OGLE-')}
            for match in matches:
                if match['id'] in entries:
                    line = entries[match['id']]
                    ranges = ((36,46),(104,114),(172,182)) if table == 'dsct' else ((34,46),)
                    match['periods_days'] = [float(line[lo:hi]) for lo,hi in ranges
                                             if line[lo:hi].strip() and float(line[lo:hi])>0.]
                    match['photometry_record'] = line
    return dict(rows_scanned=len(names),matches=sorted(matches,key=lambda r:r['separation_arcsec']),
                nearest=dict(id=names[best], separation_arcsec=float(distances[best])))


def vizier_cone(name, table, row):
    args = {'-source':table,'-c':f'{row["ra_deg"]:.9f} {row["dec_deg"]:.9f}', '-c.rs':CONTEXT,
            '-out.max':300,'-out.add':'_r,_RAJ2000,_DEJ2000','-out':'**'}
    body = request_receipt(VIZIER_MIRRORS,args,RECEIPTS,name)
    sections = defaultdict(list)
    current = None
    for line in body.splitlines():
        if line.startswith('#Name: '):
            current = line.removeprefix('#Name: ').strip()
            sections[current]
        elif current and line and not line.startswith('#'):
            sections[current].append(line)
    tables = [key for key in sections if key==table or key.startswith(table+'/')]
    if not tables:
        raise ValueError(f'VizieR did not identify {table} in its response')
    matches = []
    for key in tables:
        for fields in csv.DictReader(sections[key],delimiter='\t'):
            values = {k:v.strip() for k,v in fields.items() if isinstance(v,str)}
            try:
                dist = separation(row,values['_RAJ2000'],values['_DEJ2000'])
            except (KeyError,ValueError):
                continue
            if dist <= CONTEXT+.0001:
                matches.append(dict(table=key,separation_arcsec=dist,columns=values))
    return dict(tables=tables, matches=sorted(matches,key=lambda r:r['separation_arcsec']))


def vsx(row):
    matches = official_vsx(row,RECEIPTS)
    for item in matches:
        for a,d in (('RA2000','Declination2000'),('RA','Dec')):
            if item.get(a) and item.get(d):
                item['separation_arcsec'] = separation(row,item[a],item[d])
                break
    return dict(matches=matches, query_radius_arcsec=RADIUS)


def query(record):
    row, _, _, hashes = evidence()
    RECEIPTS.mkdir(exist_ok=True)
    calls = {
        'gaia_dr3':lambda:gaia(row),
        'ogle_ocvs':lambda:ogle_tap(row),
        'simbad':lambda:dict(matches=tap_cone(SIMBAD,'basic AS a','a.main_id,a.ra,a.dec,a.otype',
                                             'a.ra,a.dec',row,RECEIPTS,'simbad',radius=CONTEXT)),
        'aavso_vsx':lambda:vsx(row),
        **{f'ogle_iv_{k}':(lambda kind=k:ogle_public(kind,row)) for k in CLASSES},
        **{n:(lambda name=n, table=t:vizier_cone(name,table,row)) for n,t in VIZIER_TABLES.items()},
    }

    def run(entry):
        name, call = entry
        try:
            return name,dict(status='queried',**call())
        except (ValueError, OSError, RuntimeError, requests.RequestException, ElementTree.ParseError) as error:
            return name,dict(status='unavailable',error=str(error)[:500],matches=[])

    result = {}
    with ThreadPoolExecutor(max_workers=5) as pool:
        for name, response in pool.map(run,calls.items()):
            result[name] = response
            record('source_820_catalog_query','succeeded',catalog=name,availability=response['status'],
                   matches=len(response['matches']),error=response.get('error'))
    path = OUT/'catalog_queries.json'
    write_json(path,dict(source=row, requested_radius_arcsec=RADIUS, context_radius_arcsec=CONTEXT,
                         queried_at_utc=datetime.now(timezone.utc).isoformat(), evidence=hashes, catalogs=result))
    record('source_820_catalog_queries_sealed','succeeded',sha256=sha(path,retries=5))


def scene(colors):
    receipts_path = archived(COLORS/'cutout_receipts.json')
    receipt = read_json(receipts_path)
    stamp = archived(COLORS/colors['measurements'][0]['cutout_path'], COLORS/'SHA256SUMS')
    with asdf.open(stamp,lazy_load=True) as model:
        positions = np.array(model['provenance']['scene_positions_deg'])
    identifiers = [820,*receipt['scene_neighbor_ids']]
    if len(positions) != len(identifiers):
        raise ValueError('Dataset Q stamp and candidate scene have different source counts')
    return dict(zip(identifiers,positions.tolist(),strict=True))


def position(item):
    if 'roman_epoch_radec_deg' in item:
        return item['roman_epoch_radec_deg']
    if item.get('ra') and item.get('dec'):
        return float(item['ra']),float(item['dec'])
    if 'ra_deg' in item:
        return item['ra_deg'],item['dec_deg']
    fields = item.get('columns',{})
    if fields.get('_RAJ2000') and fields.get('_DEJ2000'):
        return float(fields['_RAJ2000']),float(fields['_DEJ2000'])
    for a,d in (('RA2000','Declination2000'),('RA','Dec')):
        if item.get(a) and item.get(d):
            return float(item[a]),float(item[d])
    return None


def positive(value):
    try:
        num = float(value)
    except (ValueError,TypeError):
        return None
    return num if np.isfinite(num) and num > 0 else None


def periods(item, gaia_metadata):
    fields = item.get('columns',item)
    keys = ('period','Period','Per','Per1','Per2','Per3','P1','P2','P3','pf','p1_o')
    values = [p for k in keys if (p := positive(fields.get(k))) is not None]
    values.extend(item.get('periods_days',[]))
    if item.get('source_id'):
        for details in gaia_metadata.values():
            for row in details.get('rows',[]):
                if row['source_id'] == item['source_id']:
                    values.extend(p for k in ('pf','p1_o') if (p := positive(row.get(k))) is not None)
                    values.extend(1/f for k in ('frequency','frequency1') if (f := positive(row.get(k))) is not None)
    return sorted(set(values))


def assess(record):
    source,timing,colors,hashes = evidence()
    queries,query_hash = sealed_stage('catalog_queries.json','source_820_catalog_queries_sealed')
    if queries['source'] != source or queries['evidence'] != hashes:
        raise ValueError('Online catalog receipts do not match the sealed timing and color measurements')
    prior = read_json(archived(STELLAR/'stellar_search_report.json'))
    candidate = next(r for r in prior['blind_periodic'] if r['source']==820 and r['field']=='wfi01-cadence')
    scene_positions = scene(colors)
    fit = timing['primary']['fixed_period']
    reference = fit['period_hours']
    tolerance = .5/fit['span_hours']
    surveys = {}
    table = []
    gaia_metadata = queries['catalogs']['gaia_dr3'].get('metadata',{})
    for name,data in queries['catalogs'].items():
        near = []
        for item in data['matches']:
            coords = position(item)
            distances = sorted((separation(dict(ra_deg=xy[0],dec_deg=xy[1]),*coords),sid)
                               for sid,xy in scene_positions.items()) if coords else []
            nearest = distances[0][1] if distances else None
            offset = item.get('separation_arcsec')
            within = offset is not None and offset <= RADIUS+.0001
            test_periods = [dict(days=p,hours=24*p,
                                 photometric_lobe=abs(1/(24*p)-1/reference)<=tolerance,
                                 doubled_period_lobe=abs(2/(24*p)-1/reference)<=tolerance)
                            for p in periods(item,gaia_metadata if name=='gaia_dr3' else {})]
            fields = item.get('columns',item)
            identifiers = ('id','object_id','source_id','main_id','Name','OID','OGLE','OGLEID','EROS-ID','SrcID')
            identifier = next((fields[k] for k in identifiers if fields.get(k)), None)
            is_variable = (bool(item.get('vari_summary_id') or item.get('phot_variable_flag')=='VARIABLE')
                           if name=='gaia_dr3' else
                           name!='vista_vmc' and (name!='simbad' or item.get('otype') in ('V*','LP*','EB*','RR*','dS*')))
            match = dict(identifier=identifier, separation_arcsec=offset,within_2_arcsec=within,
                         nearest_roman_source=nearest,nearest_roman_offset_arcsec=distances[0][0] if distances else None,
                         variable_record=is_variable,published_periods=test_periods, record=item)
            near.append(match)
            table.append(dict(catalog=name,identifier=identifier,separation_arcsec=offset,
                              within_2_arcsec=within,nearest_roman_source=nearest,
                              nearest_roman_offset_arcsec=match['nearest_roman_offset_arcsec'],
                              variable_record=is_variable,published_period_days=' '.join(str(p['days']) for p in test_periods)))
        surveys[name] = dict(status=data['status'], rows_scanned=data.get('rows_scanned'),
                             matches_in_search_radius=sum(m['within_2_arcsec'] for m in near),
                             matches_with_published_roman_lobe=sum(m['within_2_arcsec'] and m['variable_record']
                                 and any(p['photometric_lobe'] or p['doubled_period_lobe'] for p in m['published_periods'])
                                 for m in near), neighbors=near,nearest=data.get('nearest'))
    if table:
        csv_output(OUT/'catalog_neighbors.csv',table)
    report = OUT/'catalog_assessment.json'
    write_json(report,dict(source=source,query_sha256=query_hash,evidence=hashes,surveys=surveys,
                           gaia_variability_tables=gaia_metadata,scene_positions_deg=scene_positions,
                           match_radius_arcsec=RADIUS,context_radius_arcsec=CONTEXT,
                           roman_timing=dict(fit,**{'alternating_minima':timing['primary']['alternating_minima'],
                                                   'period_comparison_half_width_cycles_per_hour':tolerance}),
                           dataset_q=dict(colors=colors['ab_colors'],continuum=colors['continuum_check'],
                                          phase_scale_per_band_mag=colors['phase_scale_per_band_mag'],
                                          magnitudes_ab={b:dict(mag=m['ab_mag'],error=m['ab_mag_error'])
                                            for b,m in colors['bands'].items() if m['status']=='measured'}),
                           prior_ogle_short_matches=candidate['short_catalog_matches']))
    record('source_820_catalog_assessment','succeeded',sha256=sha(report,retries=5),
           queried=sum(s['status']=='queried' for s in surveys.values()),
           positional_rows=sum(s['matches_in_search_radius'] for s in surveys.values()),
           matching_period_rows=sum(s['matches_with_published_roman_lobe'] for s in surveys.values()))


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('stage', choices=('query','assess'))
    stage = parser.parse_args().stage
    with (progress_run(LEDGER, f'roman_lmc_source_820_catalogs_{stage}') as record,
          resource_log(OUT/f'{stage}_resources.csv', working_set_guard=True) as resources):
        try:
            if stage == 'query':
                query(record)
            else:
                assess(record)
        finally:
            record('resource_monitor','succeeded',**resources)
    if stage == 'assess':
        seal_results()


if __name__ == '__main__':
    main()
