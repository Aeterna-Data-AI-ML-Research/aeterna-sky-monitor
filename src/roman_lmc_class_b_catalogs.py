"""Certificate-aware offline catalog matching for Sprint B."""
import csv
from datetime import datetime
from io import StringIO
import json
from pathlib import Path

from astropy import units as u
from astropy.coordinates import SkyCoord
from astropy.time import Time

from roman_lmc_confirmation import archived
from roman_lmc_source_820_catalogs import periods

ASSOCIATION, CONTEXT = 2.0, 5.0
MISS = 'MISS_REQUIRES_STAGE_A_FETCH'
OGLE_CLASSES = ('acep', 'cep', 'dsct', 'ecl', 'hb', 'rrlyr', 't2cep')
ROSTER = frozenset(['gaia_dr3', 'ogle_ocvs', 'simbad', 'aavso_vsx', 'macho_variables', 'macho_eclipsing',
                    'eros2', 'asas_sn', 'vsx_vizier', 'vista_vmc', *(f'ogle_iv_{c}' for c in OGLE_CLASSES),
                    *(f'ogle_iii_{i}' for i in range(1, 9))])
SIMBAD_VARIABLE = frozenset(('v*', 'pu*', 'eb*', 'lp*', 'rr*', 'ds*', 'ce*', 'mi*', 'sr*', 'ro*',
                              'be?', 'be*', 'em*', 'cv?', 'cv*', 'hb*', 'rr?', 'eb?', 'v?'))


def verified_json(path):
    return json.loads(archived(path).read_text())


def input_path(configured):
    path = Path(configured)
    if path.is_absolute() or '..' in path.parts:
        raise ValueError(f'Unsafe archive path: {configured}')
    return (Path('/') if path.parts[0] == 'roman-sweep' else Path('/repo')) / path


def variable_type(catalog, row):
    if catalog == 'simbad':
        return row['otype'].strip().casefold() in SIMBAD_VARIABLE
    if catalog == 'gaia_dr3':
        return row.get('phot_variable_flag') == 'VARIABLE' or bool(row.get('vari_summary_id'))
    return catalog != 'vista_vmc'


def coords(row, *, catalog, epoch):
    fields = row.get('columns', row)
    for x, y in (('ra', 'dec'), ('_RAJ2000', '_DEJ2000'), ('RAJ2000', 'DEJ2000'),
                 ('ra_deg', 'dec_deg'), ('RA2000', 'Declination2000'), ('RA', 'Dec')):
        if fields.get(x) not in (None, '') and fields.get(y) not in (None, ''):
            result = SkyCoord(float(fields[x]), float(fields[y]), unit='deg')
            break
    else:
        raise ValueError(f'Catalog record lacks a numeric ICRS position: {catalog}, {row}')
    pmra, pmdec = fields.get('pmra', fields.get('pmRA')), fields.get('pmdec', fields.get('pmDE'))
    ref = fields.get('ref_epoch', fields.get('Epoch'))
    if ref in (None, '') and catalog == 'gaia_dr3':
        ref = 2016.0
    if all(value not in (None, '') for value in (pmra, pmdec, ref)):
        moving = SkyCoord(result.ra, result.dec, pm_ra_cosdec=float(pmra) * u.mas / u.yr,
                          pm_dec=float(pmdec) * u.mas / u.yr, obstime=Time(float(ref), format='jyear'))
        return moving.apply_space_motion(new_obstime=epoch), True
    return result, False


def match(source, queries, epoch, coverage, period_h=None, span_h=None):
    target = SkyCoord(source['ra_deg'], source['dec_deg'], unit='deg')
    context = []
    for name, group in sorted(queries.items()):
        if group['status'] != 'queried':
            raise ValueError(f'{name} frozen receipt is {group["status"]}')
        for row in group['matches']:
            obj, epoch_corrected = coords(row, catalog=name, epoch=epoch)
            sep = float(obj.separation(target).arcsec)
            if sep > CONTEXT:
                continue
            fields = row.get('columns', row)
            identifier = next((str(fields[k]) for k in ('id', 'object_id', 'source_id', 'main_id',
                               'Name', 'OID', 'OGLEID', 'EROS-ID', 'SrcID', 'OGLE') if fields.get(k)), None)
            published = [24 * p for p in periods(row, group.get('metadata', {}))]
            lobe = bool(period_h and span_h and any(
                abs(harmonic / p - 1 / period_h) <= .5 / span_h for p in published for harmonic in (1, 2)))
            context.append(dict(catalog=name, identifier=identifier, otype=row.get('otype'),
                                separation_arcsec=sep, epoch_corrected=epoch_corrected,
                                within_association=sep <= ASSOCIATION,
                                variability_candidate_flag=variable_type(name, row),
                                catalog_periods_h=published, period_or_2p_in_lobe=lobe))
    matched = [r for r in context if r['within_association'] and r['variability_candidate_flag']]
    covered = {k for k, radius in coverage.items() if radius >= ASSOCIATION}
    complete = ROSTER <= covered
    return dict(catalog_cache_status='HIT_25_CATALOG_ASSOCIATION' if complete else MISS,
                context_coverage_complete=all(coverage.get(k, 0) >= CONTEXT for k in ROSTER),
                catalogs_with_association_coverage=len(ROSTER & covered), context=sorted(context, key=lambda r:r['separation_arcsec']),
                variable_matches_within_2_arcsec=len(matched), associations=matched,
                novelty_status='VETO_KNOWN_VARIABLE' if matched else
                ('NO_ASSOCIATION_IN_FROZEN_25' if complete else 'NOVELTY_PENDING_CATALOG_COVERAGE'))


def catalog_inputs(settings):
    stage = settings['stage_b']
    q820 = input_path(stage['source_820_catalogs'])
    pair = input_path(stage['pair_catalogs'])
    q58529 = input_path(stage['source_58529_catalogs'])
    queries = verified_json(q820 / 'catalog_queries.json')
    assert set(queries['catalogs']) == ROSTER and len(ROSTER) == 25
    simbad = json.loads(archived(q820 / 'catalog_receipts/simbad-1.json', q820 / 'SHA256SUMS').read_text())
    assert simbad['status'] == 200
    archived_rows = list(csv.DictReader(StringIO(simbad['body'])))
    assert {r['main_id']:r['otype'] for r in archived_rows} == {
        r['main_id']:r['otype'] for r in queries['catalogs']['simbad']['matches']}
    coverage = {k:queries['context_radius_arcsec'] for k in ROSTER}
    coverage['aavso_vsx'] = queries['catalogs']['aavso_vsx']['query_radius_arcsec']
    output = {'WFI01-820': (queries['source'], queries['catalogs'], coverage)}
    assess = verified_json(pair / 'assess.json')
    for field, source in (('WFI09', 180283), ('WFI05', 83636)):
        saved = verified_json(pair / f'cones-{field}.json')
        entries = saved['queries']
        entries['aavso_vsx'] = entries.pop('vsx')
        coverage = {k:10.0 for k in entries}
        coverage['aavso_vsx'] = entries['aavso_vsx'].get('query_radius_arcsec', 2.)
        for k in OGLE_CLASSES:
            nearest = assess[field]['ogle'][k]
            assert nearest['rows'] > 0 and nearest['offset'] > CONTEXT, nearest
            # A checked complete table whose nearest object lies beyond the cone.
            coverage[f'ogle_iv_{k}'] = CONTEXT
        output[f'{field}-{source}'] = saved['row'], entries, coverage
    saved = verified_json(q58529 / 'catalogs.json')['WFI04']
    nominal = next(r for r in verified_json(q58529 / 'freeze.json')['target_list']
                   if r['field'] == 'WFI04' and r['source'] == 58529)
    saved['ogle_ocvs'] = saved.pop('ogle')
    xy = nominal['sky']
    output['WFI04-58529'] = dict(ra_deg=xy[0], dec_deg=xy[1]), saved, {k:5.0 for k in saved}
    return output


def regress(inputs, epoch):
    trial = {}
    for name, (coordinates, queries, coverage) in inputs.items():
        trial[name] = match(coordinates, queries, epoch, coverage)
    assert trial['WFI01-820']['variable_matches_within_2_arcsec'] == 0
    context = trial['WFI01-820']['context']
    for identifier, offset in (('OGLE LMC-LPV-45339', 2.768), ('OGLE J052130.48-693156.9', 3.744)):
        row = next(r for r in context if r['catalog'] == 'simbad' and r['identifier'] == identifier)
        assert row['variability_candidate_flag'] and abs(row['separation_arcsec'] - offset) < .002
    e = next(r for r in trial['WFI05-83636']['associations'] if r['catalog'] == 'eros2')
    assert abs(e['separation_arcsec'] - .637) < .002
    assert trial['WFI09-180283']['variable_matches_within_2_arcsec'] == 0
    return trial


def reference_epoch(config):
    return Time(datetime.fromisoformat(config['provenance_metadata']['reference_epoch_utc']))
