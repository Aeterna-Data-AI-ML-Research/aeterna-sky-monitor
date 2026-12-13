"""Collect and assess the frozen catalog evidence for WFI09-184508 only."""
import csv
from concurrent.futures import ThreadPoolExecutor
from datetime import datetime, timezone
import hashlib
import io
import json
from pathlib import Path
import sqlite3
import sys
from zipfile import ZipFile
from xml.etree import ElementTree

import requests

from expanded_sample import write_json
from progress import progress_run
from real_photometry import resource_log
from roman_dense_cutouts import sha
from roman_lmc_confirmation import archived
from roman_lmc_repeat_catalogs import VSX
import roman_lmc_source_820_catalogs as catalogs
import roman_verification_archive as timing


REPO = Path('/repo')
RELEASE = REPO/'docs/dataset/zenodo_wfi09_184508_v1'
PLAN = REPO/'outputs/roman-verification-followup/20261212T163500Z/184508/input'
CLOCK = REPO/'outputs/roman-lmc-180283-review/20261212T140500Z'
RESULTS = Path('/work/results')
RAW = RESULTS/'catalog_receipts'
ASSOCIATION = 2.
CONTEXT = 5.
QUERY_INPUT = Path('/query')
ASSESSMENT_INPUT = Path('/assessment')
TARGET_ARCHIVE = REPO/'tmp/zenodo_other_discoveries_v1/zenodo_wfi09_184508_v1.zip'
FOOTPRINTS = REPO/'outputs/roman-lmc-phase/20261211T054459Z/lead_m_products.json'


def inputs():
    build = archived(RELEASE/'provenance/build.json', RELEASE/'SHA256SUMS')
    freeze = archived(RELEASE/'data/derived/phase_transfer_freeze.json', RELEASE/'SHA256SUMS')
    plan = archived(PLAN/'run.json')
    scene = archived(RELEASE/'provenance/scene_index.json', RELEASE/'SHA256SUMS')
    build_data, freeze_data, plan_data, scene_data = (json.loads(p.read_text()) for p in (build, freeze, plan, scene))
    source = dict(source=184508, candidate_id='WFI09-184508', patch='wfi09-development',
                  ra_deg=build_data['ra_deg'], dec_deg=build_data['dec_deg'])
    periods = freeze_data['original_to_additional']['periods_hours']
    if (build_data['source'] != source['candidate_id'] or plan_data['candidate_id'] != source['candidate_id']
            or any(plan_data['icrs_coords'][k] != source[k] for k in ('ra_deg', 'dec_deg'))
            or plan_data['waveform_periods_h'] != periods):
        raise ValueError('Target coordinates or locked periods disagree across archived inputs')
    return source, periods, plan_data, scene_data, {str(p.relative_to(REPO)): sha(p) for p in (build, freeze, plan, scene)}


def query_vsx(source):
    args = dict(view='api.list', ra=f'{source["ra_deg"]:.9f}', dec=f'{source["dec_deg"]:.9f}',
                radius=f'{CONTEXT/3600:.12f}', format='xml')
    body = catalogs.request_receipt((VSX,), args, RAW, 'aavso_vsx')
    xml = ElementTree.fromstring(body)
    if 'VSXObject' not in xml.tag:
        raise ValueError(f'Unrecognized VSX root {xml.tag}')
    matches = []
    for row in xml:
        if row.tag.rsplit('}', 1)[-1] not in ('VSXObject', 'Object'):
            continue
        item = {v.tag.rsplit('}', 1)[-1]: v.text for v in row}
        coords = catalogs.position(item)
        if coords is None:
            raise ValueError('VSX returned a row without parseable coordinates')
        matches.append(dict(item, separation_arcsec=catalogs.separation(source, *coords)))
    return dict(matches=matches, search_radius_arcsec=CONTEXT)


def collect(record):
    source, _, _, _, hashes = inputs()
    RAW.mkdir()
    catalogs.RECEIPTS = RAW
    calls = {
        'gaia_dr3': lambda: catalogs.gaia(source),
        'ogle_ocvs': lambda: catalogs.ogle_tap(source),
        'simbad': lambda: dict(matches=catalogs.tap_cone(catalogs.SIMBAD, 'basic AS a',
            'a.main_id,a.ra,a.dec,a.otype', 'a.ra,a.dec', source, RAW, 'simbad', radius=CONTEXT)),
        'aavso_vsx': lambda: query_vsx(source),
        **{f'ogle_iv_{kind}': (lambda k=kind: catalogs.ogle_public(k, source)) for kind in catalogs.CLASSES},
        **{name: (lambda n=name, t=table: catalogs.vizier_cone(n, t, source))
           for name, table in catalogs.VIZIER_TABLES.items()},
    }
    if len(calls) != 25:
        raise ValueError('Catalog configuration no longer contains 25 checks')

    def run(pair):
        name, call = pair
        try:
            return name, dict(status='queried', **call())
        except (ValueError, OSError, RuntimeError, requests.RequestException, ElementTree.ParseError) as error:
            return name, dict(status='unavailable', error=str(error))

    responses = {}
    with ThreadPoolExecutor(max_workers=5) as pool:
        for name, result in pool.map(run, calls.items()):
            responses[name] = result
            record('catalog_query', 'succeeded', catalog=name, availability=result['status'], error=result.get('error'))
            print(name, result['status'], len(result['matches']) if 'matches' in result else result['error'], flush=True)
    write_json(RESULTS/'catalog_queries.json', dict(source=source, evidence=hashes, requested_radius_arcsec=ASSOCIATION,
        context_radius_arcsec=CONTEXT, queried_at_utc=datetime.now(timezone.utc).isoformat(), catalogs=responses))


def assess(record):
    source, periods, plan, scene, hashes = inputs()
    query = archived(QUERY_INPUT/'catalog_queries.json')
    data = json.loads(query.read_text())
    if data['source'] != source or data['evidence'] != hashes or data['context_radius_arcsec'] != CONTEXT:
        raise ValueError('The sealed online query does not match this source, cone, and timing freeze')
    files = (QUERY_INPUT/'SHA256SUMS').read_text().splitlines()
    for line in files:
        digest, name = line.split('  ', 1)
        path = QUERY_INPUT/name
        if sha(path) != digest:
            raise ValueError(f'The query evidence checksum changed at {path}')
    if len(data['catalogs']) != 25:
        raise ValueError('The query receipt does not list the complete 25 checks')
    visits = plan['fit_visits'] + plan['test_visits']
    clocks = archived(CLOCK/'clock.csv')
    states = archived(REPO/timing.STAGED_STATES, REPO/timing.STAGED_STATES.parents[1]/'SHA256SUMS')
    timing.clock = {r['visit']: r for r in timing.rows(clocks)}
    times, _ = timing.read_clock(visits, (source['ra_deg'], source['dec_deg']))
    span = float(max(times)-min(times))
    width = 1/span
    scene_positions = {part['label']: part['sky'] for part in scene['components']}
    gaia = data['catalogs']['gaia_dr3'].get('metadata', {})
    surveys = {}
    rows = []
    for name, entry in data['catalogs'].items():
        neighbors = []
        for item in entry.get('matches', []):
            coords = catalogs.position(item)
            offset = item['separation_arcsec']
            if coords is None or not 0 <= offset <= CONTEXT+.0001:
                raise ValueError(f'Invalid context association in {name}')
            fields = item.get('columns', item)
            ids = ('id','object_id','source_id','main_id','Name','Name_VSX','OID','OGLE','OGLEID','EROS-ID','SrcID')
            identifier = next((fields[key] for key in ids if fields.get(key)), None)
            if name == 'gaia_dr3':
                in_vari_table = any(r.get('source_id') == item['source_id']
                                    for table in gaia.values() for r in table.get('rows', []))
                variable = bool(item.get('vari_summary_id') or item.get('phot_variable_flag') == 'VARIABLE' or in_vari_table)
            elif name == 'vista_vmc':
                variable = fields.get('Var') == '1'
            elif name == 'simbad':
                variable = item.get('otype') in {'V*', 'LP*', 'EB*', 'RR*', 'dS*', 'Pu*', 'Ce*'}
            else:
                variable = True
            published = catalogs.periods(item, gaia if name == 'gaia_dr3' else {})
            tests = [dict(roman_period_hours=p*multiple, mode=i+1, multiple=multiple,
                          catalog_period_days=known, frequency_delta_cycles_per_hour=abs(1/(p*multiple)-1/(24*known)))
                     for known in published for i,p in enumerate(periods) for multiple in (1,2)]
            matches = [test for test in tests if test['frequency_delta_cycles_per_hour'] <= width]
            nearest, best = min((catalogs.separation(dict(ra_deg=xy[0],dec_deg=xy[1]), *coords), label)
                                for label, xy in scene_positions.items())
            neighbor = dict(catalog=name, identifier=identifier, separation_arcsec=offset,
                            within_2_arcsec=offset<=ASSOCIATION, nearest_roman_source=best,
                            nearest_roman_offset_arcsec=nearest, variable_record=variable,
                            published_period_days=' '.join(map(str, published)), period_or_2p_match=bool(variable and matches))
            rows.append(neighbor)
            neighbors.append(dict(**neighbor, period_comparisons=tests, record=item))
        surveys[name] = dict(status=entry['status'], error=entry.get('error'), rows_scanned=entry.get('rows_scanned'),
                             neighbors=neighbors, nearest=entry.get('nearest'))
    done = sum(r['status']=='queried' for r in surveys.values())
    missing_period = [row for row in rows if row['variable_record'] and not row['published_period_days']]
    gaia_ok = all(g['status']=='queried' for g in gaia.values())
    known = [r for r in rows if r['variable_record'] and r['within_2_arcsec']]
    context_matches = [r for r in rows if r['period_or_2p_match']]
    complete = done==25 and gaia_ok and not missing_period
    report = dict(source=source, match_radius_arcsec=ASSOCIATION, context_radius_arcsec=CONTEXT,
                  evidence=hashes, query_sha256=sha(query), clock_sha256=sha(clocks), spacecraft_sha256=sha(states),
                  catalog_audit_complete=complete, cumulative_checks_requested=25, catalogs_queried_count=done,
                  known_variable_matches_within_association_cone=len(known),
                  period_or_2p_match_in_context_cone=bool(context_matches), cataloged_variables_without_period=missing_period,
                  nearest_catalog_source_arcsec=min((r['separation_arcsec'] for r in rows),default=None),
                  frequency_half_width_cycles_per_hour=width, bjd_tdb_span_hours=span, locked_periods_hours=periods,
                  gaia_variability_tables=gaia, surveys=surveys)
    with (RESULTS/'catalog_neighbors.csv').open('w', newline='') as stream:
        writer = csv.DictWriter(stream, fieldnames=('catalog','identifier','separation_arcsec','within_2_arcsec',
            'nearest_roman_source','nearest_roman_offset_arcsec','variable_record','published_period_days','period_or_2p_match'))
        writer.writeheader()
        writer.writerows(rows)
    write_json(RESULTS/'catalog_assessment.json', report)
    record('catalog_assessment', 'succeeded', complete=complete, queried=done, context_records=len(rows),
           association_variables=len(known), context_matches=len(context_matches), span_h=span)


def verify_input_cutouts(record, visits):
    sidecar = TARGET_ARCHIVE.with_suffix('.zip.sha256')
    declared, name = sidecar.read_text().split()
    actual = sha(TARGET_ARCHIVE)
    if name != TARGET_ARCHIVE.name or actual != declared:
        raise ValueError(f'Release ZIP checksum changed at {TARGET_ARCHIVE}')
    prefix = TARGET_ARCHIVE.stem+'/'
    with ZipFile(TARGET_ARCHIVE) as bundle:
        manifest = [line.split('  ', 1) for line in bundle.read(prefix+'SHA256SUMS').decode().splitlines()]
        cutouts = {name: digest for digest,name in manifest if name.startswith('cutouts/dataset_')}
        if not cutouts:
            raise ValueError(f'No native-cutout members in {TARGET_ARCHIVE}')
        for filename, expected in cutouts.items():
            if hashlib.sha256(bundle.read(prefix+filename)).hexdigest() != expected:
                raise ValueError(f'Native-cutout SHA-256 mismatch at {TARGET_ARCHIVE}!/{prefix+filename}')
        indexes = list(csv.DictReader(io.StringIO(bundle.read(prefix+'cutouts/manifest.csv').decode())))
    if any(cutouts.get(row['bundle_path']) != row['sha256'] for row in indexes):
        raise ValueError(f'Unverified native-cutout mapping in {TARGET_ARCHIVE}!/{prefix}cutouts/manifest.csv')
    m = [r for r in indexes if r['program_id']=='1018']
    q = [r for r in indexes if r['program_id']=='1006']
    absent = sorted(set(visits) - {row['visit'] for row in m})
    if absent:
        raise ValueError(f'Missing native exposure entries in {TARGET_ARCHIVE}!/{prefix}cutouts/manifest.csv: {absent}')
    result = dict(archive=str(TARGET_ARCHIVE.relative_to(REPO)), sha256=actual, native_member_files=len(cutouts),
                  dataset_m_native_rows=len(m), dataset_q_native_rows=len(q), verified_frozen_visits=len(visits))
    record('native_cutout_sha256', 'succeeded', **result)
    return result


def strict_preflight(record):
    source, periods, plan, _, hashes = inputs()
    catalog = archived(ASSESSMENT_INPUT/'catalog_assessment.json')
    assessment = json.loads(catalog.read_text())
    if assessment['source'] != source or assessment['evidence'] != hashes or not assessment['catalog_audit_complete']:
        raise ValueError(f'The required catalog audit is incomplete or refers to another evidence set at {catalog}')
    record('catalog_intake', 'succeeded', checks=assessment['catalogs_queried_count'], sha256=sha(catalog),
           association_variables=assessment['known_variable_matches_within_association_cone'],
           context_period_match=assessment['period_or_2p_match_in_context_cone'])
    discovery, holdout = plan['fit_visits'], plan['test_visits']
    visits = discovery + holdout
    if not set(discovery).isdisjoint(holdout) or len(set(visits)) != len(visits):
        raise ValueError('Duplicate or overlapping frozen exposures')
    record('frozen_split', 'succeeded', seed=20261213, discovery=len(discovery), holdout=len(holdout), duplicates=0)
    cutout_summary = verify_input_cutouts(record, visits)
    path = archived(FOOTPRINTS)
    footprints = json.loads(path.read_text())
    early = [row for row in footprints if row['block']==1 and row['status']=='verified']
    if not early:
        raise ValueError(f'Missing verified early footprint rows at {path}')
    early_target = sorted({row['visit'] for row in early for result in row['results'] if result['source']==184508})
    late_target = sorted({row['visit'] for row in footprints if row['block']==2
                          for result in row['results'] if result['source']==184508})
    reason = 'The requested 12.6-day alias baseline is absent from the sealed source observations.'
    span = assessment['bjd_tdb_span_hours']
    if early_target or span >= 12.6 * 24:
        raise ValueError('Additional target coverage exists. Review the source-specific freeze before selecting any new visits.')
    diagnostic = dict(status='ABORTED_MISSING_REQUESTED_TIMING_BASELINE', reason=reason, candidate=source,
                      catalog_audit_complete=True, catalog_assessment_sha256=sha(catalog), frozen_periods_hours=periods,
                      requested_baseline_days=12.6, observed_bjd_tdb_span_hours=span,
                      early_footprint_receipt=str(path.relative_to(REPO)), early_footprint_sha256=sha(path),
                      verified_early_products=len(early), early_products_by_detector={key: sum(r['detector']==key for r in early)
                          for key in sorted({r['detector'] for r in early})}, early_target_product_count=len(early_target),
                      late_followup_target_visits=len(late_target), native_cutouts=cutout_summary,
                      science_executed=False, comparison_selection_audited=False, prior_pixel_history_assessed=False)
    write_json(RESULTS/'preflight.json', diagnostic)
    record('requested_epoch_coverage', 'failed', **{k:v for k,v in diagnostic.items() if k!='status'})
    print(f'{reason} {len(early)} verified early products, {len(early_target)} target cutouts. '
          f'Frozen BJD_TDB span {span:.5f} hours. Evidence {path}.', file=sys.stderr, flush=True)


def seal_outputs():
    paths = sorted(path for path in RESULTS.rglob('*') if path.is_file())
    (RESULTS/'SHA256SUMS').write_text(''.join(f'{sha(path)}  {path.relative_to(RESULTS)}\n' for path in paths))


def main():
    RESULTS.mkdir(parents=True)
    stage = sys.argv[1]
    stages = {'query': collect, 'assess': assess, 'preflight': strict_preflight}
    database = RESULTS/'progress.sqlite3'
    with progress_run(database, f'WFI09-184508 catalog {stage}') as record:
        with resource_log(RESULTS/'resources.csv', working_set_guard=True) as resources:
            stages[stage](record)
        record('resources', 'succeeded', **resources)
    with sqlite3.connect(database) as conn:
        if conn.execute('PRAGMA integrity_check').fetchall() != [('ok',)] or conn.execute('PRAGMA foreign_key_check').fetchall():
            raise RuntimeError('Invalid catalog SQLite ledger')
    write_json(RESULTS/'sqlite_verification.json', dict(integrity_check='ok', foreign_key_violations=0))
    seal_outputs()
    if stage == 'preflight':
        sys.exit(1)


if __name__ == '__main__':
    main()
