"""Audit and assemble a Phase A bundle with physically separate blind inputs."""
from collections import defaultdict
import json
import shutil
import sqlite3
import tarfile

import numpy as np

from known_objects_phase_a_photometry import canonical_cold, write_csv
from roman_dense_cutouts import sha
from roman_lmc_class_io import save_bytes, write_json
from roman_lmc_class_v2_stages import Archive
from roman_lmc_discovery_pixels import save_npz


QUALITY_FIELDS = (
    'visit','alias','bjd_tdb_day','t_hours','saturated','core_usable','aperture_rate','aperture_error',
    'neighbor_subtracted_rate','neighbor_subtracted_error','neighbor_contamination_rate',
    'core_error_inflation','scene_chi2_red','quality','quality_detail',
)
STATUS_FIELDS = ('alias','exact_id','detector','source','usable_visits','span_hr',
                 'saturated_visit_frac','catalog_groups_complete','manifest_visits','native_visits',
                 'saturation_visits_audited','status')
EXPECTATIONS = {
    'VAL-12':'Recover the archived RRab-like signal. Check the reported OGLE-LMC-RRLYR-11285 association independently.',
    'VAL-13':'Apply the catalog veto for associated EROS-2 lm0010n24210. Evaluate blend localization independently.',
    'VAL-14':'Recover the archived periodic signal. Check localization and both known catalog neighbors.',
    'VAL-15':'Recover the archived periodic signal. Run the frozen rival-neighbor localization test.',
}
ARCHIVE_MEMBERS = ('stage_a_manifest.json','stage_a_budget.json','transport_preflight.json',
                   'mast_metadata_receipt.json','acquisition_status.json','control_range_manifest.json',
                   'combined_stage_a_budget.json','control_acquisition_status.json')


def read(path):
    return json.loads(path.read_text())


def photo_rows(output):
    rows = defaultdict(list)
    for path in sorted((output/'photometry').glob('*.json')):
        visit = read(path)
        for item in visit['rows']:
            rows[item['alias']].append(dict(item,visit=visit['visit']))
    return rows


def stat(value):
    return round(float(value),9) if value is not None else None


def coverage(output, roster, measured):
    plan = defaultdict(int)
    manifest = output/'stage_a_manifest.json'
    if manifest.is_file():
        for row in read(manifest):
            plan[row['tile_id']] += 1
    rows = []
    for target in roster:
        alias = target['alias']
        catalog = output/'private/catalog_cones'/f'{alias}.json'
        groups = read(catalog)['complete_groups'] if catalog.is_file() else 0
        if target['role']=='local':
            file = output/'local_anchors'/f'{alias}.json'
            local = read(file) if file.is_file() else {}
            external = alias in ('VAL-17','VAL-18')
            has_native = local.get('native_visits',0)>0
            if external and local.get('native_visits')!=local.get('usable_visits'):
                has_native = False
            rows.append(dict(alias=alias,exact_id=target['exact_id'],detector=target['detector'],
                        source='MAST_cutout' if external else 'local',
                        usable_visits=local.get('usable_visits'),span_hr=stat(local.get('span_hr')),
                        saturated_visit_frac=stat(local.get('saturated_visit_frac')),catalog_groups_complete=groups,
                        manifest_visits=None,native_visits=local.get('native_visits',0),
                        saturation_visits_audited=local.get('saturation_visits_audited'),
                        status='verified' if has_native else 'local_pixels_pending'))
            continue
        records = measured[alias]
        quality = [r for r in records if r['quality']=='accepted' and r['neighbor_subtracted_error']>0]
        exposure = [r for r in records if 'saturated' in r]
        times = [r['t_hours'] for r in quality]
        status = 'acquisition_or_photometry_pending'
        if len(records)==plan[alias] and records:
            status = 'complete' if times else 'complete_no_usable_visits'
        rows.append(dict(alias=alias,exact_id=target['exact_id'],detector=target['detector'],source='MAST_cutout',
                    usable_visits=len(quality),span_hr=stat(np.ptp(times)) if times else None,
                    saturated_visit_frac=stat(sum(r['saturated'] for r in exposure)/len(exposure)) if exposure else None,
                    catalog_groups_complete=groups,manifest_visits=plan[alias],native_visits=len(exposure),
                    saturation_visits_audited=len(exposure),status=status))
    return rows


def published(target, catalog):
    alias = target['alias']
    if alias=='VAL-13':
        eros = [r for r in catalog['catalogs']['eros2']['matches']
                if r['columns'].get('EROS-ID')=='lm0010n24210']
        if len(eros)!=1 or not eros[0]['within_association']:
            raise ValueError('The expected EROS-2 veto association did not reproduce')
        match = eros[0]
        fields = match['columns']
        return dict(catalog_id=fields['EROS-ID'],separation_arcsec=match['separation_arcsec'],
                    period_hours_catalog=[24*float(fields['Per'])],catalog_class=fields['Vclass'],
                    i_amplitude_mag=None)
    ident = 'OGLE-LMC-RRLYR-11285' if alias=='VAL-12' else target['exact_id']
    matches = [r for key,item in catalog['catalogs'].items() if key.startswith('ogle_iv_')
               for r in item.get('matches',[]) if r.get('id')==ident]
    record = matches[0] if matches else None
    if record is None:
        return dict(catalog_id=None,period_hours_catalog=None,i_amplitude_mag=None)
    text = record.get('photometry_record','')
    slices = {'DSCT':(71,76),'RRLYR':(70,75),'ECL':(62,67)}
    start,end = slices[ident.split('-')[2]]
    amplitude = float(text[start:end]) if text[start:end].strip() not in ('','-') else None
    result = dict(catalog_id=ident,separation_arcsec=record['separation_arcsec'],
                  period_hours_catalog=[24*p for p in record.get('periods_days',[])],i_amplitude_mag=amplitude,
                  i_amplitude_definition='peak-to-peak' if ident.split('-')[2]!='ECL' else 'primary eclipse depth')
    if ident.split('-')[2]=='ECL':
        field = text[68:73].strip()
        result['i_secondary_depth_mag'] = float(field) if field not in ('','-') else None
    return result


def sealed_truth(roster,output,bundle):
    rows = []
    for target in roster:
        alias = target['alias']
        catalog = read(output/'private/catalog_cones'/f'{alias}.json')
        expectation = EXPECTATIONS.get(alias, 'Negative control candidate. Expect no promotion.' if
                                      target['expected_class']=='quiet' else
                                      'Recover the cataloged variability if usable. Apply the known-variable catalog veto.')
        reference = published(target,catalog)
        if target['role']=='cold' and (not reference['period_hours_catalog'] or
                                       reference['i_amplitude_mag'] is None):
            raise ValueError(f'{alias} is missing its exact published period or amplitude')
        rows.append(dict(target,**reference,expected_phase_b=expectation))
    write_json(bundle/'ground_truth_sealed.json',dict(targets=rows,catalog_groups=25))


def chronology(curves,blind):
    visits = sorted({str(visit) for _,_,curve,_ in curves for visit in curve['visits']})
    index = {v:i for i,v in enumerate(visits)}
    arrays = defaultdict(list)
    offsets = [0]
    stars,provenance = [],[]
    for field,(alias,detector,values,rule) in enumerate(curves):
        visit = values['visits']
        t,arm = values['t'],values['arm']
        if len(set(visit))!=len(visit) or np.any(np.diff(t)<=0):
            raise ValueError(f'{alias} has invalid absolute chronology')
        if len(t) and min(np.count_nonzero(arm==0),np.count_nonzero(arm==1))<12:
            raise ValueError(f'{alias} has inadequate untouched chronological support')
        visit_codes = np.asarray([index[v] for v in visit],dtype=np.int64)
        for name,column in dict(t=t,visit=visit_codes,arm=arm.astype(np.int8),y=values['y'],error=values['error'],
                                field=np.full(len(t),field,dtype=np.int64),
                                source=np.full(len(t),field+1,dtype=np.int64)).items():
            arrays[name].append(np.asarray(column))
        stars.append(dict(star_uid=alias,detector=detector,visits=len(visit),rule=rule))
        provenance.append(dict(star_uid=alias,field=alias,source=field+1))
        offsets.append(offsets[-1]+len(t))
    save_npz(blind/'canonical.npz',visits=np.asarray(visits),fields=np.array([s['star_uid'] for s in stars]),
             offsets=np.asarray(offsets),**{name:np.concatenate(col) for name,col in arrays.items()})
    eligible = sum(star['visits']>0 for star in stars)
    write_json(blind/'ingest.json',dict(time_scale='BJD_TDB',jd_zero=2461374.5,stars=stars,eligible=eligible,
                                       measurements=offsets[-1],scope='phase_a_blind_19'))
    write_csv(blind/'star_provenance.csv',provenance,('star_uid','field','source'))
    archive = Archive(blind)
    if len(archive.eligible())!=eligible or list(archive.uid_index)!=[s['star_uid'] for s in stars]:
        raise ValueError('Sprint B archive reader did not preserve the frozen anonymous Phase A roster')
    for i in archive.eligible():
        times,visit_codes,flux,arm = archive.curve(i)
        recovered = archive.arrays['visits'][visit_codes]
        if not np.array_equal(recovered,curves[i][2]['visits']) or not np.isfinite(flux).all():
            raise ValueError(f'Sprint B read-back failed for {stars[i]["star_uid"]}')
        if np.max(times[arm==0]) >= np.min(times[arm==1]):
            raise ValueError(f'Chronological holdout leaked for {stars[i]["star_uid"]}')


def files_archive(path,paths,root):
    with tarfile.open(path,'w') as tar:
        for file in sorted(paths):
            tar.add(file,arcname=file.relative_to(root).as_posix(),recursive=False)


def prepare(output, roster, run, log):
    complete = read(output/'acquisition_status.json')
    if complete['failures']:
        raise ValueError('Cannot assemble while complete native acquisition has transport failures')
    control = read(output/'control_acquisition_status.json')
    if control['failures']:
        raise ValueError('Authorized control pixel retrieval has unresolved transport failures')
    measurements = photo_rows(output)
    status = coverage(output,roster,measurements)
    failures = [r for r in status if r['status'] not in ('complete','complete_no_usable_visits','verified') or
                r['catalog_groups_complete']!=25]
    if failures:
        raise ValueError(f'19-object completeness condition failed: {failures}')
    sealed = output/'bundle'
    bundle = output/'bundle.preparing'
    if sealed.exists() or bundle.exists():
        raise ValueError('Bundle path already exists. Use the sealed output or a clean assembly directory.')
    blind = bundle/'blind_stage_b'
    raw = blind/'original_pixel_packs'
    tables = blind/'native_curves'
    calibration = blind/'calibration'
    for folder in (raw,tables,calibration):
        folder.mkdir(parents=True,exist_ok=False)
    curves = []
    for target in roster:
        alias,det = target['alias'],target['detector']
        if target['role']=='local':
            root = output/'local_anchors'
            receipt = read(root/f'{alias}.json')
            path = root/f'{alias}_curve.npz'
            pixels = root/f'{alias}_pixels.npz'
            if sha(path)!=receipt['curve_sha256'] or sha(pixels)!=receipt['native_sha256']:
                raise ValueError(f'Local checkpoint digest failed for {alias}')
            with np.load(path) as content:
                curve = {name:content[name] for name in content.files}
            rule = 'separate_epochs' if np.max(np.diff(curve['t']))>24. else (
                'SHORT_PATCH' if np.ptp(curve['t'])<6. else 'contiguous_60pct')
            shutil.copyfile(pixels,raw/pixels.name)
        else:
            model = output/'calibration'/f'{alias}.npz'
            receipt = model.with_suffix('.json')
            if sha(model)!=read(receipt)['sha256']:
                raise ValueError(f'Calibration checkpoint digest failed for {alias}')
            for artifact in (model,receipt):
                shutil.copyfile(artifact,calibration/artifact.name)
            entries = measurements[alias]
            curve,rule = canonical_cold(entries)
            if not curve:
                curve = dict(t=np.array([]),arm=np.array([],dtype=np.int8),y=np.array([]),
                             error=np.array([]),visits=np.array([],dtype='U19'))
            write_csv(tables/f'{alias}.csv',entries,QUALITY_FIELDS)
        curves.append((alias,det,curve,rule))
    chronology(curves,blind)
    files_archive(raw/'cold_native_pixel_packs.tar',(output/'packs').glob('*.*'),output/'packs')
    files_archive(raw/'control_native_pixel_packs.tar',(output/'control_packs').glob('*.*'),output/'control_packs')
    for name in ARCHIVE_MEMBERS:
        shutil.copyfile(output/name,bundle/name)
    files_archive(bundle/'catalog_receipts.tar',(p for p in (output/'private').rglob('*') if p.is_file()),
                  output/'private')
    sealed_truth(roster,output,bundle)
    write_csv(bundle/'status.csv',status,STATUS_FIELDS)
    config = dict(validation='roman_known_objects_19',phase_a_run=run,
                  program_id='1018',filter='F146',aliases=[row['alias'] for row in status],
                  blind_input=f'outputs/roman-known-objects-validation/{run}/phase_a/blind_stage_b',
                  canonical_sha256=sha(blind/'canonical.npz'),required_catalog_groups=25,
                  inherited_scoring_config='configs/lmc_commissioning_m.json')
    write_json(bundle/'known_objects_19.json',config)
    (bundle/'README.md').write_text(
        '# Roman known-object validation, Phase A\n\n'
        f'Run `{run}` freezes the 19 requested Dataset M targets in PID 1018 and F146. '
        'The anonymous input is in `blind_stage_b/`. Keep the containing directory and '
        '`ground_truth_sealed.json` out of the Phase B scorer mount. The catalog archive is also '
        'outside the blind input and includes the raw responses, 2″ associations, 5″ context, '
        'and position propagation when catalog motion and epoch are available.\n\n'
        '`canonical.npz` uses the Sprint B ingest arrays and relative flux convention, '
        'with `t` in BJD TDB hours relative to JD 2461374.5. '
        '`bjd_tdb_day` in the companion CSVs is absolute JD in days. Raw and neighbor-subtracted '
        'aperture rates, their uncertainties, and neighbor contamination use the calibrated Roman '
        'detector rate unit. The core error multiplier and reduced scene chi-square are unitless. '
        'Empty rate and error fields indicate unavailable measurements. Saturated cores, '
        'masked cores, and invalid scene fits stay in the visit ledger.\n\n'
        'The two native-pixel tar files contain per-product NPZs and checkpoint JSON. '
        '`data`, `err`, and `dq` preserve decoded native pixels. `origins` and `centers` '
        'are zero-based detector coordinates in x, y order. The stored ASDF YAML prefix encodes '
        'the original WCS. A stamp can be projected by adding its `origin` to a local x, y pair.\n\n'
        'The local-anchor CSV counts describe usable canonical visits. The saturation denominator '
        'counts the source visits for which the archived extraction carried saturation evidence. '
        'The WFI02 and WFI04 quiet controls use their archived light curves and separately authorized '
        'native pixel ranges from the same visits. Phase A did not score any object.\n'
    )
    bundle.rename(sealed)
    log('blind_phase_a_bundle','succeeded',targets=19,catalog_groups=25,canonical_sha256=config['canonical_sha256'])


def ledger_backup(source,destination):
    with sqlite3.connect(f'file:{source}?mode=ro',uri=True) as db:
        with sqlite3.connect(destination) as copy:
            db.backup(copy)
            if copy.execute('PRAGMA integrity_check').fetchall()!=[('ok',)]:
                raise ValueError('Phase A SQLite integrity check failed')
            if copy.execute('PRAGMA foreign_key_check').fetchall():
                raise ValueError('Phase A SQLite foreign-key check failed')


def seal(output):
    directory = output/'bundle'
    ledger_backup(output/'progress.sqlite3',directory/'progress.sqlite3')
    for directory_to_hash in (directory/'blind_stage_b',directory):
        key = directory_to_hash/'SHA256SUMS'
        files = [item for item in directory_to_hash.rglob('*') if item.is_file() and item!=key]
        rows = [f'{sha(file)}  {file.relative_to(directory_to_hash).as_posix()}\n' for file in sorted(files)]
        save_bytes(key,''.join(rows).encode())
