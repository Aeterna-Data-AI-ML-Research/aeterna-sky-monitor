"""Prepare sealed v2026.2.1 evidence for the 13 Dataset Q solar candidates."""
from collections import defaultdict
from contextlib import closing
import csv
import json
import math
import os
from pathlib import Path
import re
import shutil
import sqlite3

import asdf
from astropy.time import Time
from astropy.utils import iers
import numpy as np
from roman_datamodels import dqflags

from expanded_sample import write_json
from progress import SCHEMA, network_disabled, progress_run
from real_photometry import resource_log
from roman_820_audit_pixels import barycentric
from roman_dense_cutouts import sha
from roman_lmc_confirmation import archived
from roman_lmc_solar_screen import BANDS, LMC_DISTANCE_MODULUS, MODEL_FLOOR, SUN_AB, inventory
from roman_verification_sed import comparison

ROOT = Path('/repo/tmp')
SCREEN = ROOT/'roman-lmc-solar-screen/20261213T081153Z'
L4 = ROOT/'roman-lmc-solar-l4/20261213T082252Z'
AUX = Path('/audit/aux')
OUT = Path('/work/results')
S0, S1, S2, S3, S4, S5, S6 = (
    'stage_0_provenance', 'stage_1_hygiene', 'stage_2_persistence',
    'stage_3_localization', 'stage_4_timing_gp', 'stage_5_multiband_physics',
    'stage_6_catalog_novelty')
WAVELENGTH_UM = dict(zip(BANDS, (.6291, .8696, 1.0567, 1.2901, 1.4378, 1.5749, 1.8394, 2.1230)))
KEY_COLORS = ['F062', 'F106']
CORE_RADIUS_PX = 1.75
FLAG_BITS = {name.lower(): int(getattr(dqflags.pixel, name))
             for name in ('SATURATED', 'PERSISTENCE', 'JUMP_DET')}
CAL = Path('/sweep/source-820-pl/20261212T041000Z')
SUPPLEMENT = ROOT/'roman-verification-2026-2'
HEADERS_820 = Path('/sweep-work/source-820-q/20261212T024718Z/headers')


def load(path):
    return json.loads(archived(path).read_text())


def csv_rows(path):
    with archived(path).open(newline='') as stream:
        return list(csv.DictReader(stream))


def check_sqlite(path):
    with closing(sqlite3.connect(path.as_uri()+'?mode=ro&immutable=1', uri=True)) as connection:
        if (connection.execute('PRAGMA integrity_check').fetchall() != [('ok',)]
                or connection.execute('PRAGMA foreign_key_check').fetchall()):
            raise ValueError(f'Invalid ledger {path}')


def bits_in(flags):
    return {name: int(np.count_nonzero(flags & bit)) for name, bit in FLAG_BITS.items()}


def inspect_pixels(image, err, dq, position, origin, detector_dim):
    nx, ny = dq.shape[::-1]
    local = position-origin
    cut_margin = float(np.min(np.r_[local, [nx-1, ny-1]-local]))
    detector_margin = float(np.min(np.r_[position, detector_dim-1-position]))
    result = dict(detector_margin_px=detector_margin, cutout_margin_px=cut_margin)
    if cut_margin < 4:
        return dict(result, core_status='outside_full_core')
    xy = np.rint(local).astype(int)
    xx, yy = np.meshgrid(np.arange(xy[0]-3, xy[0]+4), np.arange(xy[1]-3, xy[1]+4))
    core = np.hypot(xx-local[0], yy-local[1]) <= CORE_RADIUS_PX
    x, y = xx[core], yy[core]
    flags = dq[y, x]
    valid = (flags == 0) & np.isfinite(image[y, x]) & np.isfinite(err[y, x]) & (err[y, x] > 0)
    radial = np.hypot(xx-local[0], yy-local[1]) <= 3
    return dict(result, core_status='measured', core_pixels=int(core.sum()),
                valid_core_pixels=int(valid.sum()), core_flag_counts=bits_in(flags),
                aperture_flag_counts=bits_in(dq[yy[radial], xx[radial]]))


def header_record(field, row):
    filename = row['product']
    home = (HEADERS_820 if field == 'WFI01-820-field'
            else ROOT/'roman-lmc-discovery/q-headers')
    path = home/filename
    if not path.is_file():
        return dict(status='header_unavailable', file=str(path))
    checksum = sha(path)
    if checksum != row['header_sha256']:
        raise ValueError(f'ASDF header checksum mismatch {path}')
    with asdf.open(path, lazy_load=True) as f:
        meta = f['roman']['meta']
        start = str(meta['exposure']['start_time'])
        end = str(meta['exposure']['end_time'])
        state = dict(meta['ephemeris']) if 'ephemeris' in meta else None
        version = str(meta['calibration_software_version'])
        visit = str(meta['observation']['visit_id'])
        detector = str(meta['instrument']['detector'])
        if (visit != filename[1:20] or detector.lower() != filename.split('_')[2]
                or str(meta['instrument']['optical_element']) != row['filter']):
            raise ValueError(f'Archived header identity mismatch {filename}')
    a, b = Time(start, scale='utc'), Time(end, scale='utc')
    mid = a+(b-a)*.5
    if abs((a-Time(row['utc'].replace(' ', 'T').split('+')[0], scale='utc')).sec) >= 2:
        raise ValueError(f'Archive timestamp disagrees with header {filename}')
    details = dict(status='verified', file=str(path), sha256=checksum, romancal=version,
                   mid_utc=mid.isot, time_start=start, time_end=end, detector=detector)
    return dict(details, ephemeris=state)


def time_for(header, ra, dec, filename):
    if header.get('ephemeris') is None:
        return None
    try:
        hours = barycentric(dict(start=header['time_start'], end=header['time_end'],
                                 ephemeris=header['ephemeris']), ra, dec,
                            dict(mid_utc=header['mid_utc']), filename)
        return float(2461374.5+hours/24)
    except (AssertionError, KeyError, ValueError):
        return None


def native_checks(sample, exposures, prior_images, record):
    iers.conf.auto_download = False
    checks = defaultdict(list)
    products = {}
    for field, entries in exposures:
        stars = [r for r in sample if r['field'] == field]
        coords = np.array([(r['ra_icrs_deg'], r['dec_icrs_deg']) for r in stars])
        for path, row, digest in entries:
            name = row['product']
            if sha(path) != digest or prior_images[name]['sha256'] != digest:
                raise ValueError(f'Native cutout changed {name}')
            header = header_record(field, row)
            base = dict(field=field, product=name, filter=row['filter'], archive_uri=row.get('uri'),
                        cloud_object=row.get('cloud', row.get('cloud_object')), etag=row.get('etag'),
                        header={k: v for k,v in header.items() if k != 'ephemeris'},
                        native_cutout=str(path), bounds_origin=row['bounds'], native_sha256=digest)
            with asdf.open(path) as f:
                im, er, dq = [np.array(f[key]) for key in ('data', 'err', 'dq')]
                wcs = f['wcs']
                center = np.asarray(wcs.invert(*coords.T, with_bounding_box=False)).T
            base['size_xy'] = list(reversed(dq.shape))
            products[name] = base
            shift = np.array(prior_images[name].get('shift_px', [0., 0.]))
            for star, (ra, dec), xy in zip(stars, coords, center, strict=True):
                key = field, star['source_id']
                point = dict(product=name, filter=row['filter'], visit=name[1:20],
                             bjd_tdb=time_for(header, ra, dec, name), registration_shift_px=shift.tolist())
                if not np.isfinite(xy).all():
                    checks[key].append(dict(point, core_status='wcs_unavailable'))
                    continue
                point.update(detector_xy_px=(xy+shift).tolist())
                checks[key].append(dict(point, **inspect_pixels(
                    im, er, dq, xy+shift, np.array(row['bounds']), 4096)))
            record('verified_Dataset_Q_native_cutout', 'succeeded', product=name, sha256=digest,
                   header_status=header['status'], field=field)
    return products, checks


def geometry(row, ra, dec):
    region = row.get('s_region')
    if not region:
        return None
    parts = re.split(r'\bPOLYGON\b', region, flags=re.I)
    polygons = []
    for part in parts[1:]:
        text = re.split(r'\b(?:CIRCLE|BOX|UNION|INTERSECTION)\b', part, flags=re.I)[0]
        values = re.findall(r'[-+]?(?:\d*\.\d+|\d+)(?:[eE][-+]?\d+)?', text)
        if len(values) < 6 or len(values) % 2:
            continue
        polygons.append(np.asarray(values, dtype=float).reshape(-1, 2))
    for corners in polygons:
        a, b = corners, np.roll(corners, -1, axis=0)
        cross = ((a[:, 1]>dec)!=(b[:, 1]>dec))
        crossings_ra = a[cross, 0]+(dec-a[cross, 1])*(b[cross, 0]-a[cross, 0])/(b[cross, 1]-a[cross, 1])
        if np.count_nonzero(crossings_ra > ra) % 2:
            return True
    return False if polygons else None


def high_resolution(aux, candidate):
    query = next(row for row in aux['footprints'] if row['field'] == candidate['field'])
    if query['status'] != 'queried':
        return dict(status='query_unavailable', query=query.get('error'))
    ra, dec = candidate['ra_icrs_deg'], candidate['dec_icrs_deg']
    rows = [r for r in query['rows'] if (r['obs_collection']=='JWST'
            or r['instrument_name'].upper().startswith(('ACS','WFC3')))]
    supported, unparsed = [], 0
    for row in rows:
        match = geometry(row, ra, dec)
        if match is None:
            unparsed += 1
        if match:
            supported.append({k: v for k, v in row.items() if k != 's_region'})
    return dict(status='footprint_overlap' if supported else 'none_in_parsed_footprints',
                queried=len(rows), unparsed=unparsed, overlaps=supported)


def prepare_calibration(aux):
    target = Path('/work/calspec')
    target.mkdir()
    for name in ['F062.xml', 'F106.xml', 'F158.xml', 'F213.xml', 'hd14943_stis_006.fits']:
        shutil.copyfile(archived(CAL/'calibration'/name, CAL/'SHA256SUMS'), target/name)
    for row in aux['bandpasses']:
        if row['status'] == 'verified':
            source = archived(AUX/(row['band']+'.xml'))
            if sha(source) != row['sha256']:
                raise ValueError('Passband receipt mismatch')
            shutil.copyfile(source, target/source.name)
    return target, {p.name: sha(p) for p in target.iterdir()}


def sed_analysis(candidate, accepted, calibration):
    template = {key: float(mag) for key, mag in zip(BANDS, SUN_AB, strict=True)}
    used = [r for r in accepted if r['status'] == 'matched_psf_usable']
    counts = {band: len({r['visit'] for r in used if r['filter'] == band}) for band in BANDS}
    detected = {band: measurement for band, measurement in candidate['bands'].items()
                if measurement['l4_snr'] >= 5}
    for band, count in counts.items():
        if count != candidate['bands'].get(band, {}).get('l4_n_psf', 0):
            raise ValueError(f'Filter counts changed for {candidate["source_id"]}: {band}')
    errors = {band: math.hypot(row['l4_ab_error'], MODEL_FLOOR) for band, row in detected.items()}
    w = {band: 1/sigma**2 for band, sigma in errors.items()}
    diff = {band: row['l4_ab_mag']-template[band] for band, row in detected.items()}
    offset = math.fsum(w[band]*delta for band, delta in diff.items())/math.fsum(w.values())
    chi2 = math.fsum(w[band]*(delta-offset)**2 for band, delta in diff.items())
    dof = len(diff)-1
    sed = dict(model_id='Willmer-Sun-Roman-AB-AV0', filters=list(detected),
               chi2=chi2, dof=dof, offset_mag=offset)
    x = np.array([WAVELENGTH_UM[band] for band in detected])
    y = np.array([r['l4_ab_mag'] for r in detected.values()])
    sig = np.array(list(errors.values()))
    matrix = np.c_[np.ones(len(x)), x]/sig[:, None]
    slope = float(np.linalg.lstsq(matrix, y/sig, rcond=None)[0][1])
    slope_err = float(np.sqrt(np.linalg.inv(matrix.T@matrix)[1, 1]))
    observed = {band: (row['l4_ab_mag'], errors[band]) for band, row in detected.items()}
    root, manifest = calibration
    missing_passbands = [b for b in detected if b != 'F129' and b+'.xml' not in manifest]
    alternatives = (comparison(observed, SUPPLEMENT, root, manifest) if not missing_passbands else None)
    ceiling = any(counts[band] == 1 for band in KEY_COLORS)
    return dict(n_exposures_per_filter=counts, key_color_filters=KEY_COLORS,
                exposure_count_ceiling=ceiling, evaluation_mode='FULL_SED' if ceiling else 'STANDARD',
                sed_fit=sed, sed_slope_ab_per_um=dict(value=slope, err=slope_err, unit='AB mag/um'),
                best_template_delta_chi2=alternatives['delta_chi2'] if alternatives else None,
                hot_cool=alternatives, missing_passbands=missing_passbands,
                template_max_chi2=2.5*dof, fixed_solar_screen_supported=chi2 <= 2.5*dof,
                template_magnitudes=template, model_fit_error_mag=errors,
                diagnostic_absolute_f106_ab=float(detected['F106']['l4_ab_mag']-LMC_DISTANCE_MODULUS),
                observed_filters=detected)


def stage(status, reason, **evidence):
    return dict(status=status, reason=reason, **evidence)


def make_stages(candidate, science, products, peaks):
    native = science['native']
    adopted = {r['visit'] for r in science['adopted_catalog_rows'] if r['status'] == 'matched_psf_usable'}
    measured = [r for r in native if r['core_status'] == 'measured']
    sampled_adopted = [r for r in measured if r['visit'] in adopted]
    contaminated = [r for r in sampled_adopted if
                    any(r['core_flag_counts'][k] for k in ('saturated','persistence'))]
    time = dict(time_scale='BJD_TDB_MIDPOINT',
                total_exposures_count=len(native),
                bjd_converted_count=sum(r['bjd_tdb'] is not None for r in native))
    measured0 = stage('PASS', 'Verified retrospective Dataset Q evidence. All inputs were previously inspected and the independent holdout is empty.',
                      docker_image_digest=os.environ['ROMAN_VALIDATOR_DIGEST'],
                      network_disabled=network_disabled(), cpu_limit=1.5, memory_limit_gib=2,
                      peak_memory_mib=peaks['peak_memory_bytes']/2**20,
                      sqlite_integrity_ok=True, archived_files_verified=len(products),
                      discovery_visit_ids=[r['product'] for r in native], holdout_visit_ids=[])
    hygiene = stage('FAIL' if contaminated else 'UNAVAILABLE',
                    'A retained catalog visit has current saturation or persistence in the native target core.'
                    if contaminated else
                    'Current core masks and archived midpoints were checked. The required predecessor history and a phase-based hygiene replay are unavailable.',
                    **time)
    if measured:
        hygiene['min_edge_margin_px'] = min(r['detector_margin_px'] for r in measured)
        hygiene['saturation_or_persistence_flagged'] = bool(contaminated)
    if contaminated:
        return {S0: measured0, S1: hygiene}
    cat = science['catalog']
    colors = science['sed']
    photometry = {key: colors[key] for key in ('n_exposures_per_filter', 'key_color_filters',
                  'exposure_count_ceiling', 'evaluation_mode', 'sed_fit', 'sed_slope_ab_per_um',
                  'best_template_delta_chi2')}
    if science['high_resolution']['status'] == 'footprint_overlap':
        photometry['hst_jwst_archive_overlap'] = True
    photometry['viable_physical_classes'] = ['solar-like photosphere', 'foreground or background counterpart at a different luminosity',
                                           'unresolved composite source']
    if not colors['exposure_count_ceiling']:
        # The automatic receipt fit is reserved for the exposure-ceiling branch.
        # The same fixed-shape diagnostic in standard mode is retained in science.json.
        photometry['sed_fit'] = None
    return {
        S0: measured0,
        S1: hygiene,
        S2: stage('UNAVAILABLE', 'A photometric selection has no frozen period, variability waveform, or independent chronological holdout.'),
        S3: stage('UNAVAILABLE', f'Static Level 4 matches across {cat["l4_positional_matches"]} visits locate the source. Phased DIA and neighbor leakage at a frozen period are unavailable.'),
        S4: stage('UNAVAILABLE', 'No periodic signal or phase model was registered for a correlated-noise or alias test.'),
        S5: stage('UNAVAILABLE', 'Computed measured colors and a fixed solar spectral comparison. The protocol requires jointly fitted native dithers and resolved neighbor, PSF and phase uncertainty terms. Distance and stellar gravity are unverified.',
                  **photometry),
        S6: stage('UNAVAILABLE', 'Roman L4 gives a positional counterpart. The dual-cone variable-catalog assessment and P/2P comparison are unavailable for this color-selected source.')
    }


def write_stage_snapshot(dest, stages):
    ledger = dest/'progress.sqlite3'
    science_checksum = sha(dest/'science.json')
    with closing(sqlite3.connect(ledger)) as db, db:
        db.executescript(SCHEMA)
        for key, result in stages.items():
            run = db.execute("INSERT INTO runs(job,status,finished_at) VALUES (?,'succeeded',datetime('now'))",
                             (key,)).lastrowid
            path = dest/(key+'.json')
            write_json(path, dict(result, sqlite_run_id=run))
            db.execute("INSERT INTO events(run_id,stage,status,details) VALUES (?,?,'succeeded',?)",
                       (run, key, json.dumps(dict(sha256=sha(path), science_sha256=science_checksum))))
    check_sqlite(ledger)
    (dest/'SHA256SUMS').write_text(''.join(f'{sha(p)}  {p.name}\n' for p in sorted(dest.iterdir())))


def name(candidate):
    prefix = 'LMC1272-field' if candidate['field']=='LMC-1272-field' else 'WFI01-820-field'
    return f'{prefix}-{candidate["source_id"]}'


def main():
    check_sqlite(archived(L4/'combined/progress.sqlite3', L4/'combined/SHA256SUMS'))
    check_sqlite(archived(SCREEN/'progress.sqlite3'))
    aux = load(AUX/'archive_metadata.json')
    main_result = load(L4/'combined/comparison.json')
    prior = {(r['field'], r['source_id']): r for r in load(SCREEN/'screen.json')['candidates']}
    images = {r['product']: r for r in load(SCREEN/'inputs.json')}
    sample = [r for r in main_result['candidates'] if r['verdict'] == 'sun_like_photometry_supported']
    selected = defaultdict(list)
    for row in csv_rows(L4/'combined/chosen_catalog_rows.csv'):
        selected[row['field'], int(row['source_id'])].append(row)
    if len(sample) != 13 or len(set(map(name, sample))) != 13:
        raise ValueError('Expected 13 unique candidates from the sealed catalog screen')
    exposures = list(inventory())
    input_dir = OUT/'inputs'
    input_dir.mkdir()
    ledger = OUT/'progress.sqlite3'
    with progress_run(ledger, 'solar-v2026.2.1-retrospective-evidence') as record:
        prepared = {}
        for candidate in sample:
            key = candidate['field'], candidate['source_id']
            detected = candidate['l4_psf_detections']
            plan = dict(schema_version='2026.2', policy_revision='2026.2.1', candidate_id=name(candidate),
                        icrs_coords=dict(ra_deg=candidate['ra_icrs_deg'], dec_deg=candidate['dec_icrs_deg'],
                                         epoch_year=2026.0),
                        coordinate_epoch_precision='Dataset Q 2026 observing epoch, calendar year',
                        selection='13 official L4 photometric passes in the earlier sealed run',
                        catalog_comparison_sha256=sha(L4/'combined/comparison.json'),
                        selection_mode='retrospective', key_color_filters=KEY_COLORS,
                        heldout_exposures=[], period_hr=None, rng_seed=None,
                        core_radius_px=CORE_RADIUS_PX, wavelength_um=WAVELENGTH_UM,
                        sed_template=dict(model_id='Willmer-Sun-Roman-AB-AV0',
                                          ab_mag={key: float(v) for key, v in zip(BANDS, SUN_AB, strict=True)},
                                          max_chi2=2.5*(detected-1)))
            dest = input_dir/name(candidate)
            dest.mkdir()
            write_json(dest/'run.json', plan)
            record('seal_retrospective_plan', 'succeeded', candidate=name(candidate), sha256=sha(dest/'run.json'))
            prepared[key] = dest
        with resource_log(OUT/'resources.csv', working_set_guard=True) as peaks:
            verified, native = native_checks(sample, exposures, images, record)
            cal = prepare_calibration(aux)
            for candidate in sample:
                key = candidate['field'], candidate['source_id']
                adopted = selected[key]
                used = {r['visit'] for r in adopted if r['status'] == 'matched_psf_usable'}
                measured = [r for r in native[key] if r['core_status'] == 'measured']
                usable_native = [r for r in measured if r['visit'] in used]
                counts = {flag: sum(r['core_flag_counts'][flag]>0 for r in usable_native)
                          for flag in FLAG_BITS}
                evidence = dict(catalog=candidate, cached_gaia_status=prior[key]['cached_gaia_status'],
                                native=native[key], adopted_catalog_rows=adopted,
                                native_core_checks=len(measured), native_core_adopted_checks=len(usable_native),
                                adopted_core_visits_with_flags=counts,
                                high_resolution=high_resolution(aux, candidate))
                if counts['persistence'] == counts['saturated'] == 0:
                    evidence['sed'] = sed_analysis(candidate, adopted, cal)
                write_json(prepared[key]/'science.json', evidence)
                record('retrospective_native_and_catalog_evidence', 'succeeded', candidate=name(candidate),
                       sha256=sha(prepared[key]/'science.json'))
        write_json(OUT/'verified_exposures.json', verified)
        write_json(OUT/'calibration_manifest.json', cal[1])
        for candidate in sample:
            key = candidate['field'], candidate['source_id']
            dest = prepared[key]
            science = json.loads((dest/'science.json').read_text())
            products = {r['product']: verified[r['product']] for r in science['native']}
            write_json(dest/'source_products.json', products)
            stages = make_stages(candidate, science, products, peaks)
            write_stage_snapshot(dest, stages)
            record('seal_candidate_stage_artifacts', 'succeeded', candidate=name(candidate),
                   sha256=sha(dest/'SHA256SUMS'))
    check_sqlite(ledger)
    (OUT/'SHA256SUMS').write_text(''.join(f'{sha(p)}  {p.relative_to(OUT)}\n'
                                          for p in sorted(OUT.rglob('*')) if p.is_file()))


if __name__ == '__main__':
    main()
