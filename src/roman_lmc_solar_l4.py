"""Cross-match the frozen Dataset Q solar sample with official Roman L4 catalogs."""
import argparse
from collections import Counter, defaultdict
from concurrent.futures import ThreadPoolExecutor
import csv
import io
import json
from pathlib import Path
import shutil
import sqlite3
import time

from astroquery.mast import MastMissions, conf
import numpy as np
import pyarrow as pa
import pyarrow.parquet as pq
import requests
from scipy.spatial import cKDTree

from expanded_sample import write_json
from progress import progress_run
from real_photometry import resource_log
from roman_dense_cutouts import sha
from roman_lmc_confirmation import archived
from roman_lmc_microstamps import RemoteObject, TransportError, transport_failure
from roman_lmc_solar_screen import AB_ZERO_MICROJY, BANDS, PHOTOMETRY_FLOOR, fit
from roman_pilot import DownloadError, cloud_download
from validate_source import csv_output


BASE = Path('/repo/tmp/roman-lmc-solar-screen/20261213T081153Z')
INPUT = Path('/acquisition/fetch')
OUT = Path('/work/results')
RADIUS = .20
NEIGHBOR_RADIUS = .40
MIN_SNR = 5.
MAX_REDUCED_CHI2 = 2.5
COLUMNS = ('label', 'flagged_spatial_id', 'ra', 'dec', 'ra_psf', 'dec_psf',
           'psf_flux', 'psf_flux_err', 'psf_flags', 'image_flags', 'image_flags2',
           'warning_flags', 'psf_gof', 'psf_cfit', 'is_extended', 'nn_distance',
           'aper02_flux', 'aper02_flux_err', 'aper04_flux', 'aper04_flux_err', 'det_significance')


class ParquetRanges(io.RawIOBase):
    """Expose a verified S3 range reader as a seekable Arrow file."""
    def __init__(self, remote):
        self.remote = remote
        self.position = 0
        if remote.read(0, 4) != b'PAR1':
            raise ValueError('Cloud object has no Parquet file signature')

    def readable(self):
        return True

    def seekable(self):
        return True

    def tell(self):
        return self.position

    def seek(self, offset, whence=0):
        origins = (0, self.position, self.remote.size)
        self.position = origins[whence] + offset
        if self.position < 0:
            raise ValueError('Seek before start of Parquet object')
        return self.position

    def read(self, size=-1):
        remaining = max(0, self.remote.size-self.position)
        length = remaining if size < 0 else min(size, remaining)
        if not length:
            return b''
        value = self.remote.read(self.position, length)
        self.position += len(value)
        return value


def read(path, manifest=None):
    return json.loads(archived(path, manifest).read_text())


def exact_product(dataset, filename):
    mast = MastMissions(mission='roman_wfi')
    products = mast.get_product_list([dataset])
    selected = [p for p in products if str(p['filename']) == filename and str(p['category']) == '4']
    if len(selected) != 1 or str(selected[0]['access']) != 'PUBLIC':
        raise ValueError(f'Expected one public Level 4 record, found {len(selected)}')
    p = selected[0]
    return dict(dataset=dataset, filename=filename, uri=str(p['uri']),
                pipeline_version=str(p['calibration_software_version']), size=int(p['size']))


def vectors(ra, dec):
    ra, dec = np.deg2rad(ra), np.deg2rad(dec)
    return np.column_stack((np.cos(dec)*np.cos(ra), np.cos(dec)*np.sin(ra), np.sin(dec)))


def arcseconds(chord):
    return np.rad2deg(2*np.arcsin(np.minimum(1., np.asarray(chord)/2)))*3600.


def get_subset(catalog, targets):
    positions = catalog.read(columns=['ra', 'dec'], use_threads=False)
    points = vectors(positions['ra'].to_numpy(), positions['dec'].to_numpy())
    valid = np.flatnonzero(np.isfinite(points).all(axis=1))
    lookup = cKDTree(points[valid])
    coords = vectors([x['ra_icrs_deg'] for x in targets], [x['dec_icrs_deg'] for x in targets])
    limit = 2*np.sin(np.deg2rad(NEIGHBOR_RADIUS/3600.)/2)
    near = lookup.query_ball_point(coords, limit)
    indices = sorted({int(valid[i]) for group in near for i in group})
    present = [col for col in COLUMNS if col in catalog.schema.names]
    required = {'ra', 'dec', 'label', 'psf_flux', 'psf_flux_err', 'psf_flags', 'image_flags',
                'warning_flags', 'aper04_flux', 'aper04_flux_err'}
    if not required.issubset(present):
        raise ValueError(f'Missing expected catalog columns: {sorted(required-set(present))}')
    subset = (catalog.read(columns=present, use_threads=False).take(indices).to_pylist()
              if indices else [])
    rows = dict(zip(indices, subset, strict=True))
    results = []
    for i, group in enumerate(near):
        neighbors = []
        for j in group:
            record = {key: (None if isinstance(value, float) and not np.isfinite(value) else value)
                      for key, value in rows[int(valid[j])].items()}
            record['separation_arcsec'] = float(arcseconds(np.linalg.norm(coords[i]-points[valid[j]])))
            neighbors.append(record)
        neighbors.sort(key=lambda row: row['separation_arcsec'])
        results.append(dict(source_id=targets[i]['source_id'], neighbors=neighbors))
    return results


def catalog_subset(url, cloud, listing, item, targets):
    dataset, filename = listing['dataset'], listing['filename']
    if not cloud.endswith('/'+filename):
        raise ValueError('MAST download resolved to a different filename')
    with requests.Session() as http:
        remote = RemoteObject(http, url)
        with ParquetRanges(remote) as stream:
            file = pq.ParquetFile(stream)
            meta = file.metadata.metadata
            identity = {}
            for key, tag in [('filename', 'roman.meta.filename'),
                             ('visit', 'roman.meta.observation.visit_id'),
                             ('instrument_detector', 'roman.meta.instrument.detector'),
                             ('filter', 'roman.meta.instrument.optical_element'),
                             ('romancal', 'source_catalog.versions.romancal'),
                             ('aperture_radii_arcsec', 'source_catalog.aperture_radii.circle_arcsec'),
                             ('encircled_energy_fractions', 'source_catalog.ee_fractions')]:
                identity[key] = meta[tag.encode()].decode()
            if (identity['filename'] != filename or identity['filter'] != item['filter']
                or identity['visit'] != dataset.split('_')[0][1:]
                or identity['instrument_detector'].lower() != dataset.split('_')[2]
                or listing['size'] != remote.size):
                raise ValueError('Parquet identity or size differs from MAST product metadata')
            conversion = float(meta[b'roman.meta.photometry.conversion_megajanskys'])
            uncertainty = float(meta[b'roman.meta.photometry.conversion_megajanskys_uncertainty'])
            targets_and_rows = get_subset(file, targets)
        return dict(status='verified', listing=listing, parquet=identity,
                    rows=file.metadata.num_rows, candidates=targets_and_rows, cloud_object=cloud,
                    cloud_etag=remote.etag, downloaded_bytes=remote.transferred,
                    conversion_uncertainty_fraction=uncertainty/conversion)


def fetch_catalog(item, targets):
    level2 = item['product']
    dataset = level2.removesuffix('_cal.asdf')
    filename = dataset+'_cat.parquet'
    row = dict(field=item['field'], filter=item['filter'], parent=level2, filename=filename)
    failures = []
    listing = None
    for delay in (0, 1, 3):
        if delay:
            time.sleep(delay)
        try:
            listing = exact_product(dataset, filename)
            break
        except (requests.RequestException, OSError) as error:
            failures.append(transport_failure(error))
    if listing is None:
        return dict(row, status='archive_unavailable', errors=failures)
    try:
        url, cloud, _receipt = cloud_download(filename)
        return dict(row, **catalog_subset(url, cloud, listing, item, targets),
                    acquisition_route='MAST DAAPI')
    except (DownloadError, TransportError, requests.RequestException, OSError) as error:
        failures.append(transport_failure(error))
    cloud = f'stpubdata.s3.amazonaws.com/roman/public/1006/L4/{filename}'
    for delay in (0, 1, 3):
        if delay:
            time.sleep(delay)
        try:
            return dict(row, **catalog_subset('https://'+cloud, cloud, listing, item, targets),
                        acquisition_route='Roman AWS public mirror', earlier_errors=failures)
        except (DownloadError, TransportError, requests.RequestException, OSError) as error:
            failures.append(transport_failure(error))
    return dict(row, status='archive_unavailable', errors=failures)


def fetch(record, sample, previous):
    conf.timeout = 25
    pa.set_cpu_count(1)
    pa.set_io_thread_count(1)
    inputs = read(BASE/'inputs.json')
    fields = {field: [c for c in sample if c['field'] == field]
              for field in {item['field'] for item in inputs}}
    reused = {}
    if previous:
        reused = {r['parent']: r for r in read(previous/'catalog_rows.json')
                  if r['status'] == 'verified'}
    with ThreadPoolExecutor(max_workers=4) as pool:
        jobs = {row['product']: pool.submit(fetch_catalog, row, fields[row['field']])
                for row in inputs if row['product'] not in reused}
        catalogs = []
        for row in inputs:
            product = row['product']
            item = reused[product] if product in reused else jobs[product].result()
            catalogs.append(item)
            if product not in reused:
                record('archive_catalog', 'succeeded', receipt={
                    k: v for k, v in item.items() if k != 'candidates'})
                print(f"{item['status']} {item['filename']}", flush=True)
    if not any(item['status'] == 'verified' for item in catalogs):
        raise ValueError('No official Level 4 catalogs were retrieved')
    if reused:
        record('reuse_verified_catalogs', 'succeeded', count=len(reused),
               sha256=sha(previous/'catalog_rows.json'))
    write_json(OUT/'catalog_rows.json', catalogs)


def mag(flux):
    return float(-2.5*np.log10(flux/AB_ZERO_MICROJY))


def paired_rows(sample, catalogs):
    source_keys = {(x['field'], x['source_id']) for x in sample}
    pairs = defaultdict(list)
    for catalog in catalogs:
        if catalog['status'] != 'verified':
            continue
        for target in catalog['candidates']:
            key = catalog['field'], target['source_id']
            if key not in source_keys:
                raise ValueError('Level 4 extraction contains an unrequested candidate')
            near = target['neighbors']
            nearest = near[0] if near else {}
            separation = nearest.get('separation_arcsec')
            competitor = near[1]['separation_arcsec'] if len(near) > 1 else None
            matched = separation is not None and separation <= RADIUS
            ambiguous = matched and competitor is not None and competitor-separation < .10
            psf_flux = nearest.get('psf_flux')
            psf_error = nearest.get('psf_flux_err')
            if not matched:
                status = 'no_match'
            elif ambiguous:
                status = 'ambiguous_match'
            elif (nearest.get('psf_flags') != 0 or nearest.get('warning_flags') != 0
                  or nearest.get('image_flags') != 0 or nearest.get('image_flags2', 0) != 0
                  or psf_flux is None or psf_error is None or psf_flux <= 0 or psf_error <= 0):
                status = 'matched_psf_quality_reject'
            else:
                status = 'matched_psf_usable'
            pairs[key].append(dict(
                field=key[0], source_id=key[1], filter=catalog['filter'],
                product=catalog['filename'], parent=catalog['parent'], status=status,
                next_separation_arcsec=competitor, conversion_uncertainty_fraction=
                catalog['conversion_uncertainty_fraction'],
                **{col: nearest.get(col) for col in (*COLUMNS, 'separation_arcsec')}))
    return pairs


def catalog_photometry(rows):
    flux, error, random = (np.full(len(BANDS), np.nan) for _ in range(3))
    n_used = np.zeros(len(BANDS), dtype=int)
    inconsistent = []
    for i, band in enumerate(BANDS):
        use = [x for x in rows if x['status'] == 'matched_psf_usable' and x['filter'] == band]
        if not use:
            continue
        value = np.array([r['psf_flux'] for r in use])/1000.
        formal = np.array([r['psf_flux_err'] for r in use])/1000.
        floor = max(PHOTOMETRY_FLOOR, *(r['conversion_uncertainty_fraction'] for r in use))
        total = np.hypot(formal, floor*value)
        weights = total**-2
        weights /= weights.sum()
        flux[i] = weights @ value
        random[i] = np.linalg.norm(weights*formal)
        error[i] = np.hypot(random[i], floor*flux[i])
        n_used[i] = len(use)
        if any(np.any(abs(value[j]-value[j+1:]) > 3*np.hypot(total[j], total[j+1:]))
               for j in range(len(use)-1)):
            inconsistent.append(band)
    return flux, error, random, n_used, inconsistent


def assess(candidate, rows):
    accepted = [r for r in rows if r['status'].startswith('matched_psf_')]
    flux, error, random, n_used, inconsistent = catalog_photometry(rows)
    detected = flux >= MIN_SNR*random
    values = {}
    for i, band in enumerate(BANDS):
        if n_used[i] == 0:
            continue
        values[band] = dict(l4_n_psf=int(n_used[i]), l4_flux_microjy=float(flux[i]),
                            l4_error_microjy=float(error[i]), l4_snr=float(flux[i]/random[i]),
                            l4_ab_mag=mag(flux[i]),
                            l4_ab_error=float(2.5/np.log(10)*error[i]/flux[i]))
        old = candidate['measurements'].get(band)
        if old and old['flux_microjy'] > 0 and old['formal_snr'] >= MIN_SNR:
            values[band].update(local_ab_mag=mag(old['flux_microjy']),
                                l4_minus_local_ab_mag=mag(flux[i])-mag(old['flux_microjy']))
    color = color_err = color_delta = color_delta_sigma = None
    if detected[0] and detected[2]:
        color = mag(flux[0])-mag(flux[2])
        color_err = float(2.5/np.log(10)*np.hypot(error[0]/flux[0], error[2]/flux[2]))
        color_delta = color-candidate['f062_minus_f106_ab']
        color_delta_sigma = float(color_delta/np.hypot(color_err, candidate['f062_minus_f106_uncertainty_mag']))
    av = offset = chi2 = None
    qualified = detected.sum() >= 4 and detected[0] and detected[2] and detected[4:].any()
    if qualified:
        av, offset, chi2 = fit(flux, error)
    if not accepted:
        classification = 'no_unique_positional_match'
    elif not qualified:
        classification = 'insufficient_clean_multiband_photometry'
    elif inconsistent:
        classification = 'inconsistent_catalog_repeats'
    elif chi2 > MAX_REDUCED_CHI2 or not 22.45 <= mag(flux[2]) <= 23.75:
        classification = 'fails_solar_template_or_brightness_cut'
    else:
        classification = 'sun_like_photometry_supported'
    anchor = min((r for r in accepted if r['filter'] == 'F106'),
                 key=lambda r: r['separation_arcsec'], default={})
    separations = [row['separation_arcsec'] for row in accepted]
    return dict(field=candidate['field'], source_id=candidate['source_id'],
                ra_icrs_deg=candidate['ra_icrs_deg'], dec_icrs_deg=candidate['dec_icrs_deg'],
                l4_positional_matches=len(accepted), l4_positional_filters=len({r['filter'] for r in accepted}),
                representative_f106_catalog=anchor.get('product'),
                representative_f106_label=anchor.get('label'),
                representative_f106_separation_arcsec=anchor.get('separation_arcsec'),
                median_separation_arcsec=float(np.median(separations)) if separations else None,
                l4_psf_detections=int(detected.sum()), l4_redchi2=chi2, l4_av_mag=av,
                l4_luminosity_offset_mag=offset, l4_f106_ab=mag(flux[2]) if detected[2] else None,
                l4_f062_minus_f106_ab=color, l4_f062_minus_f106_error_mag=color_err,
                local_f062_minus_f106_ab=candidate['f062_minus_f106_ab'],
                local_f062_minus_f106_error_mag=candidate['f062_minus_f106_uncertainty_mag'],
                l4_minus_local_color_mag=color_delta, l4_minus_local_color_nominal_sigma=color_delta_sigma,
                verdict=classification, repeat_disagreement_filters=inconsistent, bands=values)


def analyze(record, sample):
    catalogs = read(INPUT/'catalog_rows.json')
    pairs = paired_rows(sample, catalogs)
    with archived(BASE/'measurements.csv').open(newline='') as stream:
        local = {(r['field'], int(r['source_id']), r['product']): r for r in csv.DictReader(stream)}
    for group in pairs.values():
        for row in group:
            other = local.get((row['field'], row['source_id'], row['parent']))
            row.update(local_flux_microjy=None, local_formal_error_microjy=None,
                       same_exposure_l4_minus_local_ab_mag=None)
            if other:
                row['local_flux_microjy'] = float(other['flux_microjy'])
                row['local_formal_error_microjy'] = float(other['formal_error_microjy'])
                if row['status'] == 'matched_psf_usable' and row['local_flux_microjy'] > 0:
                    row['same_exposure_l4_minus_local_ab_mag'] = (
                        mag(row['psf_flux']/1000.)-mag(row['local_flux_microjy']))
    assessed = [assess(candidate, pairs[candidate['field'], candidate['source_id']])
                for candidate in sample]
    candidates = [{key: value for key, value in row.items() if key != 'bands'} for row in assessed]
    measurements = [row for group in pairs.values() for row in group]
    source140 = next(r for r in assessed if r['field'] == 'LMC-1272-field' and r['source_id'] == 140)
    fields = ('field', 'source_id', 'filter', 'product', 'parent', 'status',
              'next_separation_arcsec', 'conversion_uncertainty_fraction', *COLUMNS, 'separation_arcsec',
              'local_flux_microjy', 'local_formal_error_microjy', 'same_exposure_l4_minus_local_ab_mag')
    csv_output(OUT/'per_exposure_matches.csv', measurements, fields=fields)
    csv_output(OUT/'candidates.csv', candidates)
    totals = dict(Counter(row['verdict'] for row in assessed))
    matched = sum(row['l4_positional_matches'] > 0 for row in assessed)
    totals_by_field = {field: dict(Counter(r['verdict'] for r in assessed if r['field'] == field))
                       for field in sorted({r['field'] for r in assessed})}
    summary = dict(catalogs_verified=sum(r['status'] == 'verified' for r in catalogs),
                   catalogs_requested=len(catalogs), catalog_bytes_read=sum(r.get('downloaded_bytes', 0) for r in catalogs),
                   sources_matched=matched, verdicts=totals, verdicts_by_field=totals_by_field,
                   source_140=source140)
    write_json(OUT/'comparison.json', dict(summary=summary, candidates=assessed))
    record('compare_catalog_and_local_photometry', 'succeeded', matched=matched, verdicts=totals)
    print(json.dumps(summary), flush=True)


def run(mode, previous_id):
    sample = read(BASE/'screen.json')['candidates']
    if len(sample) != 24 or len({(r['field'], r['source_id']) for r in sample}) != 24:
        raise ValueError('The sealed source list is not the 24-candidate pilot cohort')
    ledger = OUT/'progress.sqlite3'
    previous = (BASE.parent.parent/'roman-lmc-solar-l4'/previous_id/'fetch'
                if previous_id else None)
    if mode == 'analyze':
        prior = INPUT
    elif mode == 'skycell':
        prior = INPUT.parent/'analyze'
    elif mode == 'combined':
        prior = INPUT.parent/'skycell'
    else:
        prior = previous
    if prior:
        shutil.copyfile(archived(prior/'progress.sqlite3'), ledger)
    with progress_run(ledger, f'roman-solar-l4-{mode}') as record:
        with resource_log(OUT/'resources.csv', working_set_guard=True) as resources:
            record('verify_frozen_sample', 'succeeded', sources=len(sample),
                   sha256=sha(BASE/'screen.json'))
            if mode == 'fetch':
                fetch(record, sample, previous)
            elif mode == 'analyze':
                analyze(record, sample)
            elif mode == 'skycell':
                from roman_lmc_solar_l4_skycells import check
                pa.set_cpu_count(1)
                pa.set_io_thread_count(1)
                result = check(sample, read(BASE/'inputs.json'), record)
                write_json(OUT/'skycell_comparison.json', result)
                csv_output(OUT/'skycell_candidates.csv',
                           [{key: value for key, value in row.items() if key != 'bands'}
                            for row in result['candidates']])
                print(json.dumps(result['counts']), flush=True)
            else:
                from roman_lmc_solar_l4_skycells import combined_report
                detector = read(INPUT/'catalog_rows.json')
                mosaic = read(INPUT.parent/'skycell'/'skycell_comparison.json')['skycell_catalogs']
                combined_report(sample, detector, mosaic, OUT, record)
        write_json(OUT/'resource_peaks.json', resources)
    with sqlite3.connect(ledger) as database:
        if database.execute('PRAGMA integrity_check').fetchone() != ('ok',):
            raise ValueError('SQLite integrity check failed')
    (OUT/'SHA256SUMS').write_text(''.join(f'{sha(path)}  {path.name}\n'
                                          for path in sorted(OUT.iterdir()) if path.is_file()))


if __name__ == '__main__':
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('mode', choices=('fetch', 'analyze', 'skycell', 'combined'))
    parser.add_argument('--previous')
    args = parser.parse_args()
    run(args.mode, args.previous)
