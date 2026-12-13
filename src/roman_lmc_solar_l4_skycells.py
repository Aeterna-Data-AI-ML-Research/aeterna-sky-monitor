"""Find exact catalog footprints and test the same sample on prompt L4 mosaics."""
from collections import Counter
from concurrent.futures import ThreadPoolExecutor
from pathlib import PurePosixPath
from xml.etree import ElementTree

import numpy as np
import pyarrow.parquet as pq
import requests

from roman_lmc_microstamps import RemoteObject, TransportError, transport_failure
from roman_lmc_solar_l4 import ParquetRanges, assess, get_subset, paired_rows
from expanded_sample import write_json
from validate_source import csv_output

BUCKET = 'https://stpubdata.s3.amazonaws.com'
ARCHIVE = 'roman/public/1006/L4'
GRID = '082m68'
ANCHOR = 'r01006_p_v01001001003037'
ANCHOR_CELLS = ((31, 40), (32, 40), (31, 41))


def footprint(meta):
    text = meta[b'roman.meta.wcsinfo.s_region'].decode()
    head, system, *values = text.split()
    if head != 'POLYGON' or system != 'ICRS':
        raise ValueError('Unexpected official skycell footprint frame')
    return np.array(values, dtype=float).reshape(-1, 2)


def contains(corners, coordinates):
    # These LMC tiles are small convex quadrilaterals and do not cross the RA seam.
    segments = np.roll(corners, -1, axis=0)-corners
    offsets = coordinates[:, None, :]-corners
    cross = segments[:, 0]*offsets[:, :, 1]-segments[:, 1]*offsets[:, :, 0]
    return np.all(cross >= 0, axis=1) | np.all(cross <= 0, axis=1)


def coordinates(targets):
    return np.array([(item['ra_icrs_deg'], item['dec_icrs_deg']) for item in targets])


def probe_key(key):
    with requests.Session() as session:
        remote = RemoteObject(session, BUCKET+'/'+key)
        with ParquetRanges(remote) as stream:
            f = pq.ParquetFile(stream)
            return footprint(f.metadata.metadata).mean(axis=0), remote.etag


def candidate_cells(targets, origins):
    low, right, upper = origins
    design = np.column_stack((right-low, upper-low))
    xy = np.linalg.solve(design, (coordinates(targets)-low).T).T
    # Allow for cell boundaries and the local linear approximation. Check actual footprints below.
    cells = {(31+i, 40+j) for x, y in xy
             for i in range(int(np.floor(x)), int(np.ceil(x))+1)
             for j in range(int(np.floor(y)), int(np.ceil(y))+1)
             if abs(x-i) <= .70 and abs(y-j) <= .70}
    return {f'{GRID}x{x}y{y}' for x, y in cells}


def visit_keys(visit, band, cells):
    prefix = f'{ARCHIVE}/r01006_p_v{visit[5:]}_'
    keys = {}
    with requests.Session() as session:
        params = {'list-type': '2', 'prefix': prefix}
        while True:
            response = session.get(BUCKET, params=params, timeout=(10, 20))
            response.raise_for_status()
            data = ElementTree.fromstring(response.content)
            for obj in data.findall('{*}Contents'):
                name = obj.findtext('{*}Key')
                parts = PurePosixPath(name).name.split('_')
                if len(parts) == 6 and parts[3] in cells and name.endswith(f'_{band.lower()}_cat.parquet'):
                    keys[name] = (int(obj.findtext('{*}Size')), obj.findtext('{*}ETag'))
            following = data.findtext('{*}NextContinuationToken')
            if following is None:
                return sorted(keys.items())
            params['continuation-token'] = following


def mosaic(key, listing, targets, band):
    name = PurePosixPath(key).name
    with requests.Session() as session:
        remote = RemoteObject(session, BUCKET+'/'+key)
        with ParquetRanges(remote) as stream:
            f = pq.ParquetFile(stream)
            metadata = f.metadata.metadata
            corners = footprint(metadata)
            if metadata[b'roman.meta.filename'].decode() != name or (
                metadata[b'roman.meta.instrument.optical_element'].decode() != band
            ) or (remote.size, remote.etag) != listing:
                raise ValueError('Embedded skycell name, filter, size or ETag mismatch')
            coverage = contains(corners, coordinates(targets))
            overlapping = [target for target, covered in zip(targets, coverage, strict=True) if covered]
            row = dict(filename=name, footprint=corners.tolist(), etag=remote.etag,
                       pipeline=metadata[b'source_catalog.versions.romancal'].decode(), rows=f.metadata.num_rows)
            row['candidates'] = get_subset(f, overlapping) if overlapping else []
            row['status'] = 'verified' if overlapping else 'outside_cohort'
            row['downloaded_bytes'] = remote.transferred
            return row


def search(job, targets, cells):
    field, visit, band = job
    receipt = dict(field=field, visit=visit, filter=band)
    try:
        keys = visit_keys(visit, band, cells)
    except (requests.RequestException, OSError) as error:
        return dict(receipt, status='listing_unavailable', error=transport_failure(error), items=[])
    products = []
    for key, listing in keys:
        try:
            row = mosaic(key, listing, targets, band)
        except (TransportError, requests.RequestException, OSError) as error:
            row = dict(filename=PurePosixPath(key).name, status='archive_unavailable',
                       error=transport_failure(error))
        products.append(row)
    return dict(receipt, status='checked' if products else 'no_candidate_cells_listed', items=products)


def unique_visit_rows(receipts):
    for visit in receipts:
        verified = [row for row in visit['items'] if row['status'] == 'verified']
        per_source = {}
        for product in verified:
            for candidate in product['candidates']:
                key = candidate['source_id']
                neighbors = candidate['neighbors']
                separation = neighbors[0]['separation_arcsec'] if neighbors else float('inf')
                # Prefer a row in the core of the skycell when a boundary yields duplicates.
                edge = bool((neighbors[0]['flagged_spatial_id'] or 0) >> 59 & 1) if neighbors else True
                score = (separation > .20, edge, separation)
                if key not in per_source or score < per_source[key][0]:
                    per_source[key] = (score, product, candidate)
        groups = {}
        for _, product, candidate in per_source.values():
            groups.setdefault(product['filename'], []).append(candidate)
        for name, rows in groups.items():
            yield dict(filename=name, field=visit['field'], filter=visit['filter'], status='verified',
                       parent=visit['visit'], conversion_uncertainty_fraction=0., candidates=rows)


def check(sample, inputs, record):
    anchors = []
    for x, y in ANCHOR_CELLS:
        key = f'{ARCHIVE}/{ANCHOR}_{GRID}x{x}y{y}_f106_cat.parquet'
        center, etag = probe_key(key)
        anchors.append(center)
        record('verify_skycell_grid_anchor', 'succeeded', key=key, ra_dec=center.tolist(), etag=etag)
    fields = {field: [candidate for candidate in sample if candidate['field'] == field]
              for field in {row['field'] for row in sample}}
    cells = {field: candidate_cells(targets, anchors) for field, targets in fields.items()}
    jobs = list(dict.fromkeys((row['field'], row['product'].split('_')[0][1:], row['filter'])
                              for row in inputs))
    with ThreadPoolExecutor(max_workers=4) as pool:
        futures = [pool.submit(search, job, fields[job[0]], cells[job[0]]) for job in jobs]
        receipts = []
        for future in futures:
            trial = future.result()
            receipts.append(trial)
            counts = dict(Counter(row['status'] for row in trial['items']))
            info = dict(field=trial['field'], visit=trial['visit'], filter=trial['filter'],
                        lookup_status=trial['status'], outcome_counts=counts)
            record('check_official_skycell', 'succeeded', **info)
            print(info, flush=True)
    pairs = paired_rows(sample, list(unique_visit_rows(receipts)))
    assessed = [assess(candidate, pairs[candidate['field'], candidate['source_id']]) for candidate in sample]
    counts = dict(Counter(row['verdict'] for row in assessed))
    record('compare_skycell_photometry', 'succeeded', counts=counts)
    return dict(candidate_cells={field: sorted(area) for field, area in cells.items()},
                skycell_catalogs=receipts, candidates=assessed, counts=counts)


def combined_report(sample, detector, mosaic, out, record):
    detector_pairs = paired_rows(sample, detector)
    mosaic_pairs = paired_rows(sample, list(unique_visit_rows(mosaic)))
    assessed = []
    selected = []
    for candidate in sample:
        key = candidate['field'], candidate['source_id']
        chosen = {}
        for arm, pairs in [('detector', detector_pairs), ('skycell', mosaic_pairs)]:
            for row in pairs[key]:
                visit = row['parent'].split('_')[0][1:] if arm == 'detector' else row['parent']
                slot = (visit, row['filter'])
                score = (row['status'] != 'matched_psf_usable',
                         not row['status'].startswith('matched_psf_'), arm != 'detector')
                if slot not in chosen or score < chosen[slot][0]:
                    chosen[slot] = (score, dict(row, category=arm, visit=visit))
        rows = [row for _, row in chosen.values()]
        result = assess(candidate, rows)
        result['matched_detector_visits'] = sum(row['category'] == 'detector' and
                                               row['status'].startswith('matched_psf_') for row in rows)
        result['matched_skycell_visits'] = sum(row['category'] == 'skycell' and
                                              row['status'].startswith('matched_psf_') for row in rows)
        assessed.append(result)
        selected.extend(rows)
    counts = dict(Counter(row['verdict'] for row in assessed))
    by_field = {field: dict(Counter(r['verdict'] for r in assessed if r['field'] == field))
                for field in sorted({r['field'] for r in assessed})}
    write_json(out/'comparison.json', dict(counts=counts, counts_by_field=by_field, candidates=assessed))
    csv_output(out/'candidates.csv', [{key: value for key, value in row.items() if key != 'bands'}
                                     for row in assessed])
    csv_output(out/'chosen_catalog_rows.csv', selected)
    record('merge_same_visit_detector_and_skycell_catalog_rows', 'succeeded', counts=counts,
           counts_by_field=by_field)
    print(counts, flush=True)
