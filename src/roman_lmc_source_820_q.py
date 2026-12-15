"""Verify Dataset Q coverage and measure a bounded color sequence for source 820."""

import argparse
from collections import defaultdict
from concurrent.futures import ThreadPoolExecutor
from contextlib import closing
import csv
import io
from itertools import combinations
from pathlib import Path
import shutil
import sqlite3
from tempfile import TemporaryDirectory
import time

import asdf
from astropy.stats import sigma_clipped_stats
import numpy as np
import requests
from scipy.spatial import cKDTree

from expanded_sample import write_json
from kepler_overlap_cutouts import apertures, nominal_margins, patch_margin
from progress import progress_run
from real_photometry import resource_log, sources
from roman_dense_cutouts import durable_asdf, sha
from roman_lmc_17det_acquire import open_named_product
from roman_lmc_17det_report import read_json
from roman_lmc_confirmation import archived
from roman_lmc_discovery_archive import BANDS
from roman_lmc_discovery_publish import copy_verified
from roman_lmc_microstamps import RemoteObject, TransportError, atomic_bytes, header_tree, transport_failure
from roman_lmc_microstamps_transport import read_stamps
from roman_lmc_night_errors import scaled_mad
from roman_pilot import DownloadError, cloud_download
from roman_visit_precision import aperture_geometry, aperture_weights
from validate_source import csv_output


OUT, WORK, PRIOR = map(Path, ('/output', '/night', '/source-820'))
LEDGER = Path('/shared/progress.sqlite3')
VISITS, SIAF = Path('/metadata/visits_Q.csv'), Path('/siaf.xml')
HALF_WIDTH = 120
MIN_MARGIN = HALF_WIDTH + 5
SOURCE = 820
PHASE_SCALE_MAG = 2.5/np.log(10.) * .0555
PIVOT_MICRONS = dict(zip(
    ('F062','F087','F106','F129','F158','F184','F213'),
    (.6291,.8696,1.0567,1.2901,1.5749,1.8394,2.1230),
    strict=True))


def scene_coordinates(sky):
    patch = Path('/previous/wfi01-cadence_pixels.npz')
    receipt = read_json(archived(Path('/evidence/wfi01-cadence_extraction.json')))
    if sha(patch) != receipt['checkpoint_sha256']:
        raise ValueError('Source and neighbor coordinates do not match the sealed Dataset M photometry')
    with np.load(patch) as data:
        xy, brightness = data['xy'], data['brightness']
        distance = np.linalg.norm(xy-xy[SOURCE], axis=1)
        close = np.flatnonzero((distance > 1.) & (distance <= 13.) & (brightness >= .025*brightness[SOURCE]))
        neighbors = sorted(close, key=lambda j: -brightness[j])[:5]
        scene = data['sky'][:, [SOURCE, *neighbors]].T
    np.testing.assert_allclose(scene[0],sky,rtol=0.,atol=1e-9)
    return scene, [int(n) for n in neighbors]


def exposure(session, row):
    identity = row['visit'], row['detector'], row['filter']
    cloud = row.get('cloud')
    public = f'stpubdata.s3.us-east-1.amazonaws.com/roman/public/1006/L2/{row["product"]}'
    if cloud == public:
        remote = RemoteObject(session, f'https://{cloud}')
        prefix, wcs, actual = header_tree(remote.read(0, 131072))
        if actual != identity:
            raise ValueError('Pinned Dataset Q object differs from the expected product')
        return remote, wcs, prefix, dict(visit=row['visit'], product=row['product'], cloud=cloud,
                                       bytes=remote.size, etag=remote.etag)
    try:
        return open_named_product(session, row['product'], *identity)
    except (RuntimeError, TransportError, requests.RequestException):
        url, cloud, _receipt = cloud_download(row['product'])
        remote = RemoteObject(session, url)
        prefix, wcs, actual = header_tree(remote.read(0, 131072))
        if actual != identity:
            raise ValueError('Cloud header does not match the requested Dataset Q product')
        return remote, wcs, prefix, dict(visit=row['visit'], product=row['product'], cloud=cloud,
                                       bytes=remote.size, etag=remote.etag)


def nominal_candidates(sky):
    detectors = apertures(SIAF)
    scale = 3600*np.array([np.cos(np.deg2rad(sky[1])), 1.])
    selections = defaultdict(list)
    with VISITS.open(encoding='utf-8-sig', newline='') as stream:
        official = [row for row in csv.DictReader(stream)
                    if row['car_execution'] == 'CAR-138' and row['visit_id'].startswith('01006')
                    and row['exposure_type'] == 'WFI_IMAGE']
    if not official:
        raise ValueError('No official Dataset Q rows in the cached visit list')
    for row in official:
        margin = nominal_margins(row, detectors, np.zeros((1, 2)), sky_origin=sky, sky_scale=scale)[:, 0]
        for detector, value in zip(detectors, margin, strict=True):
            if value < -15:
                continue
            for band in BANDS:
                if row['filters'] != band+'×1':
                    continue
                visit = row['visit_id']
                selections[band].append(dict(
                    visit=visit, detector=detector, filter=band, utc=row['start_utc'],
                    product=f'r{visit}_0001_{detector.lower()}_{band.lower()}_cal.asdf',
                    nominal_margin_arcsec=float(value)))
    return {band: sorted(selections[band], key=lambda row: (-row['nominal_margin_arcsec'], row['visit']))
            for band in BANDS}, len(official)


def probe(row, sky):
    file = WORK/'headers'/row['product']
    receipt = file.with_suffix('.json')
    if receipt.is_file():
        previous = read_json(receipt)
        if sha(file) != previous['header_sha256']:
            raise ValueError('Coverage header checksum mismatch')
        return previous
    for wait in (0, 1, 3):
        if wait:
            time.sleep(wait)
        try:
            with requests.Session() as session:
                remote, wcs, prefix, identity = exposure(session, row)
                margin = float(patch_margin(wcs, sky))
                footprint = np.asarray(wcs.invert(*sky, with_bounding_box=False))
                result = dict(row, **{k: identity[k] for k in ('cloud','bytes','etag')},
                              margin_px=margin if np.isfinite(margin) else None,
                              target_pixel=footprint.tolist() if np.isfinite(footprint).all() else None,
                              status='verified_overlap' if np.isfinite(margin) and margin >= MIN_MARGIN
                              else 'outside_or_edge', header_bytes=remote.transferred)
            atomic_bytes(file, prefix)
            result['header_sha256'] = sha(file, retries=5)
            write_json(receipt, result)
            return result
        except (OSError, ValueError, RuntimeError, DownloadError, requests.RequestException) as error:
            failure = transport_failure(error)
    return dict(row, status='archive_header_unavailable', error=failure)


def coverage(record):
    source = read_json(archived(PRIOR/'source_820_followup.json'))
    sky = np.asarray(source['sky_deg'])
    candidates, n_visits = nominal_candidates(sky)
    (WORK/'headers').mkdir(exist_ok=True)
    bands = {}
    with ThreadPoolExecutor(max_workers=6) as pool:
        for band, rows in candidates.items():
            results = []
            for begin in range(0, len(rows), 5):
                results.extend(pool.map(lambda row: probe(row, sky), rows[begin:begin+5]))
                if sum(row['status']=='verified_overlap' for row in results) >= 3:
                    break
            verified = sorted((row for row in results if row['status']=='verified_overlap'),
                              key=lambda row: (-row['margin_px'], row['visit']))
            bands[band] = dict(status='verified_overlap' if verified else
                               'no_nominal_overlap' if not rows else 'no_verified_overlap',
                               nominal_candidates=len(rows), probed=len(results), verified=verified, attempts=results)
            record('q_source_820_filter_coverage', 'succeeded', filter=band, checked=len(results),
                   verified=len(verified), status_label=bands[band]['status'])
    path = OUT/'coverage.json'
    write_json(path, dict(source=SOURCE, sky_deg=sky.tolist(), visit_list_sha256=sha(VISITS),
                          siaf_sha256=sha(SIAF), official_visits=n_visits, minimum_margin_px=MIN_MARGIN, bands=bands))
    record('q_source_820_coverage_sealed', 'succeeded', sha256=sha(path),
           bands=[band for band, row in bands.items() if row['verified']])


def sealed_coverage():
    path = OUT/'coverage.json'
    with closing(sqlite3.connect(f'file:{LEDGER}?mode=ro', uri=True)) as db:
        success = db.execute(
            "SELECT count(*) FROM events e JOIN runs r ON e.run_id=r.id "
            "WHERE e.stage='q_source_820_coverage_sealed' AND e.status='succeeded' AND r.status='succeeded' "
            "AND json_extract(e.details,'$.sha256')=?", (sha(path),)).fetchone()[0]
    if not success:
        raise ValueError('Pixel acquisition requires the verified WCS coverage checkpoint')
    result = read_json(path)
    if sha(VISITS) != result['visit_list_sha256'] or sha(SIAF) != result['siaf_sha256']:
        raise ValueError('Dataset Q pointing inputs changed after the coverage check')
    return result


def cutout(row, scene):
    product = row['product']
    relative = Path('q')/Path(product).stem/f'{SOURCE}.asdf'
    dest = WORK/'micro-stamps'/relative
    dest.parent.mkdir(parents=True, exist_ok=True)
    marker = dest.with_suffix('.json')
    header = WORK/'headers'/product
    if sha(header) != row['header_sha256'] or row['status'] != 'verified_overlap':
        raise ValueError('Pixel request must match a verified coverage header')
    if marker.is_file():
        saved = read_json(marker)
        if sha(dest) != saved['sha256'] or saved['header_sha256'] != row['header_sha256']:
            raise ValueError('Cutout receipt does not match the archived pixels and header')
        return saved
    expected = header.read_bytes()
    half = row.get('half_width', HALF_WIDTH)
    for delay in (0, 2, 5):
        if delay:
            time.sleep(delay)
        try:
            with requests.Session() as session:
                remote, wcs, prefix, identity = exposure(session, row)
                if (prefix != expected or identity['etag'] != row['etag'] or identity['bytes'] != row['bytes']
                        or identity['cloud'] != row['cloud']):
                    raise ValueError('Dataset Q object changed after the WCS coverage check')
                center = np.asarray(wcs.invert(*scene[0], with_bounding_box=False))
                if patch_margin(wcs, scene[0]) < half+5 or not np.isfinite(center).all():
                    raise ValueError('Dataset Q cutout does not fit the calibrated WCS')
                origin = np.rint(center).astype(int) - half
                bounds = [(*origin, *(origin+2*half+1))]
                pixels = read_stamps(prefix, remote.read, remote.size, bounds, read_ahead=1024**2)
            with asdf.open(io.BytesIO(prefix), lazy_load=True) as item:
                phot = item['roman']['meta']['photometry']
                calibration = dict(conversion_megajanskys=float(phot['conversion_megajanskys']),
                                   pixelarea_steradians=float(phot['pixel_area']),
                                   conversion_uncertainty=float(phot['conversion_megajanskys_uncertainty']))
            provenance = {k: row[k] for k in ('product','visit','utc','detector','filter','header_sha256','etag','cloud')}
            provenance.update(calibration, source=SOURCE, bounds=origin.tolist(), scene_positions_deg=scene.tolist(),
                              width_px=2*half+1)
            checksum = durable_asdf(dest, dict(wcs=wcs, provenance=provenance, **{k: v[0] for k, v in pixels.items()}))
            if sha(dest, retries=5) != checksum:
                raise ValueError('Dataset Q cutout write did not match its read-back checksum')
            result = dict(provenance, sha256=checksum, path=relative.as_posix(),
                          downloaded_bytes=remote.transferred, status='verified')
            write_json(marker, result)
            return result
        except (OSError, TransportError, RuntimeError, DownloadError, requests.RequestException) as error:
            failure = transport_failure(error)
    return dict(product=product, filter=row['filter'], status='unavailable', error=failure)


def choose_retry(coverage_plan, previous):
    received = {row['product'] for row in previous['attempts']}
    reported = read_json(OUT/'colors.json')
    candidates = []
    for band in ('F062','F213','F106','F158','F087','F184','F129','F146'):
        if reported['bands'][band]['status'] == 'measured':
            continue
        used_detectors = {row.get('detector') for row in previous['attempts'] if row['filter']==band}
        remaining = [row for row in coverage_plan['bands'][band]['verified']
                     if row['product'] not in received and row['margin_px'] >= 245]
        if remaining:
            selected = min(remaining, key=lambda row: (row['detector'] != 'WFI01',
                                                       row['detector'] in used_detectors, -row['margin_px']))
            candidates.append(dict(selected, half_width=240))
    return candidates[:4]


def acquire(record, retry=False):
    plan = sealed_coverage()
    scene, neighbors = scene_coordinates(plan['sky_deg'])
    path = OUT/'cutout_receipts.json'
    previous = read_json(path) if path.is_file() else None
    if previous is not None and previous['coverage_sha256'] != sha(OUT/'coverage.json'):
        raise ValueError('Cutout receipt set does not match the plan')
    if retry:
        if previous is None or previous['retry_done']:
            raise ValueError('Retry requires a measured first set and is limited to one pass')
        selected = choose_retry(plan, previous)
    else:
        selected = [row for band in BANDS for row in
                    plan['bands'][band]['verified'][:2 if band in ('F062','F213') else 1]]
    with ThreadPoolExecutor(max_workers=4) as pool:
        attempts = list(pool.map(lambda row: cutout(row, scene), selected))
    for row in attempts:
        record('q_source_820_cutout', 'succeeded', product=row['product'], filter=row['filter'],
               outcome=row['status'], range_bytes=row.get('downloaded_bytes'), error=row.get('error'))
    combined = previous['attempts'] + attempts if retry else attempts
    write_json(path, dict(coverage_sha256=sha(OUT/'coverage.json'), scene_neighbor_ids=neighbors,
                          attempts=combined, retry_done=retry))
    record('q_source_820_cutouts_sealed', 'succeeded', acquired=sum(row['status']=='verified' for row in combined),
           bytes=sum(row.get('downloaded_bytes',0) for row in combined), sha256=sha(path))


def combine_photometry(measurements, plan):
    bands = {}
    for band in BANDS:
        rows = [row for row in measurements if row['filter'] == band]
        detections = [row for row in rows if row['status'] == 'measured']
        if not detections:
            bands[band] = dict(status='no_qualified_detection' if rows else plan['bands'][band]['status'],
                               attempted=len(rows), upper_3sigma_microjy=min(
                                   (row['upper_3sigma_microjy'] for row in rows
                                    if row.get('upper_3sigma_microjy') is not None), default=None))
            continue
        best = min(detections, key=lambda row: row['error_microjy']/row['flux_microjy'])
        value = best['flux_microjy']
        error = best['error_microjy']
        # Keep the median for multiple dithers without treating calibration and
        # a variable source's non-simultaneous phases as independent errors.
        if len(detections)>1:
            fluxes = [row['flux_microjy'] for row in detections]
            value = float(np.median(fluxes))
            error = float(max(error, (max(fluxes)-min(fluxes))/2))
        largest = max((abs(best['flux_microjy']-row['flux_microjy'])/
                       np.hypot(best['error_microjy'],row['error_microjy']) for row in detections), default=0.)
        bands[band] = dict(status='measured' if largest <= 3. else 'dither_disagreement',
                           attempted=len(rows), detections=len(detections), flux_microjy=value, error_microjy=error,
                           ab_mag=float(-2.5*np.log10(value/3.631e9)),
                           ab_mag_error=float(2.5/np.log(10.)*error/value),
                           dither_difference_sigma=float(largest), utc=[row['utc'] for row in detections])
    colors = {}
    for a,b in combinations((band for band in BANDS if bands[band]['status']=='measured'), 2):
        blue, red = bands[a], bands[b]
        error = float(np.hypot(blue['ab_mag_error'],red['ab_mag_error']))
        colors[f'{a}-{b}'] = dict(ab_color=blue['ab_mag']-red['ab_mag'], measurement_error=error,
                                 error_with_phase_scale=float(np.hypot(error,np.sqrt(2)*PHASE_SCALE_MAG)))
    return bands, colors


def continuum_check(bands):
    """Use narrow-band pivots for a descriptive color-temperature check."""
    usable = [key for key in PIVOT_MICRONS if bands[key]['status'] == 'measured']
    if len(usable) < 3:
        return dict(status='insufficient_narrow_band_detections', bands=usable)
    wavelength = np.array([PIVOT_MICRONS[key] for key in usable])
    observed = np.array([bands[key]['ab_mag'] for key in usable])
    sigma = np.hypot([bands[key]['ab_mag_error'] for key in usable], PHASE_SCALE_MAG)
    weight = sigma**-2
    temperatures = np.arange(2800., 14001., 25.)
    blackbody_fnu = wavelength**-3 / np.expm1(14387.77/(temperatures[:, None]*wavelength))
    base = -2.5*np.log10(blackbody_fnu)
    av = np.arange(0., 2.001, .02)
    # This smooth attenuation curve supplies a color degeneracy check.
    reddened = base[:, None, :] + av[None, :, None]*(wavelength/.55)**-1.7
    residual = observed - reddened
    residual -= np.average(residual, weights=weight, axis=-1)[..., None]
    chi2 = np.sum(residual**2*weight, axis=-1)
    best_t, best_av = np.unravel_index(np.argmin(chi2), chi2.shape)
    t0 = int(np.argmin(chi2[:, 0]))
    return dict(status='approximate_color_check', bands=usable,
                unreddened_color_temperature_kelvin=float(temperatures[t0]),
                unreddened_chi2=float(chi2[t0, 0]), unreddened_dof=len(usable)-2,
                free_reddening_temperature_kelvin=float(temperatures[best_t]),
                free_reddening_av=float(av[best_av]), free_reddening_chi2=float(chi2[best_t, best_av]),
                cool_below_4500K_min_chi2=float(chi2[temperatures <= 4500].min()),
                warm_6500_to_8500K_min_chi2=float(chi2[(temperatures >= 6500) & (temperatures <= 8500)].min()),
                wavelength_source='https://roman-docs.stsci.edu/roman-instruments/the-wide-field-instrument/observing-with-the-wfi/wfi-optical-elements',
                approximation='Blackbody at published pivots, free normalization, model extinction Aλ ∝ λ^-1.7.')


def bright_reference_sky(sky):
    patch = Path('/previous/wfi01-cadence_pixels.npz')
    seal = read_json(archived(Path('/evidence/wfi01-cadence_extraction.json')))
    if sha(patch) != seal['checkpoint_sha256']:
        raise ValueError('Registration references differ from the sealed Dataset M patch')
    with np.load(patch) as data:
        reference = data['sky'].T
        displacement = (reference-sky)*np.array([np.cos(np.deg2rad(sky[1])),1.])*3600
        distance = np.linalg.norm(displacement, axis=1)
        possible = np.flatnonzero((distance>2.) & (distance<39.) & (data['ratio']<.65) & ~data['saturated'])
        return reference[possible[np.argsort(-data['brightness'][possible])[:600]]]


def flux_with_sky_mask(frame, center, radius, detections):
    stamp = aperture_geometry(frame[0].shape,center,radius)
    if stamp is None:
        return None
    _, xx, yy, _, pixel_area = stamp
    local = detections[np.linalg.norm(detections-center,axis=1)<13.]
    blocked = np.zeros(xx.shape, dtype=bool)
    for neighbor in local:
        if np.linalg.norm(neighbor-center)>1.4:
            blocked |= np.hypot(xx-neighbor[0], yy-neighbor[1])<2.7
    fit = aperture_weights(frame,center,radius,sky_exclude=blocked,allow_masked_wings=(radius<=4.))
    if fit is None:
        return None
    region, _, _, area, weights, _ = fit
    used = weights != 0
    return (float(weights[used] @ frame[0][region][used]),
            float(np.linalg.norm(weights[used] * frame[1][region][used])),
            float(1-area.sum()/pixel_area.sum()))


def growth_photometry(path, receipt, reference_sky):
    """Cross-check color with locally registered finite-aperture fluxes."""
    with asdf.open(path, lazy_load=True) as item:
        data, err, dq = (np.asarray(item[k]) for k in ('data','err','dq'))
        wcs = item['wcs']
        sky = np.array(receipt['scene_positions_deg'])
        origin = np.array(receipt['bounds'])
        position = np.asarray(wcs.invert(*sky.T, with_bounding_box=False)).T-origin
        reference = np.asarray(wcs.invert(*reference_sky.T, with_bounding_box=False)).T-origin
    mask = (dq!=0) | ~np.isfinite(data) | ~np.isfinite(err) | (err<=0)
    _, background, scatter = sigma_clipped_stats(data, mask=mask)
    image = np.where(mask,0.,data-background)
    frame = image, err, dq, mask, scatter
    catalog, xy = sources(image, mask, scatter)
    lookup = cKDTree(xy)
    dims = np.array(image.shape[::-1])
    ok = np.isfinite(reference).all(axis=1) & ((reference>=14) & (reference<dims-14)).all(axis=1)
    projected = reference[ok]
    distances, nearest = lookup.query(projected)
    matched = (distances<2.5) & (np.bincount(nearest, minlength=len(xy))[nearest]==1)
    if matched.sum()<8:
        return dict(status='fit_requires_review', reason='fewer than eight independent local registration stars')
    difference = xy[nearest[matched]]-projected[matched]
    shift = np.median(difference, axis=0)
    residual = np.linalg.norm(difference-shift,axis=1)
    keep = residual<1.
    if keep.sum()<8:
        return dict(status='fit_requires_review', reason='no coherent local source registration')
    shift = np.median(difference[keep],axis=0)
    center = position[0]+shift
    target_separation, _ = lookup.query(center)
    if target_separation>1.25:
        return dict(status='fit_requires_review', reason='no catalog detection at the registered target position',
                    target_detection_distance_px=float(target_separation))
    neighbors = xy[lookup.query_ball_point(center, 15.)]
    neighbors = np.vstack((neighbors, position[1:]+shift))
    radii = (3.,4.,6.)
    target = [flux_with_sky_mask(frame,center,r,neighbors) for r in radii[:2]]
    if any(v is None for v in target):
        return dict(status='fit_requires_review', reason='DQ or sky coverage prevents the independent aperture',
                    registration_stars=int(keep.sum()))
    nearest_distance = lookup.query(xy,k=2)[0][:,1]
    valid = ((xy>=13.)&(xy<dims-13.)).all(axis=1) & (nearest_distance>7.2)
    valid &= np.linalg.norm(xy-center,axis=1)>15.
    ids = np.flatnonzero(valid)
    ids = ids[np.argsort(-np.asarray(catalog['flux'])[ids])][:100]
    measured = []
    for j in ids:
        point = xy[j]
        companions = xy[lookup.query_ball_point(point, 15.)]
        rates = [flux_with_sky_mask(frame,point,r,companions) for r in radii]
        if any(value is None for value in rates):
            continue
        large, error, _ = rates[-1]
        if large <= 12*error:
            continue
        ratios = np.array([value[0]/large for value in rates[:2]])
        if ((ratios>.48)&(ratios<1.05)).all():
            measured.append(ratios)
    if len(measured)<4:
        return dict(status='fit_requires_review', reason='fewer than four valid aperture-correction stars',
                    growth_stars=len(measured), raw_3px_rate=target[0][0], raw_3px_error=target[0][1])
    growth = np.asarray(measured)
    mean = np.median(growth, axis=0)
    relative_scatter = scaled_mad(growth,axis=0)/mean
    values = np.array([x[0] for x in target])/mean
    formal = np.array([x[1] for x in target])/mean
    factor = receipt['conversion_megajanskys']*receipt['pixelarea_steradians']*1e12
    calibration = receipt['conversion_uncertainty']/receipt['conversion_megajanskys']
    flux = float(values[0]*factor)
    error = float(factor*np.linalg.norm([formal[0], values[0]*calibration,
                                       values[0]*relative_scatter[0], .07*values[0], values[0]-values[1]]))
    consistent = abs(values[0]-values[1]) <= 3*np.hypot(*formal)+abs(.15*values[0])
    detected = flux>3*error and consistent
    return dict(status='measured' if detected else 'nondetection' if consistent else 'fit_requires_review',
                reason=None if consistent else 'three- and four-pixel apertures disagree',
                method='registered_growth_corrected_aperture', flux_microjy=flux, error_microjy=error,
                ab_mag=float(-2.5*np.log10(flux/3.631e9)) if detected else None,
                upper_3sigma_microjy=None if detected or not consistent else float(max(0.,flux)+3*error),
                registration_stars=int(keep.sum()), registration_shift_px=shift.tolist(),
                target_detection_distance_px=float(target_separation), growth_stars=len(growth),
                growth_factors=mean.tolist(), growth_scatter=relative_scatter.tolist(),
                four_pixel_flux_microjy=float(values[1]*factor), aperture_reference_radius_px=6.)


def measure(record):
    from roman_lmc_phase_lead_data import q_color

    plan = sealed_coverage()
    acquisitions = read_json(OUT/'cutout_receipts.json')
    if acquisitions['coverage_sha256'] != sha(OUT/'coverage.json'):
        raise ValueError('Photometry cutouts differ from the verified WCS plan')
    rows = []
    reference = bright_reference_sky(plan['sky_deg'])
    prior = {row['product']:row for row in read_json(OUT/'colors.json')['measurements']} if (OUT/'colors.json').is_file() else {}
    for receipt in acquisitions['attempts']:
        if receipt['status'] != 'verified':
            continue
        path = WORK/'micro-stamps'/receipt['path']
        if sha(path) != receipt['sha256']:
            raise ValueError('Science cutout checksum mismatch')
        target = OUT/'cutouts'/Path(receipt['product']).name
        if copy_verified(path, target) != receipt['sha256']:
            raise ValueError('Archived color cutout did not match its acquisition receipt')
        first = prior.get(receipt['product'])
        if first is None:
            try:
                first = q_color(receipt, record)
            except (ValueError, IndexError, np.linalg.LinAlgError, RuntimeError) as error:
                first = dict(status='fit_requires_review', reason=str(error))
        first = first.get('psf_result', first)
        try:
            growth = growth_photometry(path, receipt, reference)
        except (ValueError, IndexError, np.linalg.LinAlgError, RuntimeError) as error:
            growth = dict(status='fit_requires_review', reason=str(error))
        row = first if first['status']=='measured' or growth['status'] != 'measured' else growth
        if first['status']=='measured' and growth['status']=='measured':
            disagreement = abs(first['flux_microjy']-growth['flux_microjy'])/np.hypot(
                first['error_microjy'],growth['error_microjy'])
            if disagreement>3.:
                row = dict(first, status='fit_requires_review', reason='independent apertures disagree',
                           extraction_difference_sigma=float(disagreement))
        identity = {k:receipt[k] for k in ('product','filter','detector','utc')}
        rows.append(dict(row) | identity | dict(cutout_path=str(target.relative_to(OUT)), psf_result=first, growth_result=growth))
        record('q_source_820_band_photometry', 'succeeded', filter=receipt['filter'], product=receipt['product'],
               outcome=row['status'], flux_microjy=row.get('flux_microjy'))
    bands, colors = combine_photometry(rows, plan)
    csv_output(OUT/'exposure_photometry.csv', rows, fields=sorted({key for row in rows for key in row}))
    report = OUT/'colors.json'
    write_json(report, dict(bands=bands, ab_colors=colors, phase_scale_per_band_mag=PHASE_SCALE_MAG,
                           continuum_check=continuum_check(bands),
                           measurements=rows, coverage_sha256=sha(OUT/'coverage.json'),
                           receipt_sha256=sha(OUT/'cutout_receipts.json'), code_sha256=sha(Path(__file__))))
    record('q_source_820_colors_written', 'succeeded', sha256=sha(report),
           qualified=[band for band in BANDS if bands[band]['status']=='measured'])


def seal_results():
    with TemporaryDirectory(dir=OUT) as directory:
        temp = Path(directory)
        with closing(sqlite3.connect(LEDGER)) as live, closing(sqlite3.connect(temp/'progress.sqlite3')) as snapshot:
            live.backup(snapshot)
            if snapshot.execute('PRAGMA integrity_check').fetchall() != [('ok',)]:
                raise ValueError('Dataset Q SQLite archive failed integrity check')
        (temp/'progress.sqlite3').replace(OUT/'progress.sqlite3')
        manifest = temp/'SHA256SUMS'
        paths = sorted(p for p in OUT.rglob('*') if p.is_file() and temp not in p.parents and p.name != 'SHA256SUMS')
        manifest.write_text(''.join(f'{sha(p)}  {p.relative_to(OUT)}\n' for p in paths))
        manifest.replace(OUT/'SHA256SUMS')


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('stage', choices=STAGES)
    stage = parser.parse_args().stage
    with (
        progress_run(LEDGER, f'roman_lmc_source_820_q_{stage}') as record,
        resource_log(OUT/f'{stage}_resources.csv', working_set_guard=True) as resources,
    ):
        if shutil.disk_usage(WORK).free < 3*1024**3:
            raise ValueError('Insufficient staging space for a bounded color sequence')
        try:
            STAGES[stage](record)
        finally:
            record('resource_monitor', 'succeeded', **resources)
    if stage == 'measure':
        seal_results()


STAGES = dict(coverage=coverage, acquire=acquire, measure=measure, retry=lambda record: acquire(record, retry=True))

if __name__ == '__main__':
    main()
