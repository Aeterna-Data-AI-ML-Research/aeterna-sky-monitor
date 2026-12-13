"""Read and register sealed, native Dataset Q images for source 58 only."""
from __future__ import annotations

from collections import Counter
from dataclasses import dataclass
import json
from pathlib import Path

import numpy as np
from photutils.psf import EPSFBuilder, EPSFStar, EPSFStars, ImagePSF
from scipy.ndimage import gaussian_filter
from scipy.spatial import cKDTree
from scipy.stats import binned_statistic_2d

from roman_dense_photometry import psf_samples
from roman_lmc_confirmation import archived
from roman_lmc_solar_screen import aperture, load_exposure, register


TARGET = np.array([80.08332824, -69.21715530])
DEG_TO_TANGENT = 3600 * np.array([np.cos(np.deg2rad(TARGET[1])), 1])
ROOT = Path('/repo')
BLUE = ('F062', 'F087')
TARGET_L4_BLUE = dict(F062=23.3855429744, F087=23.2341696792)
INPUTS = [('q-1272', 'q_1272_manifest.json'), ('q-1272-retry', 'q_1272_retry_manifest.json')]
LOCAL_RADIUS = 12
OVERSAMPLE = 4


@dataclass
class Visit:
    exposure: object
    shift: np.ndarray
    tree: cKDTree
    registration_stars: int
    registration_rms: float
    psf: ImagePSF | None = None
    alternate: ImagePSF | None = None

    @property
    def band(self):
        return self.exposure.receipt['filter']

    @property
    def visit_id(self):
        return self.exposure.receipt['visit']

    @property
    def calibration(self):
        row = self.exposure.receipt
        return row['conversion_megajanskys'] * row['pixelarea_steradians'] * 1e12

    def pixel(self, tangent):
        world = TARGET + np.asarray(tangent) / DEG_TO_TANGENT
        return np.asarray(self.exposure.wcs.invert(*world.T, with_bounding_box=False)).T - self.exposure.origin + self.shift

    def tangent(self, xy):
        radec = np.asarray(self.exposure.wcs(*(np.asarray(xy) + self.exposure.origin - self.shift).T)).T
        return (radec - TARGET) * DEG_TO_TANGENT

    def core_is_clean(self, tangent):
        xy = self.pixel(tangent)
        if not np.isfinite(xy).all() or not np.all((xy >= LOCAL_RADIUS+3) & (xy < self.exposure.dimensions-LOCAL_RADIUS-3)):
            return False
        ix, iy = np.rint(xy).astype(int)
        dy, dx = np.mgrid[iy-2:iy+3, ix-2:ix+3]
        core = np.hypot(dx-xy[0], dy-xy[1]) <= 1.75
        return not self.exposure.image[3][dy[core], dx[core]].any()


def load_visits(record):
    receipts = []
    for directory, filename in INPUTS:
        manifest = archived(ROOT/'outputs/roman-lmc-discovery'/filename)
        for band, row in json.loads(manifest.read_text()).items():
            if row['status'] != 'verified':
                continue
            path = ROOT/'tmp/roman-lmc-discovery'/directory/f'{band}.asdf'
            if not row['product'].startswith('r01006') or row['filter'] != band:
                raise ValueError(f'Wrong Dataset Q identity in {manifest}: {row["product"]}')
            receipts.append(load_exposure(path, row, row['cutout_sha256']))
            record('input_checksum', 'succeeded', band=band, product=row['product'], path=str(path),
                   sha256=row['cutout_sha256'], source_manifest=str(manifest))
    reference = next(e for e in receipts if e.receipt['filter'] == 'F087')
    target = np.asarray(reference.wcs.invert(*TARGET, with_bounding_box=False)) - reference.origin
    good = np.linalg.norm(reference.xy-target, axis=1) > 20
    good &= cKDTree(reference.xy).query(reference.xy, k=2)[0][:, 1] > 5
    reference_sky = np.asarray(reference.wcs(*(reference.xy[good]+reference.origin).T)).T
    visits, inventory = [], []
    for exposure in receipts:
        tree = cKDTree(exposure.xy)
        alignment = register(exposure, reference_sky, tree)
        r = exposure.receipt
        entry = dict(product=r['product'], band=r['filter'], visit_id=r['visit'], sha256=exposure.digest,
                     path=str(exposure.path), detections=len(exposure.xy))
        if alignment is None:
            entry['status'] = 'field_registration_unavailable'
        else:
            _, shift, nstars, rms = alignment
            visit = Visit(exposure, np.array(shift), tree, nstars, rms)
            entry.update(shift_px=shift, registration_stars=nstars, registration_rms_px=rms)
            entry['status'] = 'usable' if visit.core_is_clean([0, 0]) else 'core_flagged_or_insufficient_margin'
            if entry['status'] == 'usable':
                visits.append(visit)
        inventory.append(entry)
        record('field_registration_and_target_core', 'succeeded',
               outcome=entry['status'], **{k: v for k, v in entry.items() if k != 'status'})
    return visits, inventory


def candidate_scene(visits):
    """Use repeated DAO detections to fix nuisance positions before any model fit."""
    ordered = sorted(visits, key=lambda v: (v.band not in BLUE, v.band != 'F087', v.visit_id))
    sky = np.concatenate([v.tangent(v.exposure.xy) for v in ordered])
    visit_ids = np.concatenate([np.full(len(v.exposure.xy), i) for i, v in enumerate(ordered)])
    groups = cKDTree(sky).query_ball_point(sky, .16)
    used = set()
    catalog, coverage = [], []
    for index, _ in enumerate(sky):
        if index in used:
            continue
        nearby = [i for i in groups[index] if i not in used]
        used.update(nearby)
        catalog.append(np.median(sky[nearby], axis=0))
        coverage.append(len(set(visit_ids[nearby])))
    return np.asarray(catalog), np.asarray(coverage)


def crowding(catalog, center):
    distance = np.linalg.norm(catalog-center, axis=1)
    # Geometry inside the competing models' search region belongs to the target hypothesis.
    neighbors = np.sort(distance[(distance > .46) & (distance < 1.55)])
    return (float(neighbors[0]) if len(neighbors) else 1.55, len(neighbors))


def magnitude(visit, center):
    measured = aperture(visit.exposure, visit.tree, visit.pixel(center), 3.)
    if measured is None or measured[0] <= 2.5*measured[1]:
        return None
    return float(23.9 - 2.5*np.log10(measured[0]*visit.calibration/.8))


def select_controls(visits, catalog, coverage):
    blue = [v for v in visits if v.band in BLUE]
    repeated = catalog[coverage >= 2]
    proximity, density = crowding(repeated, [0, 0])
    target_mags = {b: [m for v in blue if v.band == b and (m := magnitude(v, [0, 0])) is not None] for b in BLUE}
    anchors = {b: np.median(target_mags[b]) if target_mags[b] else 23.25 for b in BLUE}
    ranked = []
    for index, (point, count) in enumerate(zip(catalog, coverage, strict=True)):
        if count < 3 or np.linalg.norm(point) < 2.2 or not all(v.core_is_clean(point) for v in blue):
            continue
        mags = {b: [m for v in blue if v.band == b and (m := magnitude(v, point)) is not None] for b in BLUE}
        if not all(len(mags[b]) == sum(v.band == b for v in blue) for b in BLUE):
            continue
        mags = {b: float(np.median(values)) for b, values in mags.items()}
        catalog_scale = {b: float(mags[b]-anchors[b]+TARGET_L4_BLUE[b]) for b in BLUE}
        nearest, n = crowding(repeated, point)
        color_error = max(abs(mags[b]-anchors[b]) for b in BLUE)
        if color_error > .45 or any(abs(m-23.25) > .43 for m in catalog_scale.values()) or abs(nearest-proximity) > .32 or abs(n-density) > 4:
            continue
        score = sum(((mags[b]-anchors[b])/.28)**2 for b in BLUE)
        score += ((nearest-proximity)/.15)**2 + ((n-density)/2)**2
        ranked.append(dict(id=f'C{index:04d}', en_arcsec=point.tolist(), ab_proxy_mag=mags,
                           ab_proxy_anchored_to_target_l4=catalog_scale,
                           nearest_neighbor_arcsec=nearest, neighbors_within_1p55_arcsec=n,
                           matching_distance=float(score), clean_visits=sum(v.core_is_clean(point) for v in visits)))
    controls = []
    for row in sorted(ranked, key=lambda r: (-r['clean_visits'], r['matching_distance'], r['id'])):
        if all(np.linalg.norm(np.subtract(row['en_arcsec'], other['en_arcsec'])) >= 1.55 for other in controls):
            controls.append(row)
        if len(controls) == 15:
            break
    target = dict(id='LMC1272-field-58', en_arcsec=[0., 0.], ab_proxy_mag={b: float(v) for b, v in anchors.items()},
                  ab_proxy_anchored_to_target_l4=TARGET_L4_BLUE,
                  nearest_neighbor_arcsec=proximity, neighbors_within_1p55_arcsec=density,
                  clean_visits=len(visits))
    return target, controls, len(ranked)


def trainer_positions(visit, objects):
    exposure = visit.exposure
    separation = visit.tree.query(exposure.xy, k=2)[0][:, 1]
    scene_centers = visit.pixel(np.array([o['en_arcsec'] for o in objects]))
    distance = cKDTree(scene_centers).query(exposure.xy)[0]
    distance_from_target = np.linalg.norm(exposure.xy-scene_centers[0], axis=1)
    eligible = np.flatnonzero((separation > 6.5) & (distance > 8.5) & (distance_from_target > 16))
    eligible = eligible[np.argsort(-exposure.brightness[eligible], kind='stable')]
    ids = []
    for index in eligible:
        neighbors = visit.tree.query_ball_point(exposure.xy[index], 10)
        relative = np.sum(exposure.brightness[np.asarray(neighbors, dtype=int)])/exposure.brightness[index]-1
        if relative < .18 and psf_samples(exposure.image, exposure.xy[index]) is not None:
            ids.append(int(index))
        if len(ids) == 64:
            break
    return ids


def train(visit, objects, record):
    exposure = visit.exposure
    image, error, _, bad, _ = exposure.image
    ids = trainer_positions(visit, objects)
    if len(ids) < 6:
        raise ValueError(f'{visit.visit_id} has {len(ids)} eligible PSF trainers; requires six')
    def build(indices, name):
        stars = []
        for xy in exposure.xy[indices]:
            ix, iy = np.rint(xy).astype(int)
            sy, sx = np.s_[iy-7:iy+8, ix-7:ix+8]
            ly, lx = np.mgrid[iy-7:iy+8, ix-7:ix+8]
            annulus = (np.hypot(lx-xy[0], ly-xy[1]) >= 6.) & ~bad[sy, sx]
            data = image[sy, sx]-np.median(image[sy, sx][annulus])
            weights = np.divide(1, error[sy, sx], out=np.zeros((15, 15)), where=~bad[sy, sx])
            stars.append(EPSFStar(data, weights=weights, cutout_center=xy-[ix-7, iy-7], origin=(ix-7, iy-7)))
        try:
            result, _ = EPSFBuilder(oversampling=OVERSAMPLE, maxiters=5, progress_bar=False)(EPSFStars(stars))
            data = np.maximum(result.data, 0.)
            method = 'local_background_epsf_builder'
        except ValueError as exc:
            # Sparse stamps can make iterative recentering unstable. A different empirical
            # estimate uses the same isolated stars and regularizes only the oversampled PSF grid.
            samples = [psf_samples(exposure.image, xy) for xy in exposure.xy[indices]]
            y, x, flux = np.concatenate(samples).T
            edges = np.arange(-34.5, 35.5)/OVERSAMPLE
            grid, _, _, _ = binned_statistic_2d(y, x, flux, statistic='median', bins=(edges, edges))
            supported = np.isfinite(grid)
            smoothed_weight = gaussian_filter(supported.astype(float), 1.45)
            data = gaussian_filter(np.where(supported, grid, 0.), 1.45)/np.maximum(smoothed_weight, 1e-8)
            data = np.maximum(data, 0.)
            method = 'regularized_native_samples_epsf'
            record('empirical_psf_fallback', 'succeeded', visit_id=visit.visit_id, role=name, reason=str(exc))
        if not np.isfinite(data).all() or data.sum() <= 0:
            raise ValueError(f'Invalid target-independent ePSF from {len(indices)} stars')
        return ImagePSF(data*OVERSAMPLE**2/data.sum(), oversampling=OVERSAMPLE), method

    visit.psf, primary_method = build(ids, 'primary')
    visit.alternate, alternate_method = build(ids[::2], 'alternate')
    record('empirical_psf', 'succeeded', visit_id=visit.visit_id, band=visit.band, oversampling=OVERSAMPLE,
           trainers=len(ids), alternate_trainers=len(ids[::2]), trainer_native_xy=exposure.xy[ids].tolist(),
           primary_method=primary_method, alternate_method=alternate_method)
    return len(ids)


def prepare(record):
    visits, inventory = load_visits(record)
    counts = Counter(v.band for v in visits)
    if any(counts[b] < 2 for b in BLUE):
        raise ValueError(f'Two clean native visits per blue band are required, got {dict(counts)}')
    catalog, coverage = candidate_scene(visits)
    target, controls, eligible = select_controls(visits, catalog, coverage)
    record('matched_control_selection', 'succeeded', target=target, eligible=eligible, controls=controls)
    return visits, inventory, catalog[coverage >= 2], [target, *controls], eligible
