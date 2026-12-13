"""Epoch-projected cos/sin difference imaging on the frozen native inputs."""
from collections import defaultdict
import hashlib
import io
import json
import os
from pathlib import Path

import numpy as np
from photutils.psf import ImagePSF
from scipy.spatial import cKDTree

from roman_dense_cutouts import sha
from roman_lmc_class_a2_pixels import vet_microstamps
from roman_lmc_class_scoring import fit_sines
from roman_lmc_class_v2_pixels import load_patch, supports
from roman_lmc_confirmation import archived, crop_stamp
from roman_lmc_discovery_pixels import load
from roman_lmc_offline_differences import (GRID, aligned_residual, localize, native_inputs,
                                           pixel_audit, pixel_gate, pixel_winner)
from roman_lmc_studentized_holdout import HEADERS, project


def drop_read_cache(path):
    with path.open('rb') as stream:
        os.posix_fadvise(stream.fileno(), 0, 0, os.POSIX_FADV_DONTNEED)


def verified_target_pack(path, receipt, index):
    with path.open('rb') as stream:
        payload = stream.read()
        assert hashlib.sha256(payload).hexdigest() == receipt['sha256'], path
        os.posix_fadvise(stream.fileno(), 0, 0, os.POSIX_FADV_DONTNEED)
    with np.load(io.BytesIO(payload)) as data:
        return tuple(data[k][index].copy() for k in ('data','err','dq','origins'))


def phase_projection(flux, variance, valid, harmonics, epochs):
    """Schur complement of per-epoch weighted intercepts, including masked visits."""
    weight = np.divide(1., variance, out=np.zeros_like(variance), where=valid & (variance > 0))
    kept = weight > 0
    values = np.where(kept, flux, 0).copy()
    wave = np.broadcast_to(harmonics[:, None, :], (*flux.shape, 2)).copy()
    nuisance = np.zeros(flux.shape[1], dtype=int)
    for epoch in np.unique(epochs):
        use = epochs == epoch
        w = weight[use]
        total = w.sum(axis=0)
        good = total > 0
        nuisance += good
        den = np.where(good, total, 1.)
        values[use] -= (w * values[use]).sum(axis=0) / den
        wave[use] -= (w[..., None] * wave[use]).sum(axis=0) / den[:, None]
    gram = np.einsum('np,npi,npj->pij', weight, wave, wave)
    score = np.einsum('np,np,npi->pi', weight, values, wave)
    dof = kept.sum(axis=0) - nuisance - 2
    usable = (dof > 0) & (np.linalg.det(gram) > 1e-12 * np.trace(gram, axis1=1, axis2=2)**2)
    covariance = np.linalg.inv(gram[usable])
    coeff = np.einsum('pij,pj->pi', covariance, score[usable])
    residual = values[:, usable] - np.einsum('npi,pi->np', wave[:, usable], coeff)
    redchi = (weight[:, usable] * residual**2).sum(0) / dof[usable]
    covariance *= np.maximum(1., redchi)[:, None, None]
    return usable, coeff, covariance, dof


def phase_basis(a, alert, gap):
    t, v, flux, arms = a.curve(alert['index'])
    keep = arms >= 0
    ids = a.arrays['visits'][v[keep]]
    t, flux = t[keep] - t[0], flux[keep]
    epochs = np.cumsum(np.r_[False, np.diff(t) > gap])
    phase = 2 * np.pi * t / alert['result']['period_h']
    count = int(epochs.max() + 1)
    for epoch in range(count):
        choose = epochs == epoch
        if count > 1:
            _, cos, sin = fit_sines(t[choose], flux[choose], np.array([1 / alert['result']['period_h']]))
            c, s = cos[0], sin[0]
        else:
            c, s = (alert['result'][k] for k in ('cos_coef', 'sin_coef'))
        if np.hypot(c, s) <= 0:
            raise ValueError(f'Missing phase basis for {alert["star_uid"]} epoch {epoch}')
        phase[choose] -= np.arctan2(s, c)
    return {str(v): (int(e), float(c), float(s))
            for v, e, c, s in zip(ids, epochs, np.cos(phase), np.sin(phase), strict=True)}


def fit_maps(frames, harmonics, epochs, policy):
    y, x = GRID
    data, var, mask = (np.asarray(z) for z in zip(*frames, strict=True))
    good, corr, cov, dof = phase_projection(data[..., 0].reshape(len(data), -1), var.reshape(len(data), -1),
                                              mask.reshape(len(data), -1), harmonics, epochs)
    inside = (x*x + y*y <= 7**2).ravel()
    use = inside[good]
    if use.sum() < 65:
        return None
    weights = np.where(mask, 1 / np.maximum(var, 1e-20), 0)
    denom = weights.sum(axis=0)
    template = np.einsum('nij,nijp->ijp', weights, data[..., 1:]) / np.maximum(denom[..., None], 1e-20)
    dy, dx = np.gradient(template[..., 0])
    spatial = np.dstack((template, dx, dy, np.ones_like(x), x/7, y/7))
    design = spatial.reshape(-1, spatial.shape[-1])[good][use]
    values = corr[use]
    # Jointly retain cos/sin covariance. Keep the original spatial registration guard.
    precision_root = np.linalg.inv(np.linalg.cholesky(cov[use]))
    basis = np.einsum('pij,kl->pikjl', precision_root, np.eye(design.shape[1]))
    matrix = np.einsum('pikjl,pl->pikj', basis, design).reshape(len(values)*2, -1)
    vec = np.einsum('pij,pj->pi', precision_root, values).ravel()
    fit, _, rank, singular = np.linalg.lstsq(matrix, vec, rcond=None)
    if rank < matrix.shape[1] or singular[0] > 1e5 * singular[-1]:
        return None
    chi = float(np.sum((vec - matrix @ fit)**2) / (len(vec) - len(fit)))
    error = np.sqrt(np.diag(np.linalg.inv(matrix.T @ matrix))) * max(
        policy['registration_uncertainty_factor'], np.sqrt(chi))
    return fit.reshape(-1, 2), error.reshape(-1, 2), chi, int(dof[good][use].min())


def phased_localize(stamps, visits, pixels, source, neighbors, psf, phases, policy, indices):
    sources = [source, *neighbors]
    native, masks = [], []
    for i in sorted(indices):
        stamp = stamps.get(i)
        xy = pixels['centers'][i, sources]
        frame = native_inputs(stamp, xy, psf, pixels['factor'][i]) if stamp is not None else None
        epoch, cos, sin = phases[visits[i]]
        masks.append(dict(pixel_audit(stamp, xy, i, int(cos < 0), frame is not None), visit=str(visits[i]),
                          phase_epoch=epoch))
        if frame is not None:
            native.append((frame, epoch, cos, sin))
    base = dict(status='insufficient_usable_stamps', visit_masks=masks, usable_visits=len(native))
    minimum = policy['minimum_visits_per_quadrature']
    if len(native) < 2 * minimum:
        return base
    design = np.vstack([frame[-2] for frame, *_ in native])
    if np.linalg.cond(design) > 1e5:
        return dict(base, status='unresolved', reason='degenerate_static_scene')
    static = np.linalg.lstsq(design, np.concatenate([frame[-1] for frame, *_ in native]), rcond=None)[0]
    usable = [(f, e, c, s) for frame, e, c, s in native if (f := aligned_residual(frame, static)) is not None]
    if len(usable) < 2 * minimum:
        return base
    frames, epochs, c, s = zip(*usable, strict=True)
    harmonic = np.column_stack((c, s))
    epochs = np.array(epochs)
    if min(np.count_nonzero(harmonic[:,0] >= 0), np.count_nonzero(harmonic[:,0] < 0)) < minimum:
        return base
    main = fit_maps(frames, harmonic, epochs, policy)
    if main is None:
        return dict(base, status='unresolved', reason='phased_difference_fit_degenerate')
    halves = [fit_maps(frames[i::2], harmonic[i::2], epochs[i::2], policy) for i in (0, 1)]
    fit, err, chi, dof = main
    score = fit[:len(sources),0]/err[:len(sources),0]
    contrast = fit[:len(sources),0]
    winner = pixel_winner(contrast, score, policy['maximum_rival_fraction'])
    split = [float(r[0][winner,0]/r[1][winner,0]) if r is not None else None for r in halves]
    dxdy = -fit[len(sources):len(sources)+2,0] / contrast[0] if abs(contrast[0]) > 1e-15 else None
    limits = {k:policy[k] for k in ('minimum_target_snr','maximum_rival_fraction','minimum_split_snr','maximum_dipole_px')}
    status,reasons,rivals = pixel_gate(contrast,score,winner,split,np.linalg.norm(dxdy) if dxdy is not None else None,
                                       **limits)
    return dict(base, status=status, failure_reasons=reasons, significant_rivals=[sources[i] for i in rivals],
                best_source=sources[winner], source_ids=sources, significance=score.tolist(),
                signed_target_dipole_px=dxdy.tolist() if dxdy is not None else None,
                temporal_split_significance=split, epoch_usable_visits=np.bincount(epochs).tolist(),
                cos_flux=contrast.tolist(), sin_flux=fit[:len(sources),1].tolist(),
                cos_flux_error=err[:len(sources),0].tolist(), sin_flux_error=err[:len(sources),1].tolist(),
                reduced_chi2=chi, min_residual_dof=dof, usable_visits=len(usable))


def vet(a, records, config, training, out, log):
    options = config['pixel_vet_policy']
    candidates = [dict(index=r['index'], star_uid=r['star_uid'], kind=k, result=r[k],
                       disposition='no_comparable_native_coverage') for r in records for k in ('periodic','dip')
                  if (r.get(k) or {}).get('passed')]
    maps = {r['star_uid']:phase_basis(a, r, config['split_policy']['multi_epoch_gap_h'])
            for r in candidates if r['kind'] == 'periodic'}

    def selections(archive, alert, available):
        if alert['kind'] == 'dip':
            return supports(archive, alert, available)
        phase = maps[alert['star_uid']]
        groups = [[v for v, (_,c,_) in phase.items() if v in available and (c >= 0) == sign]
                  for sign in (True,False)]
        return (*groups, 1)

    def measure(alert, source, visits, high, low, direction, stamps, pixels, neighbors, models, origin):
        index = {visit:i for i,visit in enumerate(visits)}
        alert.update(disposition='tested', source=source, pixel_origin=origin,
                     visit_ids=sorted(set(high + low)))
        for name, model in zip(('fitted','truth'), models, strict=True):
            if alert['kind'] == 'periodic':
                result = phased_localize(stamps, visits, pixels, source, neighbors, model,
                                         maps[alert['star_uid']], options, [index[v] for v in high + low])
            else:
                result, _ = localize(stamps, [index[v] for v in high], [index[v] for v in low],
                                     direction, pixels, source, neighbors, model, audit_pixels=True)
            alert[name] = result
        alert['two_psf_passed'] = all(alert[k]['status']=='target_supported' for k in ('fitted','truth'))

    def micro(alert, source, visits, high, low, direction, stamps, centers, models, destination, origin):
        relative = np.asarray([centers[i] - stamps[i][3] for i in stamps])
        neighbors = [n for n in range(1,relative.shape[1]) if np.all(np.isfinite(relative[:,n]))
                     and np.all(np.linalg.norm(relative[:,n]-relative[:,0],axis=1)<=13.)]
        measure(alert, 0, visits, high, low, direction, stamps, dict(centers=centers, factor=np.ones(len(visits))),
                neighbors, models, origin)
        alert['source'] = source

    aliases = defaultdict(list)
    for row in a.maps:
        aliases[row['star_uid']].append((row['field'], int(row['source'])))
    from roman_lmc_class_ingest import PATCH
    # Patch checkpoints are the frozen coordinate, flux scale, and independent PSF inputs.
    fields = {p:load_patch(p, log) for p in PATCH}
    with np.load(archived(training / 'wfi01-cadence_psf_support.npz')) as data:
        for name in ('fitted','truth'):
            fields['wfi01-cadence'][0][name] = data[name]
    dedicated_root = Path('/original')
    dedicated = json.loads(archived(dedicated_root/'holdout_freeze.json').read_text())
    receipts = json.loads(archived(dedicated_root/'holdout_acquisition.json').read_text())['results']
    dedicated_visits = {r['visit']:(r,p) for r,p in zip(dedicated['visits'],receipts,strict=True)}
    dedicated_sources = {int(r['source']):(i,r) for i,r in enumerate(dedicated['stars'])}
    for alert in candidates:
        options_for_star = []
        for patch, source in aliases[alert['star_uid']]:
            if patch in fields:
                high, low, direction = selections(a, alert, set(fields[patch][0]['visit']))
                if min(len(high),len(low)) >= options['minimum_visits_per_quadrature']:
                    options_for_star.append((-(len(high)+len(low)), patch, source, high, low, direction))
        if not options_for_star:
            continue
        _, patch, source, high, low, direction = min(options_for_star)
        v, rows, paths, model_type = fields[patch]
        neighbors = sorted((j for j in cKDTree(v['xy']).query_ball_point(v['xy'][source],9)
                            if j != source and v['brightness'][j] > .015 * v['brightness'][source]),
                           key=lambda j:-v['brightness'][j])[:5]
        models = [ImagePSF(v[k],oversampling=4) for k in ('fitted','truth')]
        bright_sources = [s for field,s in aliases[alert['star_uid']] if field == 'WFI09' and s in dedicated_sources]
        if alert['kind'] == 'periodic' and bright_sources and patch.startswith('wfi09'):
            assert len(bright_sources) == 1
            target = bright_sources[0]
            ti, target_info = dedicated_sources[target]
            sky = v['sky'][:,[source,*neighbors]].T.copy()
            original_target = sky[0].copy()
            sky[0] = target_info['sky_deg'][0]
            patch_rows = {r['visit']:i for i,r in enumerate(rows)}
            high,low,direction = selections(a,alert,patch_rows.keys() | dedicated_visits.keys())
            visits = sorted(high+low)
            stamp, centers, factor = {}, [], []
            for j, visit in enumerate(visits):
                if visit in patch_rows:
                    i = patch_rows[visit]
                    assert sha(paths[i]) == rows[i]['cutout_sha256'], paths[i]
                    image,wcs,origin = load(paths[i], rows[i], model_type)
                    correction = v['centers'][i,source] - np.array(wcs.invert(*original_target, with_bounding_box=False))
                    position = np.asarray(wcs.invert(*sky.T,with_bounding_box=False)).T + correction
                    xy = position[0]-origin
                    if np.isfinite(xy).all() and (s := crop_stamp(image, xy)) is not None:
                        stamp[j] = (*s[:3], s[3]+origin)
                    centers.append(position)
                    factor.append(v['factor'][i])
                    drop_read_cache(paths[i])
                else:
                    row, receipt = dedicated_visits[visit]
                    path = Path('/native')/f'{visit}.npz'
                    assert receipt['visit'] == visit, path
                    stamp[j] = verified_target_pack(path,receipt,ti)
                    centers.append(project(HEADERS/f'{visit}.asdf',row,sky))
                    factor.append(1.)
            measure(alert,0,visits,high,low,direction,stamp,
                    dict(centers=np.asarray(centers),factor=np.asarray(factor)),
                    list(range(1,len(sky))),models,f'{patch} and verified WFI09 bright-cohort packs')
            alert.update(source=target,patch=patch,
                         stamp_stream_counts=dict(patch=sum(v in patch_rows for v in visits),
                                                  bright_cohort=sum(v not in patch_rows for v in visits)))
            continue
        stamp = {}
        visited = set(high + low)
        for i, r in enumerate(rows):
            if r['visit'] in visited:
                assert sha(paths[i]) == r['cutout_sha256'], paths[i]
                image, _, origin = load(paths[i], r, model_type)
                xy = v['centers'][i,source] - origin
                if np.isfinite(xy).all() and (s := crop_stamp(image, xy)) is not None:
                    stamp[i] = (*s[:3], s[3] + origin)
                drop_read_cache(paths[i])
        measure(alert, source, v['visit'], high, low, direction, stamp, v, neighbors, models, patch)
        alert['patch'] = patch
    vet_microstamps(a, candidates, fields, selections, out, log, compare_measure=micro, phased=True)
    for r in candidates:
        r['aliases'] = aliases[r['star_uid']]
    return candidates
