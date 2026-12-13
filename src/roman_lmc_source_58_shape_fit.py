"""Profile the same native-pixel nuisance scene under three target shapes."""
from collections import defaultdict
from dataclasses import dataclass

import numpy as np
from photutils.psf import ImagePSF
from scipy.ndimage import gaussian_filter
from scipy.optimize import least_squares, nnls

from roman_lmc_source_58_shape_inputs import BLUE, LOCAL_RADIUS, OVERSAMPLE


MODELS = ('A', 'B', 'C')
BOUNDS = dict(A=([-0.17, -0.17], [.17, .17]),
              B=([-.17, -.17, .035, -2*np.pi], [.17, .17, .40, 4*np.pi]),
              C=([-.17, -.17, 0.], [.17, .17, 20.25]))
FWHM_UNIT_ARCSEC = .10


@dataclass
class Fit:
    residual: np.ndarray
    model: np.ndarray
    flux: np.ndarray
    design: np.ndarray
    weighted: np.ndarray
    nuisance_count: int


class Scene:
    def __init__(self, visit, center, catalog, *, alternate=False):
        self.visit = visit
        self.psf = visit.alternate if alternate else visit.psf
        xy = visit.pixel(center)
        self.center = xy
        self.jacobian = ((visit.pixel(center + np.eye(2)*.01)-xy)/.01).T
        self.scale = np.sqrt(abs(np.linalg.det(self.jacobian)))
        ix, iy = np.rint(xy).astype(int)
        radius = LOCAL_RADIUS
        self.y, self.x = np.mgrid[iy-radius:iy+radius+1, ix-radius:ix+radius+1]
        data, err, _, bad, _ = visit.exposure.image
        self.mask = bad[self.y, self.x]
        self.data = data[self.y, self.x]
        self.valid = ~self.mask
        self.values = self.data[self.valid]
        self.err = err[self.y, self.x][self.valid]
        self.weighted_values = self.values/self.err
        self.pixels = self.x[self.valid], self.y[self.valid]
        dx, dy = ((coord[crop]-pos)/radius for coord, crop, pos in
                  [(self.x, self.valid, xy[0]), (self.y, self.valid, xy[1])])
        self.core = np.hypot(dx, dy) <= 5/radius
        self.plane = np.column_stack((np.ones_like(dx), dx, dy))
        offset = np.linalg.norm(catalog-center, axis=1)
        positions = visit.pixel(catalog[(offset > .46) & (offset < 1.70)])
        self.neighbors = np.column_stack([self.evaluate(self.psf, p) for p in positions]) if len(positions) else np.empty((len(dx), 0))
        self.nuisance = np.column_stack((self.neighbors, self.plane))
        self.sky_qr = np.linalg.qr(self.plane/self.err[:, None], mode='reduced')
        q, _ = self.sky_qr
        self.projected_values = self.weighted_values-q@(q.T@self.weighted_values)
        self.projected_neighbors = self.remove_plane(self.neighbors/self.err[:, None])

    def evaluate(self, psf, center):
        return np.maximum(0., psf.evaluate(*self.pixels, 1., *center))

    def remove_plane(self, matrix):
        q, _ = self.sky_qr
        return matrix-q@(q.T@matrix)

    def target_design(self, model, geometry):
        xy = self.center + self.jacobian@geometry[:2]
        if model == 'B':
            sep, angle = geometry[2:]
            offset = self.jacobian@(sep*np.array([np.cos(angle), np.sin(angle)])/2)
            return np.column_stack((self.evaluate(self.psf, xy-offset), self.evaluate(self.psf, xy+offset)))
        psf = self.psf
        if model == 'C' and geometry[2] > 0:
            sigma = np.sqrt(geometry[2])*FWHM_UNIT_ARCSEC*self.scale*OVERSAMPLE/2.354820045
            data = gaussian_filter(psf.data, sigma, mode='constant', truncate=4.)
            psf = ImagePSF(data*OVERSAMPLE**2/data.sum(), oversampling=OVERSAMPLE)
        return self.evaluate(psf, xy)[:, None]

    def profile(self, model, geometry, *, metrics=False):
        target = self.target_design(model, geometry)
        design = np.column_stack((self.remove_plane(target/self.err[:, None]), self.projected_neighbors))
        # The three sky coefficients are unconstrained. All source amplitudes are nonnegative.
        amplitudes, _ = nnls(design, self.projected_values, maxiter=10*design.shape[1])
        sources = np.column_stack((target, self.neighbors))
        r = self.weighted_values-(sources@amplitudes)/self.err
        q, upper = self.sky_qr
        if not metrics:
            return r-q@(q.T@r)
        sky = np.linalg.solve(upper, q.T@r)
        full_design = np.column_stack((sources, self.plane))
        predicted = full_design@np.r_[amplitudes, sky]
        return Fit(self.values-predicted, predicted, amplitudes[:target.shape[1]],
                   full_design, full_design/self.err[:, None], self.nuisance.shape[1])


def geometry_fit(model, scenes, base=None):
    def residual(geometry):
        return np.concatenate([scene.profile(model, geometry) for scene in scenes])

    if model == 'A':
        starts = [np.zeros(2)]
    elif model == 'B':
        starts = [np.r_[base, .17, angle] for angle in (0., np.pi/4, np.pi/2, 3*np.pi/4)]
    else:
        # A nonzero start lets the truncated discrete kernel respond to finite differences.
        starts = [np.r_[base, size] for size in (1., 5.)]
    fits = [least_squares(residual, initial, bounds=BOUNDS[model], diff_step=.001,
                          xtol=1e-5, ftol=1e-6, gtol=1e-5, max_nfev=70) for initial in starts]
    return min(fits, key=lambda result: result.cost)


def summary(model, scenes, result):
    geometry = result.x
    fits = [scene.profile(model, geometry, metrics=True) for scene in scenes]
    chi = sum(float(np.sum((f.residual/s.err)**2)) for s, f in zip(scenes, fits, strict=True))
    n = sum(len(s.values) for s in scenes)
    k = len(geometry)+sum(f.design.shape[1] for f in fits)
    information = result.jac.T@result.jac
    covariance = None
    if np.linalg.matrix_rank(information) == len(geometry):
        covariance = np.linalg.inv(information) * max(1., chi/(n-k))
    sigma = np.sqrt(np.maximum(np.diag(covariance), 0.)) if covariance is not None else None
    details = dict(chi2=chi, reduced_chi2=chi/(n-k), bic=chi+k*np.log(n), n_pixels=n, parameters=k,
                   center_en_arcsec=geometry[:2].tolist(), converged=bool(result.success),
                   at_geometry_bound=bool(np.any(result.active_mask)),
                   geometry_covariance=covariance.tolist() if covariance is not None else None)
    if model == 'B':
        sep, angle = geometry[2:]
        details.update(separation_arcsec=float(sep), separation_error_arcsec=float(sigma[2]) if sigma is not None else None,
                       position_angle_east_of_north_deg=float((90-np.rad2deg(angle)) % 180),
                       position_angle_error_deg=float(np.rad2deg(sigma[3])) if sigma is not None else None,
                       component_flux_ratios=[float(min(f.flux)/max(f.flux)) if max(f.flux)>0 else 0. for f in fits])
    elif model == 'C':
        size = np.sqrt(geometry[2])*FWHM_UNIT_ARCSEC
        details.update(intrinsic_fwhm_arcsec=float(size), intrinsic_re_arcsec=float(size/2),
                       intrinsic_fwhm_error_arcsec=float(FWHM_UNIT_ARCSEC**2*sigma[2]/(2*size))
                       if sigma is not None and size > .015 else None)
    return details


def held_out_score(scene, model, geometry):
    fit = scene.profile(model, geometry, metrics=True)
    r = fit.residual/scene.err
    # The target-core score is recorded separately from the complete fixed nuisance stamp.
    core = scene.core
    return dict(chi2=float(r@r), sse=float(fit.residual@fit.residual), n_pixels=len(r),
                core_chi2=float(r[core]@r[core]), core_sse=float(fit.residual[core]@fit.residual[core]),
                n_core_pixels=int(core.sum()), linear_parameters=fit.design.shape[1])


def aggregate(scores):
    totals = {k: sum(r[k] for r in scores) for k in ('chi2', 'sse', 'n_pixels', 'core_chi2', 'core_sse', 'n_core_pixels', 'linear_parameters')}
    totals['rms_native'] = float(np.sqrt(totals['sse']/totals['n_pixels']))
    totals['core_rms_native'] = float(np.sqrt(totals['core_sse']/totals['n_core_pixels']))
    return totals


def evaluate_object(visits, obj, catalog, record, *, alternate=False):
    center = np.array(obj['en_arcsec'])
    scenes = [Scene(v, center, catalog, alternate=alternate) for v in visits if v.core_is_clean(center)]
    groups = defaultdict(list)
    for scene in scenes:
        groups[scene.visit.band].append(scene)
    if any(len(groups[band]) < 2 for band in BLUE):
        raise ValueError(f'{obj["id"]} has fewer than two usable visits in F062 or F087')
    cached = {}

    def fit(scenes):
        key = tuple(s.visit.visit_id for s in scenes)
        if key not in cached:
            a = geometry_fit('A', scenes)
            cached[key] = dict(A=a, **{m: geometry_fit(m, scenes, a.x) for m in ('B', 'C')})
        return cached[key]

    def in_sample(scenes):
        results = {m: summary(m, scenes, fit(scenes)[m]) for m in MODELS}
        for row in results.values():
            row['delta_bic_vs_A'] = row['bic']-results['A']['bic']
        return results

    def predict(training, held):
        fits = fit(training)
        scores = {m: held_out_score(held, m, fits[m].x) for m in MODELS}
        return dict(held_visit=held.visit.visit_id, held_filter=held.visit.band,
                    training_visits=[s.visit.visit_id for s in training],
                    training_filters=sorted({s.visit.band for s in training}),
                    training_geometry={m: fits[m].x.tolist() for m in MODELS},
                    training_converged={m: bool(fits[m].success) for m in MODELS}, scores=scores)

    def comparison(folds):
        if not folds:
            return dict(n_folds=0, metrics=None, folds=[])
        result = {m: aggregate([r['scores'][m] for r in folds]) for m in MODELS}
        for row in result.values():
            row['delta_chi2_vs_A'] = row['chi2']-result['A']['chi2']
            row['delta_core_chi2_vs_A'] = row['core_chi2']-result['A']['core_chi2']
        return dict(n_folds=len(folds), metrics=result, folds=folds)

    all_folds = []
    bands = {}
    for band, group in groups.items():
        folds = [predict([s for s in group if s is not held], held) for held in group] if len(group)>1 else []
        all_folds.extend(folds)
        bands[band] = dict(in_sample=in_sample(group), loeo=comparison(folds))
    directions = {}
    for source, destination in (BLUE, BLUE[::-1]):
        directions[f'{source}_to_{destination}'] = comparison(
            [predict(groups[source], held) for held in groups[destination]])
    result = dict(**obj, bands=bands, combined=dict(in_sample=in_sample(scenes), loeo=comparison(all_folds)),
                  cross_band=directions, blue_loeo=comparison([r for r in all_folds if r['held_filter'] in BLUE]))
    record('three_way_scene_fit', 'succeeded', object_id=obj['id'], alternate_psf=alternate, visits=len(scenes),
           same_filter_folds=len(all_folds), blue_folds=result['blue_loeo']['n_folds'])
    return result, scenes, fit(scenes)
