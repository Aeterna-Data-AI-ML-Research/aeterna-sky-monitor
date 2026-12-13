"""Conditional flux-only SED with component and cross-band covariance."""
import bisect

import numpy as np
from scipy.linalg import block_diag

from roman_lmc_source_58_shape_fit import BOUNDS, Scene
from roman_lmc_source_58_shape_inputs import DEG_TO_TANGENT, TARGET
from roman_lmc_solar_screen import AB_ZERO_MICROJY, BANDS


def linear_covariances(fit, n):
    design = fit.weighted
    # Exclude inactive neighbor columns only if they carry no valid pixel support.
    isolated = np.column_stack((design[:, :n], design[:, -3:]))
    photon_sky = np.linalg.pinv(isolated.T@isolated, hermitian=True)[:n, :n]
    jointly_fitted = np.linalg.pinv(design.T@design, hermitian=True)[:n, :n]
    return photon_sky, jointly_fitted


def calculate_sed(verdict, scenes, fits, catalog, record):
    model = 'A' if verdict == 'POINT_SOURCE' else 'B'
    fit_scenes = scenes
    scenes = [scene for scene in scenes if scene.visit.band != 'F213']
    fit = fits[model]
    n = 1 if model == 'A' else 2
    geometry = fit.x
    lo, hi = map(np.asarray, BOUNDS[model])
    delta = np.full(len(geometry), .0005)
    upper, lower = np.minimum(hi, geometry+delta), np.maximum(lo, geometry-delta)

    def component_flux(scene, position):
        return scene.profile(model, position, metrics=True).flux*scene.visit.calibration

    psf_shift, data, photon_blocks, joint_blocks, derivatives, calib_fractions = [], [], [], [], [], []
    source_center = np.zeros(2)
    for scene in scenes:
        nominal = scene.profile(model, geometry, metrics=True)
        photon, joint = linear_covariances(nominal, n)
        v = scene.visit
        flux = nominal.flux*v.calibration
        alternate = Scene(v, source_center, catalog, alternate=True)
        psf_shift.extend(component_flux(alternate, geometry)-flux)
        data.extend(flux)
        photon_blocks.append(photon*v.calibration**2)
        joint_blocks.append(joint*v.calibration**2)
        receipt = v.exposure.receipt
        calib_fractions.extend([receipt['conversion_uncertainty']/receipt['conversion_megajanskys']]*n)
        jac = np.empty((n, len(geometry)))
        for i, _ in enumerate(geometry):
            padded = np.zeros(len(geometry))
            padded[i] = 1.
            plus = geometry+padded*(upper[i]-geometry[i])
            minus = geometry+padded*(lower[i]-geometry[i])
            jac[:, i] = (component_flux(scene, plus)-component_flux(scene, minus))/(upper[i]-lower[i])
        derivatives.append(jac)

    bands = sorted({s.visit.band for s in scenes})
    project = np.zeros((n*len(scenes), n*len(bands)))
    for i, scene in enumerate(scenes):
        j = bisect.bisect_left(bands, scene.visit.band)
        project[i*n:(i+1)*n, j*n:(j+1)*n] = np.eye(n)
    photon = block_diag(*photon_blocks)
    joint = block_diag(*joint_blocks)
    information = fit.jac.T@fit.jac
    geom_cov = np.linalg.pinv(information, hermitian=True)*max(
        1., 2*fit.cost/(len(fit.fun)-len(geometry)-sum(s.nuisance.shape[1]+n for s in fit_scenes)))
    jacobian = np.vstack(derivatives)
    calibration = np.asarray(calib_fractions)*np.asarray(data)
    by_band = np.repeat(np.array([[s.visit.band == b for b in bands] for s in scenes]), n, axis=0)
    calibration_design = calibration[:, None]*by_band
    blocks = dict(photon_sky=photon, neighbor_blend=joint-photon+jacobian@geom_cov@jacobian.T,
                  psf_systematic=np.outer(psf_shift, psf_shift), calibration=calibration_design@calibration_design.T)
    precision = np.linalg.pinv(joint, hermitian=True)
    weights = np.linalg.pinv(project.T@precision@project, hermitian=True)@project.T@precision
    combined = weights@data
    propagated = {key: weights@cov@weights.T for key, cov in blocks.items()}
    total = sum(propagated.values())
    rows = []
    for index, flux in enumerate(combined):
        error = float(np.sqrt(max(total[index, index], 0)))
        detected = flux > 3*error
        key = dict(band=bands[index//n], component=index%n+1)
        rows.append(dict(**key, flux_microjy=float(flux), flux_error_microjy=error, detected=bool(detected),
                         ab_mag=float(-2.5*np.log10(flux/AB_ZERO_MICROJY)) if detected else None,
                         ab_error=float(2.5/np.log(10)*error/flux) if detected else None,
                         upper_3sigma_microjy=float(max(0., flux)+3*error) if not detected else None))
    center = geometry[:2]
    if model == 'A':
        offsets = np.array([center])
    else:
        offset = geometry[2]*np.array([np.cos(geometry[3]), np.sin(geometry[3])])/2
        offsets = np.vstack((center-offset, center+offset))
    result = dict(status='computed', reason='The winning point-source model passed the repeatability and matched-control criteria.',
                  measurements=rows, omitted_filters=[b for b in BANDS[:-1] if b not in bands], covariance_unit='microJy^2',
                  component_icrs_deg=(TARGET+offsets/DEG_TO_TANGENT).tolist(),
                  covariance_order=[f'{r["band"]}/component_{r["component"]}' for r in rows],
                  covariance={key: cov.tolist() for key, cov in propagated.items()},
                  total_covariance=total.tolist(),
                  calibration_assumptions='Receipt conversion uncertainty coherent within a band. Inter-band calibration covariance is unavailable.',
                  psf_assumptions='Coherent flux displacement from the alternate ePSF at the same geometry.')
    record('conditional_sed', 'succeeded', filters=bands, components=n)
    return result
