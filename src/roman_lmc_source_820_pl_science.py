"""Band-integrated extinction and period–luminosity comparison for source 820."""

import csv
from pathlib import Path

from astropy.io import fits
import numpy as np
from scipy.special import log_ndtr, softmax

from expanded_sample import write_json
from roman_dense_cutouts import sha
from roman_lmc_repeat_catalogs import separation
from roman_lmc_source_820_catalogs import evidence
from roman_lmc_source_820_independent import sealed_stage
from roman_lmc_source_820_pl import CALIBRATION, OUT, ROMAN, SPECTRA, parse_profile
from validate_source import csv_output

# Soszyński et al. (2023), Table 2. Values are slope, intercept and their quoted errors.
RIDGE = {
    'fundamental':{'I0':(-3.203,16.778,.024,.025),'V0':(-3.048,17.341,.025,.027),
                   'W_I':(-3.449,15.986,.026,.028)},
    'first_overtone':{'I0':(-3.353,16.290,.027,.026),'V0':(-3.154,16.822,.028,.029),
                      'W_I':(-3.522,15.501,.029,.030)},
}
WAVELENGTH = np.arange(4000.,26_001.,10.)
AV_GRID = np.arange(0.,1.61,.02)
RV_GRID = (2.5,3.1,3.7)
SIZE = 20_000
AB_JY = 3631.
LOG_MAG = 2.5/np.log(10.)


def reading(asset):
    path = CALIBRATION/asset['path']
    if sha(path) != asset['sha256']:
        raise ValueError(f'Calibration asset changed: {path.name}')
    return path


def map_cells(asset,source):
    lines = [line for line in reading(asset).read_text().splitlines() if line and not line.startswith('#')]
    rows = []
    for row in csv.DictReader(lines,delimiter='\t'):
        row = {key:value.strip() for key,value in row.items() if isinstance(value,str)}
        try:
            dist = separation(source,row['_RAJ2000'],row['_DEJ2000'])
        except (KeyError,ValueError):
            continue
        rows.append(dict(fields=row,offset_arcsec=dist))
    if not rows:
        raise ValueError('No reddening map cells with valid coordinates')
    rows.sort(key=lambda row:row['offset_arcsec'])
    if rows[0]['offset_arcsec']>100:
        raise ValueError('Target is too far from a valid reddening map cell')
    return rows


def map_prior(rows):
    lookup = rows[0]['fields']
    key = next((key for key in ('E(V-I)','EVI','E(V-I)RC','E_V-I_') if key in lookup),None)
    if key is None:
        raise ValueError(f'Cannot identify published reddening column from {list(lookup)}')
    center = float(lookup[key])
    local = [row for row in rows if row['offset_arcsec']<=180 and row['fields'].get(key)]
    differences = np.array([float(row['fields'][key]) for row in local])-center
    sigma_local = float(np.sqrt(np.mean(differences**2)))
    map_errors = [float(lookup[key]) for key in ('e_E(V-I)','E_E(V-I)')]
    sigma_map = float(np.sqrt(np.mean(np.square(map_errors))))
    return dict(E_V_minus_I=center, sigma=float(np.hypot(sigma_map,max(.035,sigma_local))),
                reported_34pct_scatter_mag=map_errors, neighbor_cell_rms=sigma_local,
                closest=rows[0],local_cell_count=len(local),value_column=key)


def passband(name,asset):
    wave,trans,metadata = parse_profile(reading(asset).read_bytes())
    detector = metadata['detector_type']
    if detector not in (0,1) or wave[0]<WAVELENGTH[0] or wave[-1]>WAVELENGTH[-1]:
        raise ValueError(f'Unexpected passband support or detector convention for {name}')
    power = 1 if detector==1 else 2
    weights = np.interp(WAVELENGTH,wave,trans,left=0.,right=0.)/WAVELENGTH**power
    return weights/weights.sum(),metadata


def templates(assets):
    temperature = np.arange(5_000.,18_001.,100.)
    waves = WAVELENGTH/1e4
    planck = waves**-3/np.expm1(14387.76877/(temperature[:,None]*waves))
    power = (waves/1.06)**np.arange(-4.,4.01,.05)[:,None]
    empirical,labels = [],[]
    for label in SPECTRA:
        if assets[label]['status']!='verified':
            continue
        with fits.open(reading(assets[label]),memmap=False) as model:
            wave,flam = (np.array(model[1].data[k],dtype=float) for k in ('WAVELENGTH','FLUX'))
        valid = np.isfinite(wave)&np.isfinite(flam)&(flam>0.)
        if not np.all(np.diff(wave[valid])>0) or wave[valid].min()>WAVELENGTH[0] or wave[valid].max()<WAVELENGTH[-1]:
            raise ValueError(f'CALSPEC {label} does not cover the integration support')
        empirical.append(np.interp(WAVELENGTH,wave[valid],flam[valid])*waves**2)
        labels.append(label)
    shapes = np.vstack((planck,power,np.asarray(empirical).reshape(-1,len(waves))))
    kind = np.repeat(['blackbody','power_law','calspec'],[len(planck),len(power),len(empirical)])
    return shapes,kind,dict(temperatures_kelvin=temperature.tolist(),calspec=labels)


def ccm(rv):
    # CCM89 optical and near-infrared branches. A_ref is the law's V-scale
    # normalization and the broad-band color excess is evaluated separately.
    x = 1e4/WAVELENGTH
    near_ir = (0.574-0.527/rv)*x**1.61
    y = x-1.82
    a = np.polynomial.polynomial.polyval(y,[1.,.17699,-.50447,-.02427,.72085,.01979,-.77530,.32999])
    b = np.polynomial.polynomial.polyval(y,[0.,1.41338,2.28305,1.07233,-5.38434,-.62251,5.30260,-2.09002])
    return np.where(x<1.1,near_ir,a+b/rv)


def forward(shapes, weights, main_v, main_i):
    native = shapes@weights.T
    shapes = shapes/native[:,1,None]
    native = native/native[:,1,None]
    attenuated = np.empty((len(RV_GRID),len(AV_GRID),len(shapes),len(weights)))
    for ir,rv in enumerate(RV_GRID):
        law = ccm(rv)
        for ia,av in enumerate(AV_GRID):
            attenuated[ir,ia] = shapes@(weights*10**(-.4*av*law)).T
    evi = -LOG_MAG*np.log((attenuated[...,main_v]/attenuated[...,main_i])/
                          (native[:,main_v]/native[:,main_i]))
    gradient = np.gradient(evi,AV_GRID,axis=1)
    if np.min(gradient)<=0 or np.max(np.abs(evi[:,0]))>1e-10:
        raise ValueError('Nonphysical synthetic color excess grid')
    return native,attenuated,evi,gradient


def measure_flux(colors, *, alternative=False):
    measured = [colors['bands'][band] for band in ROMAN]
    if any(row['status']!='measured' for row in measured):
        raise ValueError('Expected four qualified Roman flux measurements')
    flux = np.array([row['flux_microjy'] for row in measured])
    formal = np.array([row['error_microjy'] for row in measured])
    if alternative:
        fallback = next(row['growth_result'] for row in colors['measurements']
                        if row['filter']=='F158' and row['growth_result'].get('status')=='measured')
        flux[2],formal[2] = fallback['flux_microjy'],fallback['error_microjy']
    errors = np.hypot(formal,flux*colors['phase_scale_per_band_mag']/LOG_MAG)
    return flux,errors


def summarize(values):
    lo,med,hi = np.quantile(values,[.16,.5,.84])
    return dict(median=float(med),p16=float(lo),p84=float(hi),std=float(np.std(values)))


def sample(rng, model_grid, native, evi, gradient, which, photometry, use, reddening, zp, names):
    flux,sigma = (arr[list(use)] for arr in photometry)
    grid = model_grid[:,:,which,:]
    included = grid[...,list(use)]
    normalized = included/sigma
    denominator = np.sum(normalized**2,axis=-1)
    center = np.sum(normalized*(flux/sigma),axis=-1)/denominator
    spread = 1./np.sqrt(denominator)
    chi2 = np.sum((normalized*center[...,None]-flux/sigma)**2,axis=-1)
    color_excess = evi[:,:,which]
    # The reddening prior is in E(V-I), so the Jacobian accounts for the
    # conversion from the uniform A_ref quadrature grid to color excess.
    log_prior = np.log(gradient[:,:,which])
    if reddening is not None:
        mu,sd = reddening
        log_prior = log_prior-.5*((color_excess-mu)/sd)**2
    log_weights = -.5*chi2 + np.log(spread)+log_ndtr(center/spread)+log_prior
    draw = np.unravel_index(rng.choice(center.size,SIZE,p=softmax(log_weights.ravel())),center.shape)
    # Positive normalization is practically guaranteed by the Roman detections.
    scale = rng.normal(center[draw],spread[draw])
    if np.any(scale<=0):
        raise ValueError('Sampled nonpositive source flux normalization')
    raw = grid[draw]*scale[:,None]
    corrected = native[which][draw[-1]]*scale[:,None]
    raw_mag = -LOG_MAG*np.log(raw/(1e6*zp))
    corrected_mag = -LOG_MAG*np.log(corrected/(1e6*zp))
    magnitudes = {}
    summary = dict(fit_min_chi2=float(np.min(chi2)),av=summarize(AV_GRID[draw[1]]),
                   evi=summarize(color_excess[draw]),selected_spectra=len(which))
    for prefix in ('','OGLE_'):
        if prefix+'V' not in names:
            continue
        v,i = (names.index(prefix+k) for k in ('V','I'))
        # A small color-transformation allowance covers remaining mismatch
        # between the tabulated responses and the standardized OGLE system.
        correction = rng.normal(0.,.05,size=(2,SIZE))
        v0,i0 = corrected_mag[:,[v,i]].T+correction
        vi,ii = raw_mag[:,[v,i]].T+correction
        derived = {'V0':v0,'I0':i0,'W_I':ii-1.55*(vi-ii)}
        key = 'bessell' if not prefix else 'ogle_instrument'
        magnitudes[key] = derived
        summary[key] = {k:summarize(vals) for k,vals in derived.items()}
        summary[key].update(A_V=summarize(vi-v0),A_I=summarize(ii-i0),
                            residual_wesenheit_extinction=summarize(derived['W_I']-(i0-1.55*(v0-i0))))
    return magnitudes,summary


def compare(magnitudes, period_hours, rayleigh_half_width, rng):
    rows = []
    info = {}
    period = 1./(1./period_hours + rng.uniform(-rayleigh_half_width,rayleigh_half_width,SIZE))
    logp = np.log10(period/24.)
    for filter_family,observed in magnitudes.items():
        info[filter_family] = {}
        for mode,relations in RIDGE.items():
            info[filter_family][mode] = {}
            for band,(slope,intercept,slope_error,intercept_error) in relations.items():
                expected = slope*np.log10(period_hours/24)+intercept
                uncertainty = rng.normal(0.,.20,SIZE)+rng.normal(0.,intercept_error,SIZE)
                prediction = (slope+rng.normal(0.,slope_error,SIZE))*logp + intercept+uncertainty
                offset = observed[band]-expected
                predictive = observed[band]-prediction
                stat = summarize(offset)
                delta = float(np.mean(predictive))
                sigma = float(np.std(predictive))
                result = dict(expected_mag=float(expected),residual_mag=stat,predictive_sigma_mag=sigma,
                              predictive_z=delta/sigma,
                              within_2sigma=bool(abs(delta/sigma)<=2.))
                info[filter_family][mode][band] = result
                rows.append(dict(filter_family=filter_family,mode=mode,diagnostic=band,expected=float(expected),
                                 residual_median=stat['median'],residual_p16=stat['p16'],residual_p84=stat['p84'],
                                 predictive_sigma=sigma,predictive_z=result['predictive_z']))
    return info,rows


def assess(record):
    source,timing,colors,hashes = evidence()
    receipts,digest = sealed_stage('calibration_receipts.json','source_820_pl_calibration_sealed')
    if receipts['source']!=source or receipts['evidence']!=hashes:
        raise ValueError('Reference receipts do not match the independently confirmed Roman source')
    assets = receipts['assets']
    rows = map_cells(assets['reddening'],source)
    reddening = map_prior(rows)
    record('source_820_pl_local_reddening','succeeded',**reddening)
    names = [*ROMAN,'V','I']
    if all(assets[k]['status']=='verified' for k in ('OGLE_V','OGLE_I')):
        names.extend(('OGLE_V','OGLE_I'))
    profiles = [passband(k,assets[k]) for k in names]
    weights = np.array([r[0] for r in profiles])
    response_info = dict(zip(names,(r[1] for r in profiles),strict=True))
    zp = np.array([AB_JY if name in ROMAN else response_info[name]['zero_point_jy'] for name in names])
    shapes,kind,library = templates(assets)
    native,grid,evi,gradient = forward(shapes,weights,names.index('V'),names.index('I'))
    adopted = (reddening['E_V_minus_I'],reddening['sigma'])
    observed = measure_flux(colors)
    observed_alt = measure_flux(colors,alternative=True)
    tests = [
        ('blackbody_all_bands','blackbody',tuple(range(4)),observed,adopted),
        ('calspec_all_bands','calspec',tuple(range(4)),observed,adopted),
        ('optical_interpolation','power_law',(0,1),observed,adopted),
        ('calspec_optical_anchor','calspec',(0,1),observed,adopted),
        ('blackbody_alt_f158','blackbody',tuple(range(4)),observed_alt,adopted),
        ('blackbody_wide_reddening','blackbody',tuple(range(4)),observed,(adopted[0],.15)),
    ]
    fit = timing['primary']['fixed_period']
    locked = fit['period_hours']
    half_width = .5/fit['span_hours']
    rng = np.random.default_rng(820)
    results,table = {},[]
    for label,model,use,phot,prior in tests:
        which = np.flatnonzero(kind==model)
        if len(which)==0:
            continue
        mags,model_report = sample(rng,grid,native,evi,gradient,which,phot,use,prior,zp,names)
        agreement,out = compare(mags,locked,half_width,rng)
        results[label] = dict(roman_bands=[ROMAN[i] for i in use], reddening_prior=prior,
                              synthetic_photometry=model_report,comparison=agreement)
        table.extend(dict(test=label,**row) for row in out)
        record('source_820_pl_model_comparison','succeeded',model=label,**model_report)
    csv_output(OUT/'period_luminosity_comparison.csv',table)
    target = OUT/'period_luminosity_report.json'
    write_json(target,dict(source=source,evidence=hashes,calibration_sha256=digest,
                           period_hours=locked,period_days=locked/24.,period_scan_hours=fit['lobe_best_period_hours'],
                           conservative_frequency_half_width_per_hour=half_width,reference_dispersion_mag=.20,
                           published_relations=RIDGE,reddening=reddening,filter_profiles=response_info,
                           spectrum_library=library,rv_grid=RV_GRID,tests=results,
                           model_code_sha256=sha(Path(__file__))))
    record('source_820_pl_assessment','succeeded',sha256=sha(target,retries=5),scenarios=len(results))
