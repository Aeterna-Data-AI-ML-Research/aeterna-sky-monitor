"""Native-pixel fixed-period replication with separate frame and neighbor controls."""

from collections import Counter
import csv
from dataclasses import replace
from pathlib import Path

from astropy.coordinates import SkyCoord
import numpy as np

from expanded_sample import write_json
from roman_dense_cutouts import sha
from roman_lmc_17det_report import read_json
from roman_lmc_confirmation import archived
from roman_lmc_discovery_publish import copy_verified
from roman_lmc_source_820 import solve
from roman_lmc_source_820_independent import official_time, sealed_stage
from roman_lmc_source_820_independent_science import (
    calibrated_midpoint, local_catalog, normalize, paired_correlation, sample_stamp, usable_mask,
)
from roman_lmc_source_820_mode_repeat import NEIGHBOR, OUT, PRIOR, SOURCE, WORK, cadence, cadence_pass
from roman_lmc_source_820_modes import Curve, DRAWS, fit_at, fit_primary, project, pvalue, spectrum, wild
from validate_source import csv_output

INJECTED = (.25,.30,.45,.50,.60,.75,1.)


def local_scene(plan):
    timing = read_json(archived(PRIOR/'independent_period_report.json'))
    positions, ids, scene_count, _ = local_catalog(np.asarray(plan['sky_deg']))
    if ids[:scene_count].tolist()!=plan['scene_ids']:
        raise ValueError('Photometry scene differs from the one projected at cadence preflight')
    idx = int(np.flatnonzero(ids==NEIGHBOR)[0])
    sky = SkyCoord(*positions.T,unit='deg')
    refs = np.isin(ids,timing['reference_ids']['WFI01'])
    refs &= sky.separation(sky[idx]).arcsec>1.32  # Twelve nominal WFI pixels.
    selected = refs | (np.arange(len(ids))<scene_count)
    return positions[selected],ids[selected],scene_count,idx


def nuisance(primary, terms):
    if not terms:
        return primary
    matrix = np.column_stack((primary.design,*terms))
    q0,_ = np.linalg.qr(matrix/primary.noise[:,None])
    weighted = primary.curve.flux/primary.noise
    return replace(primary,design=matrix,q0=q0,residual=weighted-q0@(q0.T@weighted))


def evaluate(rng, primary, frequency, terms):
    model = nuisance(primary,terms)
    basis = project(model,[frequency])
    statistic = spectrum(model.residual,basis)[0,0]
    outcomes = spectrum(wild(model,rng,DRAWS),basis)[:,0]
    result = dict(fit_at(model,frequency)[0],p=pvalue(statistic,outcomes),delta_chi2=float(statistic),
                  residual_rms_percent=float(100*np.sqrt(np.mean((model.residual*model.noise)**2))))
    return result,model,basis,outcomes


def injections(rng, model, frequency, basis, outcomes):
    count = 1024
    base = wild(model,rng,count)
    phase = rng.uniform(0,2*np.pi,count)
    implant = np.cos(2*np.pi*frequency*model.t[None,:]+phase[:,None])/model.noise
    threshold = np.quantile(outcomes,.95)
    return [dict(semiamplitude_percent=amp,trials=count,recovered=int(np.count_nonzero(
                 spectrum(base+amp/100*implant,basis)[:,0]>threshold))) for amp in INJECTED]


def phase_at(model, frequency):
    design = np.column_stack((model.design,model.signal(frequency)))
    coeff,residual,operator = solve(design,model.curve.flux,model.noise)
    a,b = coeff[-2:]
    phase = np.arctan2(b,a)/(2*np.pi)
    gradient = np.array([-b,a])/(2*np.pi*max(a*a+b*b,1e-15))
    scale = np.sqrt(max(1.,(residual@residual)/(len(residual)-len(coeff))))
    return float(phase%1.),float(np.linalg.norm(gradient@operator[-2:])*scale)


def previous_phase(rng,primary_period,frequency,origin_mjd):
    path = archived(PRIOR/'independent_light_curves.csv')
    target,neighbor = {},{}
    with path.open() as stream:
        for row in csv.DictReader(stream):
            rate,error = float(row['relative_flux']),float(row['relative_error'])
            if not np.isfinite([rate,error]).all() or error<=0:
                continue
            if row['role']=='target' and np.isfinite(float(row['gain'])):
                target[row['visit']] = (float(row['mid_mjd']),rate,error,float(row['gain']))
            elif int(row['source'])==NEIGHBOR:
                neighbor[row['visit']] = rate
    keys = [visit for visit in target if visit in neighbor]
    mjd,y,e,gain = np.array([target[visit] for visit in keys]).T
    adjacent = np.array([neighbor[visit] for visit in keys])
    curve = Curve(np.array(keys),(mjd-mjd[0])*24.,y-1.,e)
    base = fit_primary(curve,primary_period)
    result,model,*_ = evaluate(rng,base,frequency,(gain-np.median(gain),adjacent-np.median(adjacent)))
    phase,error = phase_at(model,frequency)
    return dict(result,visits=len(keys),phase_cycles=float((phase+(mjd[0]-origin_mjd)*24.*frequency)%1.),
                phase_linearized_error_cycles=error,curve_sha256=sha(path))


def test(curve, gain, neighbor, primary_period, locked_period, raw, radius_name, rng, origin_mjd):
    frequency = 1./locked_period
    primary = fit_primary(curve,primary_period)
    controls = (gain-np.median(gain),neighbor-np.median(neighbor))
    model_names = ('target_only','neighbor_806','frame_gain','frame_gain_and_neighbor_806')
    cases = ((),(controls[1],),(controls[0],),controls)
    fits = {}
    for name,terms in zip(model_names,cases,strict=True):
        fits[name],corrected,basis,outcomes = evaluate(rng,primary,frequency,terms)
    fit = dict(samples=len(curve.time),primary_period_hours=1./primary.primary_frequency,cases=fits)
    if radius_name!='3px':
        return fit
    fit['injections'] = injections(rng,corrected,frequency,basis,outcomes)
    design = np.column_stack((corrected.design,corrected.signal(frequency)))
    coefficients,residual,operator = solve(design,curve.flux,corrected.noise)
    scale = np.sqrt(max(1.,(residual@residual)/(len(residual)-len(coefficients))))
    control_offset = primary.design.shape[1]
    fit['control_coefficients'] = {
        key:dict(coefficient=float(coefficients[control_offset+i]),
                 formal_error=float(np.linalg.norm(operator[control_offset+i])*scale))
        for i,key in enumerate(('frame_gain','neighbor_806'))
    }
    reference = fit_primary(Curve(curve.visits,curve.time,raw[:,0]-1.,raw[:,1]),primary_period)
    fit['raw_with_joint_controls'] = evaluate(rng,reference,frequency,controls)[0]
    fit['frequency_scan'] = shoulder_scan(rng,corrected)
    phase,error = phase_at(corrected,frequency)
    earlier = previous_phase(rng,primary_period,frequency,origin_mjd)
    fit['phase_transfer'] = dict(previous=earlier,new_phase_cycles=phase,new_phase_linearized_error_cycles=error,
                                 wrapped_phase_difference_cycles=float((phase-earlier['phase_cycles']+.5)%1.-.5))
    halves = []
    for subset in np.array_split(np.arange(len(curve.time)),2):
        subcurve = Curve(*(v[subset] for v in (curve.visits,curve.time,curve.flux,curve.error)))
        half = fit_primary(subcurve,primary_period)
        fitted,model,*_ = evaluate(rng,half,frequency,tuple(v[subset] for v in controls))
        phase,phase_error = phase_at(model,frequency)
        phase = (phase+frequency*(subcurve.time[0]-curve.time[0]))%1.
        halves.append(dict(fitted,visits=len(subset),phase_cycles_from_full_start=float(phase),
                           phase_linearized_error_cycles=phase_error))
    fit['halves'] = halves
    fit['residual_correlations_before_controls'] = {
        'frame_gain':paired_correlation(primary.residual*primary.noise,gain),
        'neighbor_806':paired_correlation(primary.residual*primary.noise,neighbor),
    }
    return fit


def shoulder_scan(rng,model):
    frequencies = np.linspace(1/1.31,1/1.19,151)
    basis = project(model,frequencies)
    measured = spectrum(model.residual,basis)[0]
    i = int(np.argmax(measured))
    null = spectrum(wild(model,rng,DRAWS),basis).max(axis=1)
    return dict(best_period_hours=float(1./frequencies[i]),scan_p=pvalue(measured[i],null))


def measure(record):
    plan,plan_hash = sealed_stage('coverage.json','source_820_mode_repeat_coverage')
    receipts,cuts_hash = sealed_stage('cutout_receipts.json','source_820_mode_repeat_cutouts')
    if receipts['coverage_sha256']!=plan_hash:
        raise ValueError('Downloaded cutouts do not bind to this cadence')
    expected = {r['visit']:r['header_sha256'] for r in plan['selected']}
    received = sorted((r for r in receipts['attempts'] if r['status']=='verified'),key=official_time)
    if len(received)!=len({r['visit'] for r in received}) or any(expected[r['visit']]!=r['header_sha256'] for r in received):
        raise ValueError('Downloaded identities differ from planned independent visits')
    sky,ids,science_count,near_idx = local_scene(plan)
    raw,diagnostics,midpoints = [],[],[]
    for folder in ('cutouts','headers'):
        (OUT/folder).mkdir(exist_ok=True)
    for j,row in enumerate(received,start=1):
        source = WORK/'cutouts'/row['product']
        if sha(source)!=row['sha256'] or copy_verified(source,OUT/'cutouts'/source.name)!=row['sha256']:
            raise ValueError('Native stamp failed archive checksum verification')
        data,diag = sample_stamp(source,row,sky,science_count)
        raw.append(data)
        diagnostics.append(diag)
        midpoints.append(float(calibrated_midpoint(row).mjd))
        if j%50==0 or j==len(received):
            record('source_820_mode_repeat_photometry','succeeded',checked=j,total=len(received))
    if not midpoints:
        raise ValueError('No verified cutouts are available')
    hours = (np.asarray(midpoints)-midpoints[0])*24.
    visits = np.array([r['visit'] for r in received])
    detectors = np.array([r['detector'] for r in received])
    period,primary_period = plan['period_hours'],plan['primary_period_hours']
    variants = {}
    rows = []
    rng = np.random.default_rng(820806)
    for aperture,values in zip(('3px','2.5px','3.5px'),np.moveaxis(raw,1,0),strict=True):
        scaled,uncorrected,counts,refs,gain = normalize(values,science_count,detectors)
        good = usable_mask(scaled[:,0]) & usable_mask(scaled[:,near_idx]) & np.isfinite(gain)
        coverage = cadence(hours[good],period)
        variants[aperture] = dict(cadence=coverage,qualified=cadence_pass(coverage),
                                  reference_ids=ids[np.asarray(refs.get('WFI01',[]),dtype=int)].tolist())
        if aperture=='3px':
            for i,row in enumerate(received):
                rows.append(dict(visit=row['visit'],mid_mjd=midpoints[i],elapsed_hours=float(hours[i]),
                                 raw_flux=uncorrected[i,0,0],target_flux=scaled[i,0,0],
                                 target_error=scaled[i,0,1],neighbor_806_flux=scaled[i,near_idx,0],
                                 frame_gain=gain[i],comparison_count=int(counts[i]),usable=bool(good[i]),
                                 registration_stars=diagnostics[i]['registration_stars']))
        if not cadence_pass(coverage):
            continue
        y,e = scaled[good,0].T
        curve = Curve(visits[good],hours[good],y-1.,e)
        variants[aperture].update(test(curve,gain[good],scaled[good,near_idx,0],primary_period,period,
                                       uncorrected[good,0],aperture,rng,float(midpoints[np.flatnonzero(good)[0]])))
        record('source_820_mode_repeat_fixed_test','succeeded',aperture=aperture,visits=int(good.sum()),
               **variants[aperture]['cases']['frame_gain_and_neighbor_806'])
    csv_output(OUT/'light_curve.csv',rows)
    target = OUT/'fixed_period_report.json'
    central = variants['3px']
    repeated = (central['qualified'] and central['cases']['frame_gain_and_neighbor_806']['p']<=.05)
    write_json(target,dict(source=SOURCE,neighbor=NEIGHBOR,period_hours=period,primary_period_hours=primary_period,
                           coverage_sha256=plan_hash,cutout_receipts_sha256=cuts_hash,variants=variants,
                           verified_cutouts=len(received),cutout_outcomes=dict(Counter(r['status'] for r in receipts['attempts'])),
                           decision='locked_signal_passed' if repeated else
                               'locked_signal_unconfirmed' if central['qualified'] else 'insufficient_usable_cadence',
                           followup_scope='Visit-disjoint, interleaved within the same November 30 observing block',
                           code_sha256=sha(Path(__file__))))
    record('source_820_mode_repeat_result','succeeded',sha256=sha(target,retries=5),repeated=bool(repeated))
