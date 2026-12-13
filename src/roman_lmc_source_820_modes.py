"""Prewhiten the light curves of Roman source 820 and test for a second mode."""

import argparse
from collections import defaultdict
import csv
from dataclasses import dataclass, replace
from pathlib import Path

import numpy as np
from scipy.optimize import minimize_scalar

from expanded_sample import write_json
from progress import progress_run
from real_photometry import resource_log
from roman_dense_cutouts import sha
from roman_lmc_17det_report import read_json
from roman_lmc_confirmation import archived
from roman_lmc_night_errors import scaled_mad
from roman_lmc_source_820 import columns, solve
from roman_lmc_source_820_q import seal_results
from validate_source import csv_output

OUT, STELLAR, TIMING = map(Path,('/output','/stellar','/timing'))
LEDGER = Path('/shared/progress.sqlite3')
RATIO = (.755,.785)
BLOCK_HOURS = 25/60
DRAWS = 4096
INJECTIONS = 512
AMPS_PERCENT = (.25,.5,1.,1.5,2.)


@dataclass
class Curve:
    visits: np.ndarray
    time: np.ndarray
    flux: np.ndarray
    error: np.ndarray


def load_curves():
    first = archived(STELLAR/'lc_wfi01-cadence_820.csv')
    last = archived(TIMING/'independent_light_curves.csv')
    reference = archived(TIMING/'independent_period_report.json')
    report = read_json(reference)
    if report['source'] != 820:
        raise ValueError('Unexpected independent timing source')
    with first.open() as stream:
        original = [(r['visit'],float(r['time_hours']),float(r['relative_flux']),float(r['error']))
                    for r in csv.DictReader(stream)]
    series = defaultdict(list)
    auxiliary = defaultdict(list)
    with last.open() as stream:
        for r in csv.DictReader(stream):
            visit, now = r['visit'], float(r['elapsed_hours'])
            rate, sigma = float(r['relative_flux']),float(r['relative_error'])
            if np.isfinite([rate,sigma]).all() and sigma>0:
                label = 'independent' if r['role']=='target' else f"source_{r['source']}"
                series[label].append((visit,now,rate-1,sigma))
            if r['role']=='target':
                raw,flux,error = (float(r[k]) for k in ('raw_relative_flux','rate','error'))
                if np.isfinite([raw,flux,error]).all() and flux>0 and error>0:
                    series['independent_raw'].append((visit,now,raw-1,error*raw/flux))
                for k in ('gain','dx_px','dy_px'):
                    auxiliary[k].append((visit,now,float(r[k])))
    if set(r[0] for r in original)&set(r[0] for r in series['independent']):
        raise ValueError('Discovery and independent visits overlap')
    for rows in (original,series['independent']):
        if len({r[0] for r in rows})!=len(rows):
            raise ValueError('Repeated visit identity in a source light curve')
    series['original'] = original

    def convert(rows):
        return Curve(np.array([r[0] for r in rows]),*np.array([r[1:] for r in rows]).T)

    return {k:convert(rows) for k,rows in series.items()},auxiliary,report['primary']['fixed_period']['period_hours'],{
        path.name:sha(path) for path in (first,last,reference)}


def segmentation(t, gap):
    return np.cumsum(np.r_[0,np.diff(t)>gap])


def long_groups(curve):
    groups = segmentation(curve.time,.5)
    good = np.zeros(len(groups),dtype=bool)
    for key in np.unique(groups):
        this = groups==key
        if this.sum()>=24 and np.ptp(curve.time[this])>=2.:
            good |= this
    return Curve(*(v[good] for v in (curve.visits,curve.time,curve.flux,curve.error)))


def primary(t,segments,frequency,harmonics):
    offsets = segments[:,None]==np.unique(segments)
    basis = columns(t,1./frequency,tuple(range(1,harmonics+1)))
    return np.column_stack((offsets,(offsets[:,:,None]*basis[:,None,:]).reshape(len(t),-1)))


@dataclass
class Model:
    curve: Curve
    t: np.ndarray
    noise: np.ndarray
    design: np.ndarray
    q0: np.ndarray
    residual: np.ndarray
    groups: np.ndarray
    epochs: np.ndarray
    primary_frequency: float

    def signal(self,frequency):
        basis = columns(self.t,1./frequency,(1,))
        return (self.epochs[:,:,None]*basis[:,None,:]).reshape(len(self.t),-1)


def fit_primary(curve, period, *, harmonics=2, locked=False):
    t = curve.time-curve.time[0]
    groups = segmentation(t,.5)
    initial = primary(t,groups,1./period,harmonics)
    beta,_,_ = solve(initial,curve.flux,curve.error)
    residual = curve.flux-initial@beta
    noise = curve.error.copy()
    for k in np.unique(groups):
        inside = groups==k
        gaps = np.diff(t[inside])
        close = gaps<=min(.35,2*np.median(gaps))
        scatter = float(scaled_mad(np.diff(residual[inside])[close])/np.sqrt(2)) if close.any() else 0.
        noise[inside] = np.maximum(noise[inside],max(.001,scatter))

    def objective(f):
        _,r,_ = solve(primary(t,groups,f,harmonics),curve.flux,noise)
        return float(r@r)

    frequency = 1./period
    if not locked:
        local = np.linspace(1/1.68,1/1.50,121)
        index = int(np.argmin([objective(f) for f in local]))
        lower,upper = local[max(0,index-1)],local[min(len(local)-1,index+1)]
        frequency = float(minimize_scalar(objective,bounds=(lower,upper),method='bounded').x)
    design = primary(t,groups,frequency,harmonics)
    if not locked:
        # Residualize candidate sinusoids against first-order primary-frequency uncertainty.
        coeff,_,_ = solve(design,curve.flux,noise)
        step = 1e-6
        slope = (primary(t,groups,frequency+step,harmonics)-primary(t,groups,frequency-step,harmonics))/(2*step)
        design = np.column_stack((design,slope@coeff))
    weighted = design/noise[:,None]
    q0,_ = np.linalg.qr(weighted)
    y = curve.flux/noise
    residual = y-q0@(q0.T@y)
    epochs = segmentation(t,24.)
    return Model(curve,t,noise,design,q0,residual,groups,epochs[:,None]==np.unique(epochs),frequency)


def windows(period):
    intervals = {'candidate_first_overtone':(1/(period*RATIO[1]),1/(period*RATIO[0])),
                 'candidate_fundamental':(RATIO[0]/period,RATIO[1]/period)}
    wide = np.linspace(.25,1.43,361)
    freq = np.unique(np.r_[wide,*(np.linspace(*bounds,61) for bounds in intervals.values())])
    mask = {label:(freq>=a)&(freq<=b) for label,(a,b) in intervals.items()}
    broad = np.ones(len(freq),dtype=bool)
    for harmonic in (1,2):
        broad &= abs(freq-harmonic/period)>.07
    mask['exploratory'] = broad & ~np.logical_or.reduce(list(mask.values()))
    return freq, mask


def project(model, frequencies):
    basis = []
    for f in frequencies:
        w = model.signal(f)/model.noise[:,None]
        w -= model.q0@(model.q0.T@w)
        q,_ = np.linalg.qr(w)
        basis.append(q)
    return np.asarray(basis)


def spectrum(samples, basis):
    nf,n,d = basis.shape
    projections = np.ascontiguousarray(basis.transpose(1,0,2)).reshape(n,nf*d)
    samples = np.atleast_2d(samples)
    result = np.empty((len(samples),nf))
    for start in range(0,len(samples),256):
        part = (samples[start:start+256]@projections).reshape(-1,nf,d)
        result[start:start+len(part)] = np.sum(part**2,axis=2)
    return result


def wild(model,rng,count):
    # Segment signs preserve both heteroskedasticity and nearby residual correlations.
    bins = np.c_[model.groups,np.floor(model.t/BLOCK_HOURS).astype(int)]
    _,index = np.unique(bins,axis=0,return_inverse=True)
    adjusted = model.residual/np.sqrt(np.maximum(.10,1.-np.sum(model.q0**2,axis=1)))
    return rng.choice([-1.,1.],size=(count,index.max()+1))[:,index]*adjusted


def pvalue(stat, draws):
    return float((1+np.count_nonzero(draws>=stat))/(1+len(draws)))


def fit_at(model, f, y=None):
    design = np.column_stack((model.design,model.signal(f)))
    values = model.curve.flux if y is None else y
    coeff,r,operator = solve(design,values,model.noise)
    scale = np.sqrt(max(1.,(r@r)/(len(r)-len(coeff))))
    entries = []
    n = model.epochs.shape[1]
    for epoch,(a,b) in enumerate(coeff[-2*n:].reshape(-1,2)):
        amp = np.hypot(a,b)
        gradient = np.array([a,b])/max(amp,1e-15)
        op = operator[len(coeff)-2*n+2*epoch:len(coeff)-2*n+2*(epoch+1)]
        entries.append(dict(semiamplitude_percent=float(amp*100),formal_error_pp=float(np.linalg.norm(gradient@op)*scale*100)))
    return entries


def peak(frequencies,values,select):
    indices = np.flatnonzero(select)
    return int(indices[np.argmax(values[indices])])


def window_power(model,f):
    w = model.noise**-2
    t = model.t
    values = {}
    for epoch in range(model.epochs.shape[1]):
        keep = model.epochs[:,epoch]
        delta = f-model.primary_frequency
        values[str(epoch)] = float(abs(np.sum(w[keep]*np.exp(2j*np.pi*delta*t[keep]))/w[keep].sum())**2)
    return values


def inject(rng, frequencies, selected, models, bases, draws, ratio, label):
    selected_freq = frequencies[selected]
    trial_f = rng.uniform(selected_freq[0],selected_freq[-1],INJECTIONS)
    base = [wild(m,rng,INJECTIONS) for m in models]
    flux = []
    for model in models:
        phase = (rng.uniform(0,2*np.pi,(INJECTIONS,model.epochs.shape[1]))@model.epochs.T)
        flux.append(np.cos(2*np.pi*trial_f[:,None]*model.t+phase)/model.noise)
    results = []
    for amplitude in AMPS_PERCENT:
        scores = [spectrum(error+amplitude/100*signal,basis)
                  for error,signal,basis in zip(base,flux,bases,strict=True)]
        k0,k1 = (np.flatnonzero(selected)[np.argmax(s[:,selected],axis=1)] for s in scores)
        found_f = frequencies[k0]
        old = (scores[0][np.arange(INJECTIONS),k0]>np.quantile(draws[0][:,ratio].max(axis=1),.95))
        new = (scores[1][np.arange(INJECTIONS),k1]>np.quantile(draws[1][:,ratio].max(axis=1),.95))
        held = scores[1][np.arange(INJECTIONS),k0]>np.quantile(draws[1],.975,axis=0)[k0]
        within = abs(found_f-trial_f)<=.5/np.ptp(models[1].t)
        independent = abs(frequencies[k1]-trial_f)<=.5/np.ptp(models[1].t)
        results.append(dict(window=label,semiamplitude_percent=amplitude,trials=INJECTIONS,
                            independent_ratio_scan_recovered=int(np.count_nonzero(new&independent)),
                            transferred_period_recovered=int(np.count_nonzero(old&held&within))))
    return results


def model_summary(model, original_count):
    return dict(visits=len(model.t),excluded_short_fragment=original_count-len(model.t),
                baseline_hours=float(np.ptp(model.t)), observations_per_segment=np.bincount(model.groups).tolist(),
                continuous_segment_hours=[float(np.ptp(model.t[model.groups==i])) for i in np.unique(model.groups)],
                primary_period_hours=1./model.primary_frequency,
                residual_rms_percent=100*float(np.sqrt(np.mean((model.residual*model.noise)**2))),
                secondary_phase_groups=int(model.epochs.shape[1]))


def assess(record):
    curves,aux,period,hashes = load_curves()
    freq,masks = windows(period)
    ratio = masks['candidate_first_overtone']|masks['candidate_fundamental']
    labels = ('original','independent')
    models = [fit_primary(long_groups(curves[k]),period) for k in labels]
    details = {name:model_summary(model,len(curves[name].time)) for name,model in zip(labels,models,strict=True)}
    record('source_820_mode_primary_subtracted','succeeded',primary_period_hours=period,cohorts=details)
    rng = np.random.default_rng(820)
    bases = [project(m,freq) for m in models]
    nulls = [spectrum(wild(m,rng,DRAWS),q) for m,q in zip(models,bases,strict=True)]
    measured = [spectrum(m.residual,q)[0] for m,q in zip(models,bases,strict=True)]

    def result(i,k,wide, *, locked=False):
        model = models[i]
        f = freq[k]
        stat = measured[i][k]
        null = nulls[i][:,k] if locked else nulls[i][:,wide].max(axis=1)
        return dict(period_hours=float(1/f),frequency_per_hour=float(f),
                    shorter_over_longer=float(min(period,1/f)/max(period,1/f)),
                    delta_chi2=float(stat),bootstrap_p=pvalue(stat,null),
                    fit_by_epoch=fit_at(model,f),primary_window_alias_power=window_power(model,f))

    comparisons = {}
    injections = []
    for label,subset in masks.items():
        exploratory = label=='exploratory'
        trial_mask = subset if exploratory else ratio
        a,b = (peak(freq,stat,subset) for stat in measured)
        discovery = result(0,a,trial_mask)
        independent = result(1,b,trial_mask)
        held = result(1,a,trial_mask,locked=True)
        reverse = result(0,b,trial_mask,locked=True)
        half_width = .5/np.ptp(models[1].t)
        reported = dict(original_peak=discovery,independent_peak=independent,
                        independent_at_original_freq=held,original_at_independent_freq=reverse,
                        holdout_half_rayleigh_per_hour=float(half_width),
                        frequency_difference_per_hour=float(abs(freq[a]-freq[b])),
                        meets_two_sample_gate=bool(discovery['bootstrap_p']<=.05 and
                                                   held['bootstrap_p']<=(.05 if exploratory else .025) and
                                                   abs(freq[a]-freq[b])<=half_width))
        f = freq[a]
        reported['locked_robustness'] = {
            'independent_fixed_primary':fit_at(fit_primary(long_groups(curves['independent']),period,locked=True),f),
            'independent_three_primary_harmonics':fit_at(fit_primary(long_groups(curves['independent']),period,harmonics=3),f),
            'independent_raw_aperture':fit_at(fit_primary(long_groups(curves['independent_raw']),period),f),
        }
        checks = {}
        for source in ('source_791','source_794','source_806'):
            curve = long_groups(curves[source])
            if len(curve.time):
                check_model = fit_primary(curve,period)
                check_basis = project(check_model,[f])
                score = spectrum(check_model.residual,check_basis)[0,0]
                null = spectrum(wild(check_model,rng,DRAWS),check_basis)[:,0]
                checks[source] = dict(p_at_trial_period=pvalue(score,null),fit_by_epoch=fit_at(check_model,f))
        reported['neighbor_checks_at_original_period'] = checks
        engineering = {}
        for name,rows in aux.items():
            visit,t,x = np.array(rows,dtype=object).T
            t,x = t.astype(float),x.astype(float)
            finite = np.isfinite(x)
            engineering_curve = long_groups(Curve(visit[finite],t[finite],x[finite],
                                  np.full(finite.sum(),max(.001,float(scaled_mad(x[finite]))))))
            engineering_model = fit_primary(engineering_curve,period,locked=True)
            q = project(engineering_model,[f])
            score = spectrum(engineering_model.residual,q)[0,0]
            null = spectrum(wild(engineering_model,rng,DRAWS),q)[:,0]
            engineering[name] = pvalue(score,null)
        reported['engineering_checks_p_at_original_period'] = engineering
        comparisons[label] = reported
        record('source_820_mode_repeat_test','succeeded',window=label,
               original_peak=discovery, independent_peak=independent, independent_at_original_freq=held,
               passed=reported['meets_two_sample_gate'])
        if not exploratory:
            # Injections optimize inside their assigned window. Their thresholds
            # retain the look-elsewhere correction for the two searched windows.
            injections.extend(inject(rng,freq,subset,models,bases,nulls,ratio,label))
    csv_output(OUT/'recovery.csv',injections)
    record('source_820_mode_injections','succeeded',results=injections)
    csv_output(OUT/'prewhitened_light_curves.csv',
               [dict(cohort=name,visit=str(visit),time_hours=float(t),relative_flux=float(rate),
                     primary_model_flux=float(rate-r),residual_relative_flux=float(r),noise=float(noise))
                for name,m in zip(labels,models,strict=True)
                for visit,t,rate,r,noise in zip(m.curve.visits,m.t,m.curve.flux,m.residual*m.noise,m.noise,strict=True)])
    csv_output(OUT/'periodograms.csv',[dict(frequency_per_hour=f,period_hours=1./f,
               search_window=next((label for label,mask in masks.items() if mask[i]),'primary_exclusion'),
               original_delta_chi2=measured[0][i],independent_delta_chi2=measured[1][i])
               for i,f in enumerate(freq)])
    path = OUT/'second_mode_report.json'
    write_json(path,dict(source=820, input_sha256=hashes,primary_period_hours=period,
                         ratio_range=list(RATIO),frequency_range_per_hour=[float(freq[0]),float(freq[-1])],
                         wild_bootstrap_draws=DRAWS,wild_block_minutes=BLOCK_HOURS*60.,
                         cohorts=details,tests=comparisons,injection_recovery=injections,
                         code_sha256=sha(Path(__file__))))
    record('source_820_mode_assessment','succeeded',sha256=sha(path,retries=5),
           qualifying_windows=[k for k,r in comparisons.items() if r['meets_two_sample_gate']])


def diagnose(record):
    original = archived(OUT/'second_mode_report.json')
    summary = read_json(original)
    curves,aux,p0,hashes = load_curves()
    if summary['input_sha256'] != hashes:
        raise ValueError('Source 820 evidence changed after the period search')
    frequency = summary['tests']['candidate_first_overtone']['original_peak']['frequency_per_hour']
    neighbor = curves['source_806']
    lookup = {
        'neighbor_806':dict(zip(neighbor.visits,neighbor.flux,strict=True)),
        'frame_gain':{visit:val for visit,_,val in aux['gain'] if np.isfinite(val)},
    }
    target = curves['independent']
    shared = np.array([all(v in values for values in lookup.values()) for v in target.visits])
    curve = long_groups(Curve(*(v[shared] for v in (target.visits,target.time,target.flux,target.error))))
    base = fit_primary(curve,p0)
    columns_by_name = {name:np.array([values[v] for v in curve.visits]) for name,values in lookup.items()}
    profile_grid = np.unique(np.r_[np.linspace(.75,.86,221),frequency])
    cases = {'target_only':(), 'with_neighbor':('neighbor_806',), 'with_frame_gain':('frame_gain',),
             'with_neighbor_and_gain':('neighbor_806','frame_gain')}
    rng = np.random.default_rng(8806)
    results = {}
    for name, controls in cases.items():
        design = np.column_stack((base.design,*(columns_by_name[key] for key in controls)))
        matrix = design/base.noise[:,None]
        q0,_ = np.linalg.qr(matrix)
        fitted = curve.flux/base.noise
        model = replace(base,design=design,q0=q0,residual=fitted-q0@(q0.T@fitted))
        basis = project(model,profile_grid)
        stats = spectrum(model.residual,basis)[0]
        index = np.searchsorted(profile_grid,frequency)
        null = spectrum(wild(model,rng,DRAWS),basis[index:index+1])[:,0]
        results[name] = dict(visits=len(curve.time),fitted_controls=list(controls),
                             candidate_period_hours=1./frequency,at_candidate_period=fit_at(model,frequency)[0],
                             pointwise_p=pvalue(stats[index],null),
                             shoulder_scan_peak_hours=float(1./profile_grid[np.argmax(stats)]))
    record('source_820_mode_secondary_controls','succeeded',**results)
    path = OUT/'control_diagnostic.json'
    write_json(path,dict(search_sha256=sha(original),candidate_period_hours=1./frequency,results=results))
    record('source_820_mode_control_report','succeeded',sha256=sha(path,retries=5))


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('stage',choices=('search','diagnose'))
    stage = parser.parse_args().stage
    resource_path = OUT/('resources.csv' if stage=='search' else 'diagnose_resources.csv')
    with (progress_run(LEDGER,'roman_lmc_source_820_modes' if stage=='search' else 'roman_lmc_source_820_modes_diagnose')
          as record, resource_log(resource_path,working_set_guard=True) as resources):
        try:
            {'search':assess,'diagnose':diagnose}[stage](record)
        finally:
            record('resource_monitor','succeeded',**resources)
    seal_results()


if __name__=='__main__':
    main()
