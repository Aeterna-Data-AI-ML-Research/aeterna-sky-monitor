"""Identify the localized Roman alert and test an external RR Lyrae template."""
import json
from pathlib import Path

import numpy as np
from scipy.optimize import minimize_scalar

from progress import progress_run
from roman_dense_cutouts import sha
from roman_lmc_class_io import write_json
from roman_lmc_nonperiodic import ARCHIVE, binned, normalize_error, write_csv
from roman_verification_archive import checked

OUT = Path('/output')
SCREEN = Path('outputs/roman-lmc-nonperiodic/20261214T093621Z')
OGLE = Path('tmp/roman-lmc-nonperiodic/ogle-12010')
INITIAL = Path('outputs/roman-lmc-discovery')
ID = 'OGLE-LMC-RRLYR-12010'


def read(root,filename):
    return json.loads(checked(root,filename).read_text())


def fourier(phase,order):
    angles=2*np.pi*np.asarray(phase)[:,None]*np.arange(1,order+1)
    return np.c_[np.ones(len(phase)),np.cos(angles),np.sin(angles)]


def run(log):
    candidates=read(SCREEN,'native_vetting.json')
    assert len(candidates)==1
    alert=candidates[0]
    patch,source=alert['patch'],alert['source']
    assert (patch,source)==('wfi09-holdout',5440)
    past=read(INITIAL,'candidate_vetting.json')
    known=next(r for r in past['candidates'] if (r['patch'],r['source'])==(patch,source))
    assert tuple(known[k] for k in ('ra_deg','dec_deg'))==tuple(alert[k] for k in ('ra_deg','dec_deg'))
    associations=[r for r in known['catalogs']['matches'] if r['variable_catalog']]
    ogle=next(r for r in associations if r['identifier']==ID)
    assert known['disposition']=='KNOWN_VARIABLE_ASSOCIATION' and ogle['separation_arcsec']<.2
    raw_rrab=checked(OGLE,'RRab.dat')
    raw_light=checked(OGLE,'ogle_I.dat')
    rows=[line.split() for line in raw_rrab.read_text().splitlines()
          if line.startswith(ID+' ')]
    assert len(rows)==1
    _,mean_i,mean_v,period,error,maxhjd,amplitude,*_=rows[0]
    p=24*float(period)
    optical=np.loadtxt(raw_light)
    time,mag,err=optical.T
    good=np.isfinite(optical).all(axis=1)&(err>0)
    zero=(float(maxhjd)+2450000) if np.median(time)>2e6 else float(maxhjd)
    design=fourier((time-zero)/float(period),6)
    mag_beta=np.linalg.lstsq(design[good]/err[good,None],mag[good]/err[good],rcond=None)[0]
    optical_rms=float(np.std((mag-design@mag_beta)[good]))
    assert optical_rms<.3
    log('catalog_known_variable','succeeded',known=ID,subtype='RRab',period_h=p,rows=int(good.sum()),
        ogle_sha256=sha(raw_rrab),light_curve_sha256=sha(raw_light))
    with np.load(checked(ARCHIVE,f'{patch}.npz')) as a:
        indices=np.flatnonzero(a['source']==source)
        assert len(indices)==1
        raw,formal,t,visit=(a[k] for k in ('y','err','t','visit'))
    meta=read(INITIAL,f'{patch}_extraction.json')
    checkpoint=Path('/previous',f'{patch}_pixels.npz')
    assert sha(checkpoint)==meta['checkpoint_sha256']
    with np.load(checkpoint) as a:
        j=indices[0]
        assert np.array_equal(visit,a['visit']) and not a['saturated'][source]
        comparison=a['comparison_flags']
        valid=(a['flags'][:,source]==0)&(comparison[:,0]<.20)&(comparison[:,1]<.20)
        valid &= np.isfinite(raw[:,j])&np.isfinite(formal[:,j])&(formal[:,j]>0)
    bin_t,flux,e,group,_=binned(t,np.where(valid[:,None],raw[:,indices],np.nan),formal[:,indices])
    e=normalize_error(flux,e).ravel()
    flux=flux.ravel()
    train=(group%2==0)&np.isfinite(flux)
    test=(group%2==1)&np.isfinite(flux)
    base=np.c_[np.ones(len(bin_t)),bin_t-bin_t.mean()]

    def fit(shape,positive=False):
        design=np.c_[base,shape]
        b=np.linalg.lstsq(design[train]/e[train,None],flux[train]/e[train],rcond=None)[0]
        model=design@b
        if positive and b[-1]<0:
            return np.inf,np.inf,model,None
        chi2=lambda pick:float(np.sum(((flux[pick]-model[pick])/e[pick])**2))
        return chi2(train),chi2(test),model,float(b[-1])

    def shape(phase):
        mags=fourier(bin_t/p+phase,6)@mag_beta
        return 10**(-.4*(mags-float(mean_i)))-1.

    def objective(phase):
        return fit(shape(phase),positive=True)[0]

    grid=np.linspace(0,1,501)
    position=np.argmin([objective(s) for s in grid])
    initial=grid[position]
    peak=minimize_scalar(objective,method='bounded',bounds=(initial-.002,initial+.002))
    assert peak.success
    rr=fit(shape(peak.x),positive=True)
    step=fit(.5*(1+np.tanh(2.2*(bin_t-alert['center_h'])/alert['width_h'])))
    # Same disjoint bin assignments as the original screen. The optical
    # Fourier coefficients and period are independent of all Roman visits.
    log('optical_template_holdout','succeeded',rrlyrae_chi2=rr[1],step_chi2=step[1],
        train_bins=int(train.sum()),holdout_bins=int(test.sum()))
    report=dict(patch=patch,source=source,star_uid=alert['star_uid'],classification='known_RRab',
        identity=ID,associations=associations,period_days=float(period),period_h=p,catalog_period_error_d=float(error),
        catalog_i_amplitude_mag=float(amplitude),ogle_photometry_total=len(optical),optical_template_order=6,
        optical_fit_rms_mag=optical_rms,training_bins=int(train.sum()),holdout_bins=int(test.sum()),
        fitted_phase_offset_cycles=float(peak.x%1),fit_phase_reference='free band/epoch offset fitted on Roman training bins',
        rrlyrae=dict(training_chi2=rr[0],holdout_chi2=rr[1],relative_scale=rr[3]),
        state_change=dict(training_chi2=step[0],holdout_chi2=step[1],relative_scale=step[3]),
        official_source_urls=[
            'https://ogle.astrouw.edu.pl/ogle/ogle4/OCVS/lmc/rrlyr/RRab.dat',
            'https://ogle.astrouw.edu.pl/ogle/ogle4/OCVS/lmc/rrlyr/phot/I/OGLE-LMC-RRLYR-12010.dat'],
        source_sha256={'catalog':sha(raw_rrab),'photometry':sha(raw_light)})
    write_json(OUT/'known_variable_control.json',report)
    write_csv(OUT/'control_model_comparison.csv',[dict(
        time_hr=float(t_),fold='training' if tr else 'holdout',observed_fraction=float(f),rms_weight_error=float(err_),
        known_rrab_model_fraction=float(r),step_model_fraction=float(s))
        for t_,tr,f,err_,r,s in zip(bin_t,train,flux,e,rr[2],step[2],strict=True) if np.isfinite(f)])


if __name__=='__main__':
    with progress_run(OUT/'progress.sqlite3','Roman-source-5440-OGLE-control') as log:
        run(log)
    (OUT/'SHA256SUMS').write_text(''.join(f'{sha(p)}  {p.name}\n' for p in sorted(OUT.iterdir()) if p.is_file()))
