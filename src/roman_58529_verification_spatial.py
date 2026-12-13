"""Correlated-noise, native localization, and archived catalog verification for WFI04-58529."""
from pathlib import Path

import numpy as np

import roman_lmc_new_leads_analysis as raw
from roman_lmc_new_leads_native import fit_data
import roman_verification_followup as follow
from roman_verification_timing import gp_profile
from roman_58529_verification import BASE, CUT, FIELD, PRIOR, old, design, measure_wave


def geometry(plan,target,series,prior,stress,log):
    """Replay the native DIA test with the exact clock and the same pixel selection."""
    stamps={r['visit']:r for r in old('cutouts.json')[FIELD]
            if r['status']=='verified' and r['epoch']=='CAR-166'}
    rows=sorted(stamps.values(),key=lambda r:r['utc'])
    raw.OUT=CUT.parent
    frames,xy,worlds,_=raw.read_scene(rows,target['sky'],FIELD,log)
    lookup={r['visit']:r for r in follow.old.read(BASE/'input/time_history.json')['clock']}
    clock_origin=lookup[target['used'][0]]['bjd_hours']
    t=np.array([lookup[r['visit']]['bjd_hours']-clock_origin for r in rows])
    stars=raw.reference_stars(frames,xy,worlds)
    flux,err,coords,shifts=raw.measure_flux(frames,xy,worlds,stars)
    _,_,_,_,_,gain=raw.compare_flux(flux[:,:,1],err[:,:,1])
    xy=xy+shifts
    psf,support=raw.reference_psf(frames,coords,'58529-barycentric',log)
    phase=2*np.pi*xy
    cols=np.c_[np.ones(len(t)),np.sin(phase),np.cos(phase)]
    wave=design(t,target['period_h'],[1.])@np.asarray(target['coeff'])
    clean=np.isfinite(flux[:,0,1])
    native=[]
    if psf is not None:
        native=[fit_data(frames,xy,t,wave,gain,psf,cols,selected,label,plan)
                for label,selected in [('clean',clean),('all_valid',np.ones(len(t),bool))]]
    signal=measure_wave(series['t'][series['group']==1],series['flux'][series['group']==1],
                        series['error'][series['group']==1],target['period_h'])
    aliases_need_neighbor_audit=[]
    cones=old('catalogs.json')[FIELD]['gaia_dr3']
    wcs,origin=worlds[0]
    for row in cones['matches']:
        sep=row['separation_arcsec']
        if sep<=.15:
            continue
        xy0=np.array(wcs.invert(*target['sky'],with_bounding_box=False))
        pos=np.array(wcs.invert(*row['roman_epoch_radec_deg'],with_bounding_box=False))
        aliases_need_neighbor_audit.append(dict(gaia_source_id=row['source_id'],offset_px=(pos-xy0).tolist(),
            separation_arcsec=sep,relative_g_magnitude=row.get('phot_g_mean_mag')))
    # The measured point from the exploratory difference stamp has no
    # injection calibration. Keep its statistics as diagnostics, with no
    # directed-neighbor veto based solely on that estimator.
    dia=prior['localization']
    dx,dy=dia['delta_xy_px']
    sx,sy=dia['jackknife_sigma_xy_px']
    gate=dict(status='WARN',
        reason='Aperture variability is measurable. Native fits are insensitive or unstable under the pixel-phase and deletion checks, and injection-calibrated neighbor leakage bounds are unavailable.',
        per_detector_dia=[dict(detector=FIELD,dx_px=dx,dy_px=dy,sigma_x_px=sx,sigma_y_px=sy,
                      neighbor_projections=[],artificial_source_max_bias_px=None,jackknife_stable=False)],
        cross_detector_dia_to_dia=None,aperture_sweep_amplitude_range_pct=[min(v['free_fit_semiamplitude_pp']
            for v in prior['results'].values()),max(v['free_fit_semiamplitude_pp'] for v in prior['results'].values())],
        neighbor_10pct_injection_bleed_pp=None,neighbors_favoring_waveform_count=0,
        strict_mask_check=dict(performed=True,shifted_period_hr=None,alias_cycle_offset=None,min_snr=None),
        target_semiamplitude_pp=signal['amplitude_pp'],
        required_neighbor_ids=[str(r['gaia_source_id']) for r in aliases_need_neighbor_audit],
        neighbor_constraints=[])
    detail=dict(aperture_difference_screen=dia,native_barycentric=native,epsf_support=support,
                previous_native_stress=stress,context_neighbors=aliases_need_neighbor_audit,
                pass_threshold_pp=.1*signal['amplitude_pp'])
    return gate,detail


def correlated(target,series):
    p=target['period_h']
    t,y,e,group=[series[k] for k in ('t','flux','error','group')]
    strict=np.zeros(len(t),bool)
    for g in (0,1,2):
        ok=group==g
        strict[ok]=e[ok]<=np.quantile(e[ok],.8)
    gp=gp_profile(t,y*100,e*100,[p],group,strict)
    stage=follow.gp_stage(FIELD,gp,t,y*100,e*100,group==0,[p],np.array(target['coeff'])*100)
    extended = None
    primary = gp['aliases'][0]['primary']
    if np.argmax(primary['weights']) in (0,len(primary['weights'])-1):
        # Cover one discovery-epoch Rayleigh width on either side, expressed
        # as the number of cycle-count branches across the full time baseline.
        radius=int(np.ceil(np.ptp(t)/np.ptp(t[group==0])))
        extended=gp_profile(t,y*100,e*100,[p],group,strict,alias_radius=radius)
        aliases=extended['aliases'][0]
        stage['alias_hypotheses']=[
            dict(period_hr=h,alias_index_k=i-radius,primary_weight=w,strict_mask_weight=s)
            for i,(h,w,s) in enumerate(zip(aliases['primary']['peaks'],aliases['primary']['weights'],
                                          aliases['strict']['weights']))]
        stage['reason']+=' The largest weight in the original grid lay at its edge. The reported alias weights use a wider retrospective grid, with the original grid also archived.'
        if np.argmax(aliases['primary']['weights']) in (0,len(aliases['primary']['weights'])-1):
            stage['reason']+=' The wider grid still has its largest primary weight at an edge.'
    stage['reason']=' '.join([stage['reason'],
        'Eight early usable visits leave cross-epoch phase transfer underconstrained. The strict alias comparison trims the noisiest 20% within each cohort using formal aperture errors.'])
    discovery=measure_wave(t[group==0],y[group==0],e[group==0],p,find_period=True)
    gap=float(abs(np.mean(t[group==2])-np.mean(t[group==0])))
    detail=dict(gp=gp,extended_alias_grid=extended,early_usable=int(np.sum(group==2)),early_to_search_midpoints_h=gap,
                period_only_phase_error_cycles=gap*discovery['period_error_h']/discovery['period_h']**2,
                strict_by_cohort=[int((strict&(group==g)).sum()) for g in (0,1,2)])
    return stage,detail


def finish(plan,target,series,stress,prior,log):
    loc,spatial=geometry(plan,target,series,prior,stress,log)
    log('localization','succeeded',dia=spatial['aperture_difference_screen'],native=spatial['native_barycentric'])
    gp,noise=correlated(target,series)
    log('gp_and_aliases','succeeded',**noise)
    prior_receipts=old('catalogs.json')[FIELD]
    for path in sorted((PRIOR/'catalog_receipts'/FIELD).iterdir()):
        if path.name.startswith('.') or not path.is_file():
            continue
        follow.old.checked(PRIOR,path.relative_to(PRIOR).as_posix())
    catalog=raw.summarize_catalogs(prior_receipts,target)
    variables=[r for r in catalog['matches'] if r['variable_record']]
    relevant=[r for r in variables if r['separation_arcsec']<=2.]
    hypotheses=[target['period_h']]+[r['period_hr'] for r in gp['alias_hypotheses']]
    match=any(abs(1/q-1/(p*k))<=1/np.ptp(series['t']) for r in variables
              for q in r['published_period_hours'] for p in hypotheses for k in (1,2))
    statuses=list(catalog['gaia_subtables'].values())
    catalog_pass=not catalog['unresolved'] and all(v=='queried' for v in statuses)
    catalog_gate=dict(status='PASS' if catalog_pass else 'WARN',
        catalogs_queried_count=len(catalog['queried'])+statuses.count('queried'),
        association_cone_arcsec=2.,context_cone_arcsec=5.,
        known_variable_matches_within_association_cone=len(relevant),
        nearest_catalog_source_arcsec=catalog['matches'][0]['separation_arcsec'],
        period_or_2p_match_in_context_cone=bool(match))
    if not catalog_pass:
        catalog_gate['reason']='Some catalog coverage could not be verified.'
    log('catalog_novelty','succeeded',gate=catalog_gate)
    return {follow.S3:loc,follow.S4:gp,
            follow.S5:dict(status='UNAVAILABLE',reason='Only F146 native time-series photometry is verified for this target. A deblended Roman multi-band SED with errors is unavailable.'),
            follow.S6:catalog_gate},dict(spatial=spatial,noise=noise,catalog=catalog)
