"""Measure held-out photometry, fixed-waveform repetition and local catalog coverage."""
from collections import Counter
from concurrent.futures import ThreadPoolExecutor
from pathlib import Path

import asdf
from astropy.stats import mad_std
import numpy as np
from scipy.ndimage import maximum_filter, shift
from scipy.stats import chi2

from roman_dense_photometry import median_epsf, psf_samples
from roman_lmc_17det_catalogs import tap_cone
from roman_lmc_class_io import csv_output
from roman_lmc_microstamps_science import frame_for, reference_shift
from roman_lmc_new_leads import OUT, design, epoch, seal, sealed, sha
from roman_lmc_repeat_catalogs import SIMBAD
from roman_lmc_detector_replay import measure_aperture
from progress import network_disabled
from roman_block_null import block_sign_test

RADII = (2.5, 3., 3.5)


def read_scene(rows, sky, field, log):
    frames, positions, worlds, epochs = [], [], [], []
    for r in rows:
        stamp = OUT/field/'cutouts'/r['product']
        if sha(stamp) != r['sha256']:
            raise ValueError(f'Changed native cutout {stamp}')
        with asdf.open(stamp, lazy_load=False) as model:
            if model['provenance']['header_sha256'] != r['header_sha256']:
                raise ValueError(f'Unexpected WCS provenance for {stamp}')
            wcs = model['wcs']
            origin = np.array(r['bounds'])
            center = np.array(wcs.invert(*sky, with_bounding_box=False)) - origin
            if not np.allclose(center + origin, r['target_pixel'], atol=1.e-7, rtol=0):
                raise ValueError(f'Target position changed for {stamp}')
            f = frame_for({k:np.array(model[k])[None] for k in ('data','err','dq')}, 0)
        worlds.append((wcs, origin))
        frames.append(f)
        positions.append(center)
        epochs.append(epoch(r['utc']))
    return frames, np.array(positions), worlds, np.array(epochs)


def reference_stars(frames, centers, worlds):
    """Select references on one image by isolation, radius and valid pixels."""
    for f, c, (wcs, origin) in zip(frames, centers, worlds):
        im, _, _, mask, _ = f
        y,x = np.indices(im.shape)
        d = np.hypot(x-c[0], y-c[1])
        sky = im[~mask & (d > 12)]
        if not len(sky):
            continue
        bg = np.median(sky)
        peak = ((im == maximum_filter(im, 5)) & ~mask & (im > bg+7*mad_std(sky))
                & (x >= 10) & (x <= im.shape[1]-11) & (y >= 10) & (y <= im.shape[0]-11))
        pts = np.c_[x[peak], y[peak]]
        dist = d[peak]
        stars = []
        for j in np.argsort(im[peak])[::-1]:
            p = pts[j].astype(float)
            if dist[j] < 5 or np.sum(np.linalg.norm(pts-p, axis=1)<5) != 1:
                continue
            offset = reference_shift(f, p)
            if offset is not None:
                stars.append(p+offset)
        if len(stars) >= 3:
            pts = np.array(stars[:18]) + origin
            return np.asarray(wcs(*pts.T)).T
        # Some detectors have too few isolated stars after a rejected exposure.
        if len(frames)>0 and f is frames[min(4, len(frames)-1)]:
            break
    return np.empty((0,2))


def measure_flux(frames, xy, worlds, sky):
    n = len(frames)
    m = len(sky)
    flux = np.full((n, m+1, len(RADII)), np.nan)
    error = np.full_like(flux, np.nan)
    refs = []
    shifts = np.zeros((n,2))
    for i, (f, c, (wcs, origin)) in enumerate(zip(frames, xy, worlds)):
        relative = np.asarray(wcs.invert(*sky.T, with_bounding_box=False)).T-origin if m else np.empty((0,2))
        candidates = [reference_shift(f, p) for p in relative]
        good = [r for r in candidates if r is not None and np.linalg.norm(r) < 1.2]
        if len(good)>=3:
            shifts[i]=np.median(good,axis=0)
        for j, p in enumerate(np.vstack((c,relative))+shifts[i]):
            if not np.isfinite(p).all():
                continue
            for k, radius in enumerate(RADII):
                flux[i,j,k],error[i,j,k]=measure_aperture(f,p,radius)
        refs.append(relative+shifts[i])
    return flux,error,np.asarray(refs),shifts


def norm(flux):
    flux = np.where(flux > 0, flux, np.nan)
    valid = np.isfinite(flux)
    level = np.array([np.median(col[ok]) if np.any(ok) else np.nan for col,ok in zip(flux.T,valid.T)])
    return flux/level, level


def compare_flux(raw, err):
    value, level = norm(raw)
    n = len(value)
    stars = np.flatnonzero(np.sum(np.isfinite(value[:,1:]),axis=0)>=max(10, .65*n))+1
    gain=np.full(n,1.)
    for i, row in enumerate(value[:,stars]):
        usable = row[np.isfinite(row)]
        if len(usable)>=3:
            gain[i] = np.median(usable)
    return value[:,0]/gain-1, err[:,0]/level[0]/gain, value[:,0]-1, value[:,stars], stars, gain


def residual(x, y):
    return y - x @ np.linalg.lstsq(x,y,rcond=None)[0]


def fixed_score(t, y, e, template, nuisance, plan):
    ok = np.isfinite(y) & np.isfinite(e) & (e>0)
    n = int(ok.sum())
    if n<16:
        return dict(n=n)
    err = e[ok]
    err = np.maximum(err, .5*np.median(err))
    nmat = nuisance[ok] / err[:,None]
    score_vec = residual(nmat, template[ok]/err)
    yy = residual(nmat,y[ok]/err)
    den = score_vec@score_vec
    if den < 1.e-8:
        return dict(n=n)
    coeff=score_vec@yy/den
    contrib=score_vec*yy/den
    test=block_sign_test(t[ok],contrib,modes=plan['n_primary_tests'],
                         alpha=plan['family_alpha'],width=plan['window_period_h'],draws=16384)
    longer=block_sign_test(t[ok],contrib,modes=plan['n_primary_tests'],
                           alpha=plan['family_alpha'],width=1.,draws=16384)
    d=dict(n=n, phase_locked_scale=float(coeff), rms_null_pp=float(np.std(yy*err)*100),
           rms_locked_pp=float(np.std((yy-score_vec*coeff)*err)*100), null=test, one_hour_null=longer)
    return d


def independent_wave(t, y, e, matrix):
    ok = np.isfinite(y)&np.isfinite(e)&(e>0)
    if ok.sum()<20:
        return None
    x = np.c_[np.ones(ok.sum()),matrix[ok]]
    w = np.median(e[ok])/np.maximum(e[ok],.5*np.median(e[ok]))
    a = x*w[:,None]
    coef,_,rank,_=np.linalg.lstsq(a,y[ok]*w,rcond=None)
    if rank!=x.shape[1] or np.linalg.cond(a)>100:
        return None
    return coef[1:]


def cycle_minima(t, flux, target):
    """Measure odd and even minima near times frozen by the discovery waveform."""
    period = target['period_h']
    clock = np.arange(256)/256
    shape = (design(period*clock, period, target['harmonics'][:2])
             @ np.asarray(target['coeff'][:4]))
    phase = t/period - clock[np.argmin(shape)]
    cycles = np.rint(phase).astype(int)
    keep = np.isfinite(flux)
    out = []
    for cycle in np.unique(cycles[keep]):
        near = keep & (cycles==cycle) & (abs(phase-cycle)<=.12)
        shoulder = keep & (cycles==cycle) & (abs(phase-cycle)>=.22) & (abs(phase-cycle)<=.40)
        out.append(dict(cycle=int(cycle), odd=bool(cycle%2), n_core=int(near.sum()),
                        n_shoulders=int(shoulder.sum()), local_depth_pp=float(
                        100*(np.median(flux[shoulder])-np.median(flux[near])))
                        if near.sum()>=3 and shoulder.sum()>=4 else None))
    return out


def target_quality(frames, xy):
    from roman_datamodels import dqflags
    y,x=np.indices(frames[0][0].shape)
    counts=Counter()
    for (_,_,dq,mask,_),(cx,cy) in zip(frames,xy):
        distance=np.hypot(x-cx,y-cy)
        core=distance<=3.
        counts['any_bad_core']+=bool(mask[core].any())
        counts['bad_inner_1p75_px']+=bool(mask[distance<=1.75].any())
        for name in ('DO_NOT_USE','SATURATED','JUMP_DET','PERSISTENCE'):
            counts[name]+=bool((dq[core]&int(dqflags.pixel[name])).any())
    return dict(counts)


def reference_psf(frames, refs, field, log):
    samples, names = [], set()
    for i in range(0,len(frames),3):
        for j,p in enumerate(refs[i]):
            result = psf_samples(frames[i],p)
            if result is not None:
                samples.append(result)
                names.add(j)
    if len(names) < 5 or len(samples) < 25:
        return None,dict(refs=len(names),samples=len(samples))
    return median_epsf(samples,names,log,field),dict(refs=len(names),samples=len(samples))


def wing_sensitivity(frames, xy, times, template, matrix, odd, aperture, model, plan):
    """Use the same wing annulus on every frame, keeping flagged pixels masked."""
    out={}
    yp,xp=np.indices(frames[0][0].shape)
    for inner in (1.8,2.5):
        value=np.full(len(frames),np.nan)
        err=value.copy()
        for i,((image,error,_,mask,_),(x,y)) in enumerate(zip(frames,xy)):
            dx,dy=xp-x,yp-y
            radius=np.hypot(dx,dy)
            use=(radius>=inner)&(radius<=8.)&~mask
            if np.sum(use)<65 or np.sum(use&(radius<4.))<12:
                continue
            w=1/error[use]
            shape=model.evaluate(xp[use],yp[use],1.,x,y)
            m=np.c_[shape,np.ones(len(shape)),dx[use]/8,dy[use]/8]*w[:,None]
            if np.linalg.cond(m)>1e5:
                continue
            inv=np.linalg.pinv(m)
            yw=image[use]*w
            coeff=inv@yw
            value[i]=coeff[0]
            err[i]=np.linalg.norm(inv[0])*max(1.,mad_std(yw-m@coeff))
        good=np.isfinite(value)&np.isfinite(err)&(err>0)
        paired=good&np.isfinite(aperture)&(aperture>0)
        baseline=float(np.median(value[good])) if good.any() else None
        item=dict(valid=int(good.sum()),paired=int(paired.sum()),median_signed_rate=baseline)
        if good.sum()>=16 and baseline>0:
            y,e=value/baseline-1,err/baseline
            nuisance=np.ones((len(times),1))
            item.update(waveform=fixed_score(times,y,e,template,nuisance,plan),
                        alternating_component=fixed_score(times,y,e,odd,np.c_[nuisance,matrix[:,:4]],plan))
            if paired.sum()>=12:
                a,b=value[paired],aperture[paired]
                item['photometric_agreement']=float(np.corrcoef(a,b)[0,1]) if np.std(a)>0 and np.std(b)>0 else None
        out[str(inner)]=item
    return out


def pixel_diagnostic(frames, xy, times, template, model, support, field):
    if model is None:
        return dict(status='PSF_unavailable',**support)
    grid = np.arange(-7,8)
    gx, gy = np.meshgrid(grid,grid)
    stamps = []
    for (im,_,_,mask,_), (x,y) in zip(frames, xy):
        x0,y0 = np.rint([x,y]).astype(int)
        area = np.s_[y0-7:y0+8,x0-7:x0+8]
        frac = [y0-y,x0-x]
        usable=~mask[area]
        interp=shift(np.where(usable,im[area],0.),frac,order=1,prefilter=False)
        good=shift(usable.astype(float),frac,order=1,prefilter=False)>.999
        stamps.append(np.where(good,interp,np.nan))
    images=np.asarray(stamps)
    pix=images.reshape(len(images),-1)
    def fit_mask(selected):
        t = template[selected]
        y = pix[selected]
        ok = np.isfinite(y)
        n = ok.sum(0)
        xbar = (t@ok)/np.maximum(1,n)
        dx = t[:,None]-xbar
        den = np.sum(dx**2*ok,axis=0)
        slope = (np.nansum(dx*y,axis=0) / np.maximum(den,1.e-15)).reshape(gx.shape)
        return slope
    def center(a):
        good = (np.hypot(gx,gy)<=4.2)&np.isfinite(a)
        if good.sum()<30:
            return np.full(2,np.nan)
        gx0,gy0,y0=gx[good],gy[good],a[good]
        sky=np.c_[np.ones(len(y0)),gx0,gy0]
        target=residual(sky,y0)
        # Resampled diagnostic stamps smooth the native model. Average over measured phase.
        fractions = xy - np.rint(xy)
        bank = []
        positions = np.arange(-1.2,1.2001,.1)
        for p in positions:
            for q in positions:
                prob = np.mean([model.evaluate(gx0,gy0,1.,p,q),
                               model.evaluate(gx0+.4,gy0,1.,p,q),
                               model.evaluate(gx0,gy0+.4,1.,p,q)],axis=0)
                q0 = residual(sky,prob)
                bank.append((float(target@q0/max(1.e-12,np.linalg.norm(q0))),p,q))
        score,dx,dy=max(bank)
        return np.array([dx,dy]) if score>0 else np.full(2,np.nan)
    centers= [center(fit_mask(np.ones(len(times),bool)))]
    groups=np.floor(times-times.min()).astype(int)
    for k in np.unique(groups):
        centers.append(center(fit_mask(groups!=k)))
    est=np.array(centers)
    static = center(np.nanmedian(images,axis=0))
    if not np.isfinite(est).all() or not np.isfinite(static).all():
        return dict(status='centroid_unavailable',**support)
    delta=est[0]-static
    scat=np.std(est[1:],axis=0,ddof=1)*(len(est)-2)**.5
    # Grid spacing sets the precision floor for this visualization diagnostic.
    sigma=np.maximum(scat,.10)
    q=float(np.sum((delta/sigma)**2))
    out=dict(status='screened',**support, delta_xy_px=delta.tolist(),
             radius_px=float(np.linalg.norm(delta)), jackknife_sigma_xy_px=sigma.tolist(),
             nominal_p_2d=float(chi2.sf(q,2)), note='Aperture-independent exploratory difference centroid')
    np.savez_compressed(OUT/f'{field}_pixel_diagnostics.npz',stack=np.nanmedian(images,axis=0),
                        difference=fit_mask(np.ones(len(times),bool)),centers=est,static=static)
    return out


def analyze(target, rows, origin, plan, log):
    field=target['field']
    results={}
    tab=[]
    for label in sorted({r['epoch'] for r in rows}):
        selected=sorted((r for r in rows if r['epoch']==label), key=lambda r:r['utc'])
        detector,count=Counter(r['detector'] for r in selected).most_common(1)[0]
        group=[r for r in selected if r['detector']==detector]
        if len(group)<16:
            results[label]=dict(n=len(group),detector=detector)
            continue
        frames, xy, worlds, t=read_scene(group,target['sky'],field,log)
        t-=origin
        h=target['harmonics']
        matrix=design(t,target['period_h'],h)
        coeff=np.array(target['coeff'])
        waveform=matrix@coeff
        odd=matrix[:,4:]@coeff[4:] if field=='WFI02' else None
        nuisance=np.ones((len(t),1))
        sky=reference_stars(frames,xy,worlds)
        f,e,refs,shifts=measure_flux(frames,xy,worlds,sky)
        checks={}
        for k,radius in enumerate(RADII):
            y,err,raw,controls,cs,gain=compare_flux(f[:,:,k],e[:,:,k])
            check=dict(waveform=fixed_score(t,y,err,waveform,nuisance,plan),
                       raw_waveform=fixed_score(t,raw,err,waveform,nuisance,plan), comparison_stars=len(cs))
            if odd is not None:
                check['alternating_component']=fixed_score(t,y,err,odd,np.c_[nuisance,matrix[:,:4]],plan)
            beta=independent_wave(t,y,err,matrix)
            if beta is not None:
                check['free_fit_semiamplitude_pp']=float(100*np.linalg.norm(beta[:2]))
                cross=coeff[0]*beta[1]-coeff[1]*beta[0]
                check['fundamental_phase_offset_cycles']=float(np.arctan2(cross,coeff[:2]@beta[:2])/(2*np.pi))
            for j,row in enumerate(group):
                def value(v):
                    return float(v) if np.isfinite(v) else ''
                tab.append(dict(source=target['source'],visit=row['visit'],detector=detector,epoch=label,
                                hours_from_discovery_origin=float(t[j]),radius_px=radius,flux=value(f[j,0,k]),
                                rate_error=value(e[j,0,k]),ensemble_gain=float(gain[j]),relative_flux=value(y[j]),
                                relative_error=value(err[j]),template=float(waveform[j])))
            checks[str(radius)]=check
        primary=checks['3.0']
        y,err,raw,controls,cs,gain=compare_flux(f[:,:,1],e[:,:,1])
        primary_controls=[]
        for column,j in zip(controls.T,cs):
            other=np.delete(cs,np.flatnonzero(cs==j))
            ref_value, _ = norm(f[:,other,1])
            stable=np.isfinite(ref_value).sum(axis=1)>=3
            if not stable.any():
                continue
            c=np.full(len(t),np.nan)
            c[stable]=column[stable]/np.nanmedian(ref_value[stable],axis=1)-1
            formal=e[:,j,1]/np.nanmedian(f[:,j,1])
            match=fixed_score(t, c, formal, waveform, nuisance, plan)
            if 'null' in match:
                primary_controls.append(match)
        key=f'{field}-{label}'
        model,support=reference_psf(frames,refs,key,log)
        localization=pixel_diagnostic(frames,xy+shifts,t,waveform,model,support,key)
        wings=(wing_sensitivity(frames,xy+shifts,t,waveform,matrix,odd,f[:,0,1],model,plan)
               if odd is not None and model is not None else None)
        results[label]=dict(detector=detector,visits=len(t),ignored_other_detector_visits=len(selected)-count,
                            results=checks,localization=localization,target_quality=target_quality(frames,xy+shifts),
                            posthoc_wing_sensitivity=wings,
                            comparison_waveforms=dict(evaluable=len(primary_controls),
                                raw_p_le_target=sum(r['null']['p'] <= primary['waveform']['null']['p']
                                    for r in primary_controls) if 'null' in primary['waveform'] else None),
                            minima=cycle_minima(t,y,target) if odd is not None else [])
        log('epoch_measured','succeeded',field=field,epoch=label,visits=len(t),primary=primary,
            localization=localization)
        print(field,label,'usable',primary['waveform']['n'],
              'adjusted p',primary['waveform'].get('null',{}).get('adjusted_p'),
              'centroid',localization.get('radius_px',localization['status']),flush=True)
    if tab:
        csv_output(OUT/f'{field}_light_curves.csv',tab,fields=list(tab[0]))
    return results


def measure(log):
    plan=sealed('freeze.json','preregistered')
    coverage=sealed('coverage.json','coverage_sealed')
    acq=sealed('cutouts.json','stamps_sealed')
    results={}
    for target in plan['target_list']:
        field=target['field']
        rows=[r for r in acq[field] if r['status']=='verified']
        if set(target['used']) & {r['visit'] for r in rows}:
            raise ValueError('Target holdout includes search visits')
        results[field]=analyze(target,rows,coverage[field]['origin'],plan,log)
    seal('measurements.json','measurement_sealed',results,log)


def catalogs(log):
    import roman_lmc_source_820_catalogs as cat
    from xml.etree.ElementTree import ParseError
    import requests
    plan=sealed('freeze.json','preregistered')
    if (OUT/'catalogs.json').is_file():
        sealed('catalogs.json','catalogs_sealed')
        log('catalogs_checkpoint_reused','succeeded',sha256=sha(OUT/'catalogs.json'))
        return
    out={}
    cat.CONTEXT=5.
    for target in plan['target_list']:
        field=target['field']
        row=dict(patch=field,source=target['source'],ra_deg=target['sky'][0],dec_deg=target['sky'][1])
        cat.RECEIPTS=OUT/'catalog_receipts'/field
        cat.RECEIPTS.mkdir(parents=True,exist_ok=True)
        calls={'ogle':lambda:cat.ogle_tap(row),'gaia_dr3':lambda:cat.gaia(row),
               'simbad':lambda:dict(matches=tap_cone(SIMBAD[::-1], 'basic AS a', 'a.main_id,a.ra,a.dec,a.otype',
                                         'a.ra,a.dec',row,cat.RECEIPTS,'simbad',radius=5.)),
               **{k:(lambda k=k,t=t:cat.vizier_cone(k,t,row)) for k,t in cat.VIZIER_TABLES.items()}}
        def request(k):
            try:
                return k,dict(status='queried',**calls[k]())
            except (ValueError,KeyError,RuntimeError,requests.RequestException,ParseError) as e:
                return k,dict(status='unresolved',error=str(e)[:300])
        with ThreadPoolExecutor(max_workers=3) as pool:
            out[field]=dict(pool.map(request,calls))
        for name,result in out[field].items():
            log('catalog','succeeded',field=field,service=name,query_status=result['status'],
                n=len(result.get('matches',[])))
    seal('catalogs.json','catalogs_sealed',out,log)


def summarize_catalogs(queries, candidate):
    from roman_lmc_source_820_catalogs import periods
    full = []
    gaia = queries.get('gaia_dr3', {}).get('metadata', {})
    for name,result in queries.items():
        for item in result.get('matches',[]):
            fields=item.get('columns',item)
            identifiers=('object_id','source_id','main_id','Name','OID','OGLE','OGLEID','EROS-ID','SrcID')
            tag=next((fields[k] for k in identifiers if fields.get(k)),None)
            kind=(item.get('otype') or '').strip()
            if name=='gaia_dr3':
                variable=bool(item.get('vari_summary_id') or item.get('phot_variable_flag')=='VARIABLE')
            elif name=='simbad':
                variable=kind in {'V*','LP*','EB*','RR*','dS*','EclBin','PulsV*','RRLyr','delSct'}
            else:
                variable=name!='vista_vmc'
            ps=[24.*x for x in periods(item,gaia if name=='gaia_dr3' else {})]
            period=candidate['period_h']
            # Compare in frequency over the 21.21 h late span and report the input periods verbatim.
            agree=any(abs(1./q-1./p)<=.5/21.21 for q in ps for p in (period,2.*period))
            full.append(dict(service=name, identifier=tag, separation_arcsec=item['separation_arcsec'],
                             variable_record=variable, period_or_2p_match=agree, published_period_hours=ps))
    full.sort(key=lambda r: r['separation_arcsec'])
    return dict(queried=[k for k,v in queries.items() if v['status']=='queried'],
                unresolved=[k for k,v in queries.items() if v['status']!='queried'],
                gaia_subtables={k:v['status'] for k,v in gaia.items()}, matches=full)


def prepare_receipts(log):
    import csv
    import sqlite3
    from contextlib import closing
    import roman_verification_followup as follow
    from roman_verification_archive import IMAGE
    from expanded_sample import write_json
    frozen=sealed('freeze.json','preregistered')
    data=sealed('measurements.json','measurement_sealed')
    catalogs=sealed('catalogs.json','catalogs_sealed')
    pixels=sealed('cutouts.json','stamps_sealed')
    with closing(sqlite3.connect((OUT/'progress.sqlite3').resolve().as_uri()+'?mode=ro',uri=True)) as db:
        integrity=(db.execute('PRAGMA integrity_check').fetchall()==[('ok',)]
                   and not db.execute('PRAGMA foreign_key_check').fetchall())
    with (OUT/'measure_resources.csv').open() as f:
        peak=max(float(r['memory_bytes']) for r in csv.DictReader(f)) / 2**20
    for target in frozen['target_list']:
        field=target['field']
        native_path=OUT/'WFI04_native_stress.json'
        update=field=='WFI04' and native_path.is_file()
        suffix='-gate-input-native' if update else '-gate-input'
        dest=OUT/f'{field}{suffix}'
        if dest.is_dir():
            continue
        good=[r['visit'] for r in pixels[field] if r['status']=='verified']
        if not good or field not in data:
            raise ValueError('Missing measured holdout evidence')
        cat=summarize_catalogs(catalogs[field],target)
        order=(follow.S0,follow.S1,follow.S2,follow.S3,follow.S4,follow.S5,follow.S6)
        reasons=[
            'The screen used official UTC exposure starts. A target-specific barycentric clock and persistence history are pending.',
            'Predeclared held-out scores are archived. A barycentric period and amplitude fit with propagated errors is pending.',
            'Difference-image screen is exploratory. Native-pixel target and neighbor leakage limits are pending.',
            'Correlated-noise and alias propagation are outside the fixed-waveform screen.',
            'No forced multiband photometry was measured for this run.',
            'The cone screen provides candidate context. Unambiguous counterpart assignment and full novelty vetting are pending.',
        ]
        provenance=dict(status='PASS',docker_image_digest=IMAGE,network_disabled=network_disabled(),cpu_limit=1.5,
                        memory_limit_gib=2,peak_memory_mib=peak,sqlite_integrity_ok=integrity,
                        archived_files_verified=len(good),discovery_visit_ids=target['used'],holdout_visit_ids=good)
        stages={order[0]:provenance}
        stages.update({k:dict(status='UNAVAILABLE',reason=reason) for k,reason in zip(order[1:],reasons)})
        dest.mkdir()
        plan=dict(schema_version='2026.2',policy_revision='2026.2.1',
                  candidate_id=f'{field}-{target["source"]}',key_color_filters=['F106','F213'],
                  icrs_coords=dict(ra_deg=target['sky'][0],dec_deg=target['sky'][1],epoch_year=2026.9))
        write_json(dest/'run.json',plan)
        science=dict(holdout=data[field],catalogs=cat,inputs={name:sha(OUT/name) for name in (
            'freeze.json','measurements.json','catalogs.json','cutouts.json','coverage.json')})
        if update:
            science['native_stress']=sealed(native_path.name,'native_stress_sealed')
            science['inputs'][native_path.name]=sha(native_path)
        write_json(dest/'science.json',science)
        follow.write_staged_input(dest,stages)
        log('gate_input','succeeded',field=field,path=dest.name,sha256=sha(dest/'SHA256SUMS'))
