"""Check the unmatched WFI09 end-of-window event on verified pixels."""
from pathlib import Path
import numpy as np
from photutils.psf import ImagePSF

from roman_lmc_class_io import write_json
from roman_lmc_confirmation import archived
from roman_lmc_discovery_search import catalog_matches
from roman_lmc_microstamps_science import frame_for
from roman_lmc_nonperiodic import ARCHIVE, write_csv
from roman_lmc_offcenter import inputs, load_pack, OUT
from roman_lmc_offline_differences import localize
from roman_lmc_studentized_holdout import project, HEADERS
from roman_verification_archive import read, sha, rows, CLOCK
from roman_visit_precision import aperture

SOURCE = 156699
RADII = (2.5,3.,3.5)


def vet(parent, log):
    summary = read(archived(parent/'summary.json'))
    alert, = [r for r in summary['event_passes'] if not r['ogle']]
    assert (alert['field'],alert['source'],alert['sign'])==('WFI09',SOURCE,-1)
    log('selected_unmatched','succeeded',source=SOURCE,script=sha(Path(__file__)))
    lock, receipts = inputs()
    index, = [j for j,s in enumerate(lock['stars']) if s['source']==SOURCE]
    star = lock['stars'][index]
    patch=star['patch']
    meta = read(archived(Path('/evidence',patch+'_extraction.json')))
    checkpoint=Path('/previous',patch+'_pixels.npz')
    assert sha(checkpoint)==meta['checkpoint_sha256']
    with np.load(checkpoint) as p:
        psfs = {k:ImagePSF(p[k],oversampling=4) for k in ('fitted','truth')}
        # Include detected nearby sources from the earlier disjoint patch,
        # even if excluded from the bright cohort's neighbor list.
        sky=p['sky'].T
        angular=np.linalg.norm((sky-alert['sky'])*[np.cos(np.deg2rad(alert['sky'][1])),1],axis=1)*3600
        close = np.flatnonzero((angular>.25)&(angular<=1.43))
        scene=np.vstack([alert['sky'],sky[close]])
        patch_ids=p['visit']
    with np.load(archived(ARCHIVE/'long-WFI09.npz')) as a:
        j, = np.flatnonzero(a['source']==SOURCE)
        t, visits, y, raw = [a[k] for k in ('t','visit','y','raw')]
        assert np.array_equal(a['sky'][j],alert['sky'])
        distance=np.linalg.norm((a['sky']-alert['sky'])*[np.cos(np.deg2rad(alert['sky'][1])),1],axis=1)*3600
    assert list(visits)==[v['visit'] for v in lock['visits']]
    assert not set(visits).intersection(patch_ids)
    clock={r['visit']:r['mid_utc'] for r in rows(archived(CLOCK/'clock.csv'))}
    center=alert['center_h']
    dt=t-center
    # Fixed guard from the existing nonperiodic screen. No re-selection on flux.
    guard=.7*alert['width_h']
    sides=[np.flatnonzero((dt<-guard)&np.isfinite(y[:,j]))[-14:],
           np.flatnonzero((dt>guard)&np.isfinite(y[:,j]))[:14]]
    before,after=sides
    assert min(map(len,sides))==14
    def delta(z):
        b,a=z[before],z[after]
        if min(np.isfinite(b).sum(),np.isfinite(a).sum())<9:
            return None
        return float((np.nanmedian(a)/np.nanmedian(b)-1)*100)
    comparison={}
    for typ,vals in [('raw',raw),('ensemble',y)]:
        shifts=np.array([delta(z+1) for z in vals.T],dtype=float)
        controls=np.flatnonzero(np.isfinite(shifts)&(distance>1.))
        nearest=controls[np.argsort(distance[controls])[:20]]
        comparison[typ]=dict(target_pp=shifts[j],comparisons=len(controls),
            median_control_pp=np.median(shifts[controls]),nearby20_median_pp=np.median(shifts[nearest]),
            as_negative=int((shifts[controls]<=shifts[j]).sum()))
    stamps={}
    centers=np.full((len(t),len(scene),2),np.nan)
    aperture_flux=np.full((len(t),len(RADII)),np.nan)
    base=np.full((len(t),2),np.nan)
    time_rows=[]
    for i in np.flatnonzero(dt>=-1.8):
        row=lock['visits'][i]
        pack=load_pack(row,receipts[i])
        stamps[i]=tuple(pack[k][index].astype(float) if k in ('data','err') else pack[k][index].copy()
                        for k in ('data','err','dq','origins'))
        centers[i]=project(HEADERS/(row['visit']+'.asdf'),row,scene)
        xy=centers[i,0]-pack['origins'][index]
        frame=frame_for(pack,index)
        frame=(frame[0].astype(float),frame[1].astype(float),*frame[2:])
        for h,radius in enumerate(RADII):
            diag={}
            aperture_flux[i,h]=aperture(frame,xy,psfs['fitted'],radius,diagnostics=diag)[0]
            if radius==3. and diag:
                base[i]=diag['gross_flux'],diag['sky_subtraction']
        time_rows.append(dict(visit=visits[i],utc=clock[visits[i]],offset_h=dt[i],
                              flux_relative=y[i,j],raw_relative=raw[i,j],group='before' if i in before
                              else 'after' if i in after else 'other',**{f'r{r}':a for r,a in zip(RADII,aperture_flux[i])}))
    write_csv(OUT/'window.csv',[{k:'' if isinstance(v,float) and not np.isfinite(v) else v for k,v in r.items()} for r in time_rows])
    apertures={str(r):dict(delta_pct=delta(z),support=[int(np.isfinite(z[g]).sum()) for g in sides])
               for r,z in zip(RADII,aperture_flux.T)}
    base_scale=np.nanmedian(aperture_flux[before,1])
    sky_delta=100*(np.nanmedian(base[after,1])-np.nanmedian(base[before,1]))/base_scale
    log('aperture_replay','succeeded',packs=len(stamps),radii=apertures)
    pixel={}
    for key,psf in psfs.items():
        result,stamp=localize(stamps,after,before,-1,dict(centers=centers,factor=np.ones(len(t))),
                             0,list(range(1,len(scene))),psf,audit_pixels=True)
        pixel[key]=result
        if stamp is not None:
            np.savez_compressed(OUT/f'{key}.npz',**stamp)
        log('pixel_localization','succeeded',model=key,result=result['status'])
    target=dict(source=SOURCE,ra_deg=alert['sky'][0],dec_deg=alert['sky'][1])
    cats=catalog_matches([target],Path('/evidence'),patch,reuse_cones=True)[SOURCE]
    report=dict(source=SOURCE,sky=alert['sky'],scene=scene,neighbor_patch_ids=close,apertures=apertures,
                comparison=comparison,sky_change_pct_of_target=sky_delta,pixels=pixel,catalogs=cats,
                center_nearest_utc=clock[visits[np.argmin(abs(dt))]],end_utc=clock[visits[-1]],
                end_offset_h=dt[-1],end_ten_median_pct=np.nanmedian(y[-10:,j])*100)
    write_json(OUT/'followup.json',report)
    log('followup','succeeded',catalog_hits=len(cats['matches']),verdict='exploratory_only')


def diagnose(parent,log):
    """Test a pre-event-only pixel-phase model and plot the final observing window."""
    from roman_lmc_phase_test import phase_fields
    report=read(archived(parent/'followup.json'))
    assert report['source']==SOURCE
    window=rows(archived(parent/'window.csv'))
    lock,_=inputs()
    index, = [j for j,s in enumerate(lock['stars']) if s['source']==SOURCE]
    with np.load(archived(Path('/original/holdout_geometry.npz'))) as g:
        centers=g['centers'][:,index]
    with np.load(archived(ARCHIVE/'long-WFI09.npz')) as a:
        j, = np.flatnonzero(a['source']==SOURCE)
        t,visits,y,sky,sources=[a[k] for k in ('t','visit','y','sky','source')]
        assert list(visits)==[v['visit'] for v in lock['visits']]
    t=t-t[-1]+report['end_offset_h']
    before,after=[np.flatnonzero(np.isin(visits,[r['visit'] for r in window if r['group']==label]))
                  for label in ('before','after')]
    assert len(before)==len(after)==14
    target=y[:,j]
    train=np.isfinite(target)&(t<-1.0)
    design=np.column_stack([np.ones(len(t)),phase_fields(centers%1,1)])
    coeff,_,rank,_=np.linalg.lstsq(design[train],target[train],rcond=None)
    assert rank==design.shape[1]
    prediction=design@coeff
    residual=target-prediction
    def shift(z):
        return 100*(np.nanmedian(z[after],axis=0)-np.nanmedian(z[before],axis=0))
    shifts=shift(y)
    compare=(np.isfinite(y[before]).sum(0)>=9)&(np.isfinite(y[after]).sum(0)>=9)
    compare[j]=False
    extreme=sources[compare&(shifts<=shifts[j])]
    distance=np.linalg.norm((sky-report['sky'])*[np.cos(np.deg2rad(report['sky'][1])),1],axis=1)
    nearby=np.argsort(np.where(compare,distance,np.inf))[:20]
    common=np.nanmedian(y[:,nearby],axis=1)
    usable=after[np.isfinite(residual[after])]
    deletions=[float(100*(np.median(np.delete(residual[usable],k))-np.median(residual[before])))
               for k in range(len(usable))]
    metrics=dict(train_visits=int(train.sum()),raw_ensemble_delta_pp=shift(target),predicted_phase_delta_pp=shift(prediction),
                 residual_delta_pp=shift(residual),post_leave_one_out_range_pp=[min(deletions),max(deletions)],
                 equally_negative_sources=extreme,nearby20= sources[nearby],
                 nearby20_curve_delta_pp=shift(common),control_count=int(compare.sum()))
    write_json(OUT/'diagnostics.json',metrics)
    log('phase_test','succeeded',training=int(train.sum()),held_out_end_hours=1.,
        residual_delta_pp=float(shift(residual)),script=sha(Path(__file__)))
    svg=['<svg width="1000" height="655" viewBox="0 0 1000 655" xmlns="http://www.w3.org/2000/svg" role="img">',
         '<title>WFI09-156699 dims at the end of the F146 sequence</title>',
         '<rect width="1000" height="655" fill="#f5f8fc"/>',
         '<g font-family="Arial,sans-serif" fill="#183047" font-size="15">',
         '<text x="38" y="43" font-size="25" font-weight="bold">WFI09-156699  /  Roman F146</text>',
         '<text x="38" y="72">Relative flux (%) · Reference time is the fitted transition near 19:35 UTC on 30 November 2026</text>']
    for x,color,label in [(45,'#18517e','Aperture photometry'),(296,'#b84a19','Pixel-phase corrected'),(568,'#07856c','Median of 20 nearby comparison stars')]:
        svg.append(f'<circle cx="{x}" cy="100" r="5" fill="{color}"/><text x="{x+13}" y="105">{label}</text>')
    for top,start,end,step,title in [(172,-21,1.2,3,'Full sequence · 438 scheduled visits'),
                                     (430,-1.8,1.05,.5,'Final window · no observed return to baseline')]:
        svg.append(f'<text x="38" y="{top-17}" font-size="17" font-weight="bold">{title}</text>')
        svg.append(f'<rect x="80" y="{top}" width="880" height="180" fill="white"/>')
        def x_pos(h):
            return 80+880*(h-start)/(end-start)
        good=(t>=start)&(t<=end)
        bound=max(5.,np.ceil(np.nanmax(abs(target[good]))*100),np.ceil(np.nanmax(abs(residual[good]))*100))
        for v in (-bound,0,bound):
            pos=top+90-85*v/bound
            svg.append(f'<path d="M80 {pos}h880" stroke="#d6e1ec"/><text x="66" y="{pos+5}" text-anchor="end">{v:g}</text>')
        for h in np.arange(np.ceil(start/step)*step,end,step):
            svg.append(f'<text x="{x_pos(h):.2f}" y="{top+201}" text-anchor="middle">{h:g}</text>')
        svg.append(f'<path d="M{x_pos(0):.2f} {top}v180" stroke="#a2491e" stroke-dasharray="5 4"/>')
        for series,style in [(target,'r="3" fill="#18517e" opacity=".73"'),
                             (common,'r="2.6" fill="#07856c"'),
                             (residual,'r="5" fill="none" stroke="#b84a19"')]:
            if top==172 and series is not target:
                continue
            for h,v in zip(t[good],series[good]):
                if np.isfinite(v):
                    svg.append(f'<circle cx="{x_pos(h):.2f}" cy="{top+90-8500*v/bound:.2f}" {style}/>')
    svg.append('<text x="520" y="649" text-anchor="middle">Hours from transition</text></g></svg>')
    (OUT/'WFI09-156699.svg').write_text('\n'.join(svg)+'\n')
