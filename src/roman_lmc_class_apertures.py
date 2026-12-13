"""Test preselected periods and dip windows with independent aperture operators on the same pixels."""
from pathlib import Path
import json
import asdf
import numpy as np

from roman_lmc_class_io import write_json
from roman_dense_cutouts import sha
from roman_lmc_confirmation import archived
from roman_lmc_detector_replay import measure_aperture
from roman_lmc_discovery_pixels import save_npz
from roman_lmc_microstamps_science import frame_for, reference_shift
from roman_lmc_studentized_holdout import HEADERS, project
from roman_lmc_stellar_search import OUT


def aperture_check(record):
    from roman_lmc_class_review import load
    targets={'WFI05':[83636],'WFI04':[58529],'WFI02':[63244],
             'WFI09':[180283,205451,243430,200137,198776,169113]}
    report=[]
    for field,ids in targets.items():
        with np.load(OUT/f'long-{field}.npz') as f:
            visits,t,y,sources=[f[k] for k in ('visit','t','y','source')]
        candidates=[r for r in load('long.json') if r['field']==field and r['source'] in ids
                    and r['kind'] in ('dip','periodic','flare')]
        # Uniform subsampling keeps the follow-up independent of the observed brightness.
        sample=set(np.linspace(0,len(t)-1,120,dtype=int))
        for r in candidates:
            if r['kind']=='flare' or (r['kind']=='dip' and r['score']>4):
                sample.update(range(r['start']-5,r['end']+5))
        sample=sorted(sample)
        if field=='WFI09':
            lock=json.loads(archived(Path('/original/holdout_freeze.json')).read_text())
            acq=json.loads(archived(Path('/original/holdout_acquisition.json')).read_text())
            positions=[next(i for i,x in enumerate(lock['stars']) if x['source']==s) for s in ids]
            sky=np.array([lock['stars'][i]['sky_deg'][0] for i in positions])
        else:
            base=Path('/sweep') if field=='WFI02' else Path('/vet')
            lines=(base/('RUN_SHA256SUMS' if field=='WFI02' else 'SHA256SUMS')).read_text().splitlines()
            digests={p:h for h,p in [line.split('  ',1) for line in lines]}
            def checked(path):
                key=f'detectors/{field}/'+path
                if sha(base/key)!=digests[key]:
                    raise ValueError(f'Changed archive {key}')
                return base/key
            lock=json.loads(checked('cohort_freeze.json').read_text())
            sky=np.array([next(x['sky_deg'][0] for x in lock['targets'] if x['source']==s) for s in ids])
        data=np.full((len(t),len(ids),7),np.nan)
        for num,j in enumerate(sample):
            v=visits[j]
            if field=='WFI09':
                row,receipt=lock['visits'][j],acq['results'][j]
                path=Path('/native')/f'{v}.npz'
                if row['visit']!=v or receipt['visit']!=v or sha(path)!=receipt['sha256']:
                    raise ValueError(f'Bad WFI09 pack {v}')
                xy=project(HEADERS/f'{v}.asdf',row,sky)
            else:
                path=checked(f'results/retained/{v}.npz')
                with asdf.open(checked(f'headers/{v}.asdf'),lazy_load=True) as f:
                    meta=f['roman']['meta']
                    if str(meta['observation']['visit_id'])!=v or str(meta['instrument']['detector'])!=field:
                        raise ValueError('Wrong exposure')
                    xy=np.asarray(meta['wcs'].invert(*sky.T,with_bounding_box=False)).T
            with np.load(path) as f:
                if field!='WFI09':
                    positions=[list(f['source']).index(x) for x in ids]
                frames={k:f[k][positions] for k in ('data','err','dq','origins')}
            for i,center in enumerate(xy-frames['origins']):
                if not np.isfinite(center).all() or np.max(abs(center-16.))>1.:
                    continue
                frame=frame_for(frames,i)
                shift=reference_shift(frame,center)
                data[j,i,:2]=[measure_aperture(frame,center,a)[0] for a in (2.5,3.5)]
                if shift is not None:
                    data[j,i,2]=measure_aperture(frame,center+shift,3.)[0]
                    data[j,i,3:5]=shift
                data[j,i,5:7]=center-np.rint(center)
            if (num+1)%60==0:
                record('sample_native','succeeded',field=field,n=num+1)
        save_npz(OUT/f'aperture-{field}.npz',source=ids,data=data,t=t,visit=visits)
        for r in candidates:
            i=ids.index(r['source'])
            values=data[:,i]
            primary=y[:,r['i']]
            assert r['source']==sources[r['i']]
            diag=[]
            for flux in values[:,:3].T:
                mask=np.isfinite(flux)&np.isfinite(primary)
                if mask.sum()<30:
                    diag.append(None)
                    continue
                val=flux/np.nanmedian(flux)-1
                d=dict(n=int(mask.sum()),correlation=float(np.corrcoef(val[mask],primary[mask])[0,1]))
                if r['kind']=='periodic':
                    p=r['period']
                    angle=2*np.pi*t[mask]/p
                    design=np.column_stack([np.ones(len(angle)),np.sin(angle),np.cos(angle)])
                    beta=np.linalg.lstsq(design,val[mask],rcond=None)[0]
                    ref=np.linalg.lstsq(design,primary[mask],rcond=None)[0]
                    residual=val[mask]-design@beta
                    covariance=np.linalg.inv(design.T@design)*np.var(residual,ddof=3)
                    unit=ref[1:]/np.linalg.norm(ref[1:])
                    d.update(amp=float(np.linalg.norm(beta[1:])),projection=float(beta[1:]@unit),
                             err=float(np.sqrt(unit@covariance[1:,1:]@unit)))
                else:
                    core=val[r['start']:r['end']]
                    outer=np.r_[val[r['start']-5:r['start']],val[r['end']:r['end']+5]]
                    if np.isfinite(core).sum()>=2 and np.isfinite(outer).sum()>=4:
                        d.update(contrast=float(np.nanmean(core)-np.nanmean(outer)))
                diag.append(d)
            record_info=dict(field=field,source=r['source'],kind=r['kind'],diagnostics=diag)
            report.append(record_info)
            if r['kind']=='periodic' or r['score']>=4 or r['source']==198776:
                print(record_info,flush=True)
        write_json(OUT/'native_apertures.json',report)
        record('multi_aperture','succeeded',field=field,stars=ids,verified_visits=len(sample))
