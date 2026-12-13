"""Compare positive and negative pulse screens with alternate extraction and scene diagnostics."""
from pathlib import Path
import json
import numpy as np
from roman_lmc_confirmation import archived
from roman_lmc_class_io import write_json
from roman_lmc_class_review import load, OUT


def flare_check(record):
    events = [r for r in load('long.json') if r['field']=='WFI09' and r['kind'] in ('flare','reverse')]
    out=[]
    with np.load(OUT/'long-WFI09.npz') as inp:
        visits=inp['visit']
    for role in ('develop','holdout'):
        with np.load(archived(Path(f'/followup/{role}_flux.npz'))) as f:
            assert np.array_equal(f['visits'],visits)
            sources=list(f['source'])
            features,rates,arms=f['features'],f['rates'],list(f['arms'])
        for r in events:
            if r['source'] not in sources:
                continue
            i=sources.index(r['source'])
            a,b=r['start'],r['end']
            core=np.arange(a,b)
            side=np.r_[a-5:a,b:b+5]
            assert r['visit']==visits[a]
            metrics={}
            for name,v in [(k,rates[j,:,0,i]) for j,k in enumerate(arms)]+[('target',features[:,i,6]),('neighbor',features[:,i,7])]:
                baseline=np.nanmedian(v[side])
                target=baseline if name!='neighbor' else np.nanmedian(features[side,i,6])
                if not target>0 or np.isfinite(v[core]).sum()<2 or np.isfinite(v[side]).sum()<5:
                    continue
                excess=(v[core]-baseline)/target
                noise=1.4826*np.nanmedian(abs(v[side]-baseline))/target
                metrics[name]=dict(mean=float(np.nanmean(excess)),noise=float(noise),
                                   changes=[float(e) if np.isfinite(e) else None for e in excess])
            offset=features[:,i,2:4]
            shift=np.linalg.norm(np.nanmedian(offset[core],axis=0)-np.nanmedian(offset[side],axis=0))
            out.append(dict(source=r['source'],visit=r['visit'],kind=r['kind'],role=role,score=r['score'],
                            original_peak=r['relative_peak'],channel=metrics,shift=float(shift) if np.isfinite(shift) else None))
    assert len(out)==len(events)
    write_json(OUT/'flare_check.json',out)
    record('flare_alternate_extraction','succeeded',screened=len(out),target_fit=sum('target' in x['channel'] for x in out))


def pulse_pixels(record):
    """Compare all bright-cohort WFI09 pulses against a fitted neighbor and sky plane."""
    from collections import defaultdict
    from roman_dense_cutouts import sha
    from roman_lmc_microstamps_science import frame_for
    from roman_lmc_followup_pixels import local_fit
    from roman_lmc_studentized_holdout import HEADERS, model_arrays, project
    from roman_lmc_detector_replay import measure_aperture

    lock=json.loads(archived(Path('/original/holdout_freeze.json')).read_text())
    receipts=json.loads(archived(Path('/original/holdout_acquisition.json')).read_text())['results']
    models=model_arrays()
    events=[r for r in load('long.json') if r['field']=='WFI09' and r['kind'] in ('flare','reverse')]
    tasks=defaultdict(list)
    for k,r in enumerate(events):
        a,b=r['start'],r['end']
        r['samples']=[]
        i=next(i for i,s in enumerate(lock['stars']) if s['source']==r['source'])
        for j in range(a-5,b+5):
            tasks[j].append((k,i))
    for num,(j,entries) in enumerate(sorted(tasks.items())):
        row,receipt=lock['visits'][j],receipts[j]
        v=row['visit']
        path=Path('/native')/f'{v}.npz'
        if v!=receipt['visit'] or sha(path)!=receipt['sha256']:
            raise ValueError(f'WFI09 receipt mismatch {v}')
        indices=[i for k,i in entries]
        with np.load(path) as f:
            frames={key:f[key][indices] for key in ('data','err','dq','origins')}
        for h,(k,i) in enumerate(entries):
            point=lock['stars'][i]
            xy=project(HEADERS/f'{v}.asdf',row,np.array(point['sky_deg']))-frames['origins'][h]
            if not np.isfinite(xy).all() or np.max(abs(xy[0]-16))>1:
                continue
            frame=frame_for(frames,h)
            yy,xx=np.indices(frame[0].shape)
            bad=bool(np.any(frame[3][np.hypot(xx-xy[0,0],yy-xy[0,1])<=2.]))
            fit=local_fit(frame,xy,models[point['patch']])
            if bad or fit is None:
                continue
            shift,tar,neighbor=fit
            small,large=[measure_aperture(frame,xy[0]+shift,radius)[0] for radius in (2.5,3.5)]
            if not np.isfinite([small,large,tar,neighbor]).all():
                continue
            r=events[k]
            r['samples'].append(dict(index=j,visit=v,core=r['start']<=j<r['end'],
                                flux=[small,large,tar,neighbor],shift=shift.tolist()))
        if (num+1)%50==0:
            record('pulse_remeasure','succeeded',visited=num+1)
    for r in events:
        win=[s for s in r['samples'] if s['core']]
        side=[s for s in r['samples'] if not s['core']]
        r.update(n=len(win),baseline=len(side),support=False)
        if len(win)>=3 and len(side)>=6:
            f,b=[np.array([s['flux'] for s in group]) for group in (win,side)]
            center=np.median(b,axis=0)
            if np.min(center[:3])<=0:
                continue
            norm=center.copy()
            norm[-1]=norm[2]
            amp=(f-center)/norm
            noise=1.4826*np.median(abs(b-center),axis=0)/norm
            dz=np.linalg.norm(np.median([s['shift'] for s in win],axis=0)-np.median([s['shift'] for s in side],axis=0))
            sign=1 if r['kind']=='flare' else -1
            z=sign*amp[:,2]/max(.001,noise[2],r['noise'])
            delta=sign*np.mean(amp,axis=0)
            ok=(np.sum(z>2.5)>=3 and max(z)>=5 and dz<.45 and min(delta[:3])>0 and delta[2]>3*abs(delta[3]))
            r.update(support=bool(ok),delta=delta.tolist(),z=z.tolist(),offset=float(dz))
        print(r['source'],r['kind'],r['n'],r['baseline'],r.get('z'),r['support'])
    write_json(OUT/'pulse_pixels.json',events)
    record('native_long_pulse','succeeded',visits=len(tasks),events=len(events),passed=sum(r['support'] for r in events))
