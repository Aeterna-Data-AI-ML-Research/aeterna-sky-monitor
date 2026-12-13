"""Apply the established two empirical PSFs to frozen Sprint A candidates."""
from collections import defaultdict
from pathlib import Path

import numpy as np
from photutils.psf import ImagePSF
from scipy.spatial import cKDTree

from roman_dense_cutouts import sha
from roman_lmc_class_io import write_json
from roman_lmc_class_ingest import A2, A3
from roman_lmc_class_scoring import fit_sines
from roman_lmc_class_v2_stages import Archive, read
from roman_lmc_confirmation import archived, crop_stamp
from roman_lmc_discovery_pixels import inputs, load, qualify, save_npz
from roman_lmc_offline_differences import localize
from roman_lmc_stellar_search import OUT, DATA, METADATA, PREVIOUS, EVIDENCE
from roman_lmc_class_search import PATCH


def supports(a, row, patch_visits):
    t,v,y,arms = a.curve(row['index'])
    t=t-t[0]
    holdout=arms==1
    t,y,v=t[holdout],y[holdout],a.arrays['visits'][v[holdout]]
    p = row['result']
    if row['kind']=='periodic':
        if A3 and p['heldout_phase_free']:
            from roman_lmc_class_a3_pixels import phase_groups
            high,low,_=phase_groups(t,y,v,patch_visits,p['period_h'])
            return high,low,1
        keep = np.array([i for i,visit in enumerate(v) if visit in patch_visits],dtype=int)
        if p['heldout_phase_free']:
            _,cos,sin=fit_sines(t,y,np.array([1/p['period_h']]))
            cos,sin=cos[0],sin[0]
        else:
            cos,sin=p['cos_coef'],p['sin_coef']
        angle=2*np.pi*t[keep]/p['period_h']
        signal=cos*np.cos(angle)+sin*np.sin(angle)
        order=keep[np.argsort(signal,kind='stable')]
        n=min(12,len(order)//3)
        if n==0:
            return [],[],1
        return v[order[-n:]].tolist(),v[order[:n]].tolist(),1
    if row['kind']=='dip':
        p=p['holdout']
    start,stop=p['start'],p['stop']
    event=v[start:stop]
    reference=np.r_[v[max(0,start-5):start],v[stop:stop+5]]
    return [i for i in event if i in patch_visits],[i for i in reference if i in patch_visits], \
        1 if row['kind']=='flare' else -1


def load_patch(patch, log):
    metadata = read_path(archived(EVIDENCE/f'{patch}_extraction.json'))
    path = PREVIOUS/f'{patch}_pixels.npz'
    manifest,rows,paths,model_type = inputs(DATA,METADATA,patch)
    if sha(path)!=metadata['checkpoint_sha256'] or sha(manifest)!=metadata['manifest_sha256']:
        raise ValueError(f'The native pixel archive for {patch} changed')
    with np.load(path) as f:
        # Keep the exact original two PSFs and difference-imaging inputs.
        v = {k:f[k] for k in ('xy','sky','centers','brightness','fitted','truth','factor','visit','time')}
    if list(v['visit'])!=[r['visit'] for r in rows]:
        raise ValueError(f'{patch} exposure order changed')
    if A3 and patch=='wfi01-cadence':
        from roman_lmc_class_a3_pixels import supported_epsf
        original_cores=[np.unravel_index(np.argmax(v[k]),v[k].shape) for k in ('fitted','truth')]
        trained = qualify(paths,rows,model_type,v['time'],log,psf_builder=supported_epsf,verify_training=True)
        if trained['ref_visit']!=metadata['reference_visit']:
            raise ValueError('WFI01 PSF repair selected a different reference visit')
        for arm in ('fitted','truth'):
            v[arm]=trained[arm].data
        save_npz(OUT/f'{patch}_psf_support.npz',fitted=v['fitted'],truth=v['truth'])
        log('epsf_training_support_repair','succeeded',patch=patch,
            old_peak_grid=[list(map(int,p)) for p in original_cores],
            new_peak_grid=[list(map(int,np.unravel_index(np.argmax(v[k]),v[k].shape))) for k in ('fitted','truth')],
            reference_visit=trained['ref_visit'])
    return v,rows,paths,model_type


def read_path(path):
    import json
    return json.loads(path.read_text())


def vet(log):
    a=Archive()
    fields={p:load_patch(p,log) for p in PATCH}
    field_visits={p:set(field[0]['visit']) for p,field in fields.items()}
    aliases=defaultdict(list)
    for row in a.maps:
        if row['field'] in fields:
            aliases[row['star_uid']].append((row['field'],int(row['source'])))
    alerts=[]
    for row in read('holdout_scores.json'):
        for kind in ('periodic','dip','flare'):
            result=row.get(kind)
            if not result or not result['passed']:
                continue
            base = dict(index=row['index'],star_uid=row['star_uid'],kind=kind,result=result)
            choices=[]
            for patch,source in aliases[row['star_uid']]:
                high,low,direction=supports(a,base,field_visits[patch])
                if min(len(high),len(low))>=3:
                    choices.append(dict(patch=patch,source=source,high=high,low=low,direction=direction))
            base['disposition']='no_comparable_native_coverage'
            if choices:
                best = min(choices,key=lambda r:(-min(len(r['high']),len(r['low'])),r['patch'],r['source']))
                base.update(**best,disposition='eligible_for_pixel_budget')
            alerts.append(base)
    destination=OUT/'stamps'
    destination.mkdir()
    for patch, (v,rows,paths,model_type) in fields.items():
        epoch={visit:i for i,visit in enumerate(v['visit'])}
        jobs=defaultdict(set)
        queue=[]
        for kind in ('periodic','dip','flare'):
            eligible=[r for r in alerts if r['kind']==kind and r.get('patch')==patch]
            eligible.sort(key=lambda r:(-r['result']['score'],r['star_uid']))
            tested=eligible if A2 else eligible[:10]
            for r in tested:
                r['disposition']='tested'
                r['high_index'],r['low_index']=([epoch[i] for i in r[k]] for k in ('high','low'))
                for frame in r['high_index']+r['low_index']:
                    jobs[frame].add(r['source'])
                queue.append(r)
            for r in eligible[len(tested):]:
                r['disposition']='outside_pixel_budget'
        stamps=defaultdict(dict)
        for frame, targets in sorted(jobs.items()):
            if sha(paths[frame])!=rows[frame]['cutout_sha256']:
                raise ValueError(f'Native cutoff checksum changed: {paths[frame]}')
            image,_,origin=load(paths[frame],rows[frame],model_type)
            for source in targets:
                xy=v['centers'][frame,source]-origin
                if np.isfinite(xy).all() and (stamp:=crop_stamp(image,xy)) is not None:
                    stamps[source][frame]=(*stamp[:3],stamp[3]+origin)
        tree=cKDTree(v['xy'])
        for name in ('fitted','truth'):
            psf=ImagePSF(v[name],oversampling=4)
            for r in queue:
                j=r['source']
                neighbors=sorted((k for k in tree.query_ball_point(v['xy'][j],9)
                                  if k!=j and v['brightness'][k]>.015*v['brightness'][j]),
                                 key=lambda k:-v['brightness'][k])[:5]
                diagnostic, difference=localize(stamps[j],r['high_index'],r['low_index'],r['direction'],
                                                 v,j,neighbors,psf,audit_pixels=A3)
                if A3:
                    for audit in diagnostic.get('visit_masks',[]):
                        audit['visit']=str(v['visit'][audit.pop('index')])
                r[name]=diagnostic
                if name=='fitted' and difference is not None:
                    save_npz(destination/f"{r['star_uid']}-{r['kind']}.npz",**difference)
        for r in queue:
            r['two_psf_passed']=all(r[k]['status']=='target_supported' for k in ('fitted','truth'))
        log('two_epsf_localization','succeeded',patch=patch, tested=len(queue), frames=len(jobs),
            two_psf_passes=sum(r['two_psf_passed'] for r in queue))
    if A2:
        from roman_lmc_class_a2_pixels import vet_microstamps
        vet_microstamps(a, alerts, fields, supports, destination, log)
    if A3:
        from roman_lmc_class_a3_pixels import phase_groups
        for r in alerts:
            if r['kind']=='periodic' and r['result']['heldout_phase_free'] and r['disposition']=='tested':
                t,v,y,arms=a.curve(r['index'])
                held=arms==1
                coverage=set(r['high']+r['low'])
                _,_,phases=phase_groups(t[held]-t[0],y[held],a.arrays['visits'][v[held]],coverage,r['result']['period_h'])
                r['phase_alignment']=phases
    write_json(OUT/'pixel_vetting.json',alerts)
