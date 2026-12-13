"""Native-pixel vetoes for ranked Roman variability alerts."""
from collections import defaultdict
from pathlib import Path
import numpy as np
from photutils.psf import ImagePSF
from scipy.spatial import cKDTree

from roman_lmc_class_io import write_json
from roman_dense_cutouts import sha
from roman_lmc_confirmation import archived, crop_stamp
from roman_lmc_discovery_pixels import inputs, load, save_npz
from roman_lmc_discovery_search import persistence_proxy
from roman_lmc_offline_differences import localize


def choose(queue):
    picked = {}
    for kind in ('periodic','dip','flare'):
        group = [r for r in queue if r['kind']==kind]
        emphasized = [r for r in group if r['crowd']<1. and r['score']>=3.5]
        if kind=='periodic':
            emphasized += [r for r in group if r['period']<=2.7 and r['score']>=4.]
        if kind=='dip':
            emphasized += [r for r in group if r.get('includes_dip') and
                           sum(z>3 for z in r['box_events'])>=2]
        for r in group[:10]+emphasized[:12]:
            picked[(kind,r['source'])]=r
    return list(picked.values())


def selection(r,t,y):
    valid = np.flatnonzero(np.isfinite(y))
    if r['kind']=='periodic':
        theta = 2*np.pi*t/r['period']-r['phi']
        if r['field']=='wfi01-cadence':
            theta[t>20]+=r['phi']-r['phi2']
            valid = valid[t[valid]>20]
        else:
            valid = valid[(np.floor((t[valid]-t[0])/.21).astype(int)%2)==1]
        p = np.cos(theta[valid])
        ordered = valid[np.argsort(p)]
        n = min(12,len(ordered)//3)
        return ordered[-n:],ordered[:n],1
    a,b = r['start'],r['end']
    high = valid[(valid>=a)&(valid<b)]
    low = valid[((valid>=a-5)&(valid<a))|((valid>=b)&(valid<b+5))]
    return high,low,1 if r['kind']=='flare' else -1


def run_field(field, record):
    from roman_lmc_class_search import read, PREVIOUS, EVIDENCE, METADATA, DATA, OUT
    q = choose(read(OUT/f'{field}.json')['queue'])
    original = PREVIOUS/f'{field}_pixels.npz'
    meta = read(archived(EVIDENCE/f'{field}_extraction.json'))
    manifest,rows,paths,name = inputs(DATA,METADATA,field)
    if sha(original)!=meta['checkpoint_sha256'] or sha(manifest)!=meta['manifest_sha256']:
        raise ValueError(f'Changed input {field}')
    with np.load(original) as f:
        v = {k:f[k] for k in ('xy','sky','time','visit','centers','brightness','flags','saturated',
                               'factor','comparison_flags','fitted','truth')}
    with np.load(OUT/f'{field}.npz') as f:
        y = f['y']
        assert np.array_equal(v['visit'],f['visit']) and list(v['visit'])==[r['visit'] for r in rows]
    tree = cKDTree(v['xy'])
    tasks = defaultdict(set)
    stamps = defaultdict(dict)
    neigh = {}
    for r in q:
        j = r['source']
        near = tree.query_ball_point(v['xy'][j],9)
        neigh[j] = sorted((k for k in near if k!=j and v['brightness'][k]>.015*v['brightness'][j]),
                          key=lambda k:-v['brightness'][k])[:5]
        a,b,sign = selection(r,v['time'],y[:,r['i']])
        r.update(high=a.tolist(),low=b.tolist(),sign=sign,persistence=persistence_proxy(v,j,a),
                 common=float(np.mean(v['comparison_flags'][a,int(sign>0)]>.2)),
                 flagged=float(np.mean(v['flags'][a,j]!=0)))
        for i in np.r_[a,b]:
            tasks[int(i)].add(j)
    for l,(i,targets) in enumerate(sorted(tasks.items())):
        if sha(paths[i])!=rows[i]['cutout_sha256']:
            raise ValueError('Native checksum mismatch')
        frame,wcs,origin=load(paths[i],rows[i],name)
        for j in targets:
            center=v['centers'][i,j]-origin
            if not np.isfinite(center).all():
                continue
            s = crop_stamp(frame,center)
            if s is not None:
                stamps[j][i]=(*s[:3],s[3]+origin)
        if l%50==0:
            record('native_read','succeeded',field=field,done=l+1,total=len(tasks))
    for model in ('fitted','truth'):
        psf = ImagePSF(v[model],oversampling=4)
        for r in q:
            j = r['source']
            diag,im = localize(stamps[j],r['high'],r['low'],r['sign'],v,j,neigh[j],psf)
            r[model]=diag
            if model=='fitted' and im is not None:
                save_npz(OUT/f"{field}-{j}-{r['kind']}.npz",**im)
    write_json(OUT/f'pixels-{field}.json',q)
    passed=[(r['kind'],r['source']) for r in q if r['fitted']['status']=='target_supported']
    record('difference_stamps','succeeded',field=field,frames=len(tasks),screened=len(q),localized=passed)
    print(field,len(q),len(tasks),passed,flush=True)


def pixels(record):
    from roman_lmc_class_search import OUT
    for field in ('wfi09-holdout','wfi09-development','wfi09-fresh','wfi01-cadence'):
        run_field(field,record)
