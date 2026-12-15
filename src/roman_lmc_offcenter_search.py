"""Offline scoring and sensitivity checks on previously untargeted stars."""
from collections import Counter
from pathlib import Path
import numpy as np
from scipy.spatial import cKDTree

from catalog_match import parse_catalog, CLASSES
from roman_lmc_class_a2 import class_scan, holdout_gate
from roman_lmc_class_ingest import unit_vectors, normalize, split_hours, SEED
from roman_lmc_class_a2_canaries import draw
from roman_lmc_class_v2_stages import matches_canary
from roman_lmc_class_io import write_json
from roman_lmc_confirmation import archived
from roman_lmc_nonperiodic import ARCHIVE, KINDS, binned, family, scan
from roman_lmc_offcenter import OUT, CONFIG, inputs
from roman_verification_archive import read, sha


def score(curve):
    return holdout_gate(*curve, class_scan(*curve), flares_enabled=False)


def curves(d, owners, log):
    results, usable = [], {}
    for j, (ra, dec) in enumerate(d['sky']):
        f,e = d['rates'][:,j].T
        v = np.flatnonzero(np.isfinite(f)&np.isfinite(e)&(e>0))
        t = d['t'][v,j]
        arms, rule = split_hours(t, a2=True)
        row = dict(index=j,ra_deg=ra,dec_deg=dec,center_source=owners[d['owner'][j]]['source'],
                   visits=len(t),split=rule,train=int((arms==0).sum()),test=int((arms==1).sum()))
        results.append(row)
        if rule.startswith('too_few'):
            continue
        norm = normalize(f[v],e[v],arms,np.zeros(len(v)),t)
        if norm is None:
            row['split']='nonpositive_zero_point'
            continue
        assert set(v[arms==0]).isdisjoint(v[arms==1])
        y,err = norm
        curve = t,v,y,arms
        usable[j] = curve
        row.update(median_train_err=np.median(err[arms==0]),**score(curve))
    log('sprint_b_timing','succeeded',evaluated=len(usable),splits=dict(Counter(r['split'] for r in results)))
    return results, usable


def trials(usable,log):
    rng = np.random.default_rng(SEED)
    nulls, injections = [], []
    for i,(t,v,y,arms) in usable.items():
        null = y.copy()
        for arm in (0,1):
            null[arms==arm]=rng.permutation(y[arms==arm])
        result = score((t,v,null,arms))
        nulls.append(dict(index=i,alerts=[k for k in ('periodic','dip') if (result[k] or {}).get('passed')]))
        for kind in ('periodic','dip'):
            for _ in range(64):
                trial = draw(t,v,arms,kind,rng)
                if trial is not None:
                    signal, truth = trial
                    curve = t,v,y+signal,arms
                    injections.append(matches_canary(dict(index=i,kind=kind,truth=truth),curve,score(curve)[kind]))
                    break
    write_json(OUT/'controls.json',dict(nulls=nulls,injections=injections))
    counts = dict(nulls=len(nulls),null_alerts=sum(bool(n['alerts']) for n in nulls),
                  injected=dict(Counter(r['kind'] for r in injections)),
                  recovered=dict(Counter(r['kind'] for r in injections if r['recovered'])))
    log('control_trials','succeeded',**counts)
    return counts


def transients(field, t, y, err, ids, sky):
    alerts, eligible = [], set()
    for g in np.split(np.arange(len(t)),np.flatnonzero(np.diff(t)>.20)+1):
        if len(g)<40 or np.ptp(t[g])<1.45:
            continue
        time,flux,e,labels,_ = binned(t[g],y[g],err[g])
        if len(time)<15:
            continue
        keep = np.flatnonzero((np.isfinite(flux).sum(0)>=.7*len(time))&(np.nanmedian(e,axis=0)<=.1))
        eligible.update(keep.tolist())
        if not len(keep):
            continue
        for kind in KINDS:
            for row in scan(time,flux[:,keep],e[:,keep],labels,family(time,kind),kind):
                i=keep[row.pop('index')]
                row.update(field=field,source=int(ids[i]),sky=sky[i],window=[int(g[0]),int(g[-1])])
                alerts.append(row)
    return len(eligible), alerts


def ogle(positions, log):
    files = [Path('data/ogle-lmc')/(k+'-ident.dat') for k in CLASSES]
    files.append(archived(Path('/evidence/catalogs/ogle_iii_lpv_ident.dat'),Path('/evidence/SHA256SUMS')))
    out = []
    vectors = unit_vectors(positions)
    for file in files:
        ids, coords = parse_catalog(file.read_bytes())
        tree = cKDTree(coords.cartesian.xyz.value.T)
        distances,indices=tree.query(vectors)
        for j in np.flatnonzero(distances < np.deg2rad(2/3600)):
            out.append(dict(index=j,match=ids[indices[j]],sep_arcsec=3600*np.rad2deg(2*np.arcsin(distances[j]/2))))
        log('catalog','succeeded',catalog=file.name,rows=len(ids),sha256=sha(file))
    return out


def search(parent, log):
    lock,_ = inputs()
    config=read(CONFIG)
    assert not config['classes']['flares']['enabled']
    log('plan','succeeded',script=sha(Path(__file__)),seed=SEED,scorer='Sprint B A2 periodic and dip',
        secondary='symmetric peak and flux step on off-center and long series')
    with np.load(archived(parent/'curves.npz')) as z:
        d={k:z[k] for k in z.files}
    assert list(d['visit']) == [r['visit'] for r in lock['visits']]
    results,usable = curves(d,lock['stars'],log)
    write_json(OUT/'scores.json',results)
    live = [(j,k) for j in usable for k in ('periodic','dip') if (results[j][k] or {}).get('passed')]
    print('Timing',len(usable),live,flush=True)
    controls = trials(usable,log)
    # For the event screen the clock origin is the first recorded visit.
    # Compare within one detector on a common relative clock.
    t=d['t'][:,0]-d['t'][0,0]
    f,e=d['rates'].transpose(2,0,1)
    scale=np.nanmedian(f,axis=0)
    scale[scale<=0]=np.nan
    coverage={}
    coverage['offcenter'],alerts=transients('offcenter',t,f/scale-1,e/scale,np.arange(len(scale)),d['sky'])
    for det in ('WFI01','WFI02','WFI03','WFI04','WFI05','WFI06','WFI09','WFI10'):
        with np.load(archived(ARCHIVE/f'long-{det}.npz')) as a:
            coverage[det], events = transients(det,a['t'],a['y'],a['err'],a['source'],a['sky'])
            alerts.extend(events)
    write_json(OUT/'events.json',alerts)
    states=Counter(r['screen'] for r in alerts)
    log('events','succeeded',coverage=coverage,states=dict(states))
    print('Event screen',coverage,states,flush=True)
    passed = [r for r in alerts if r['screen']=='scored']
    coords = np.vstack([d['sky'],*[r['sky'] for r in passed]])
    matches=ogle(coords,log)
    write_json(OUT/'ogle.json',matches)
    summary=dict(positions=len(results),evaluated=len(usable),long_series=sum(results[i]['visits']>=150 for i in usable),
                 exclusions=dict(Counter(r['split'] for r in results if r['index'] not in usable)),
                 timing_passes=live,controls=controls,event_coverage=coverage,events=dict(states),
                 event_passes=[dict(**r,ogle=[m for m in matches if m['index']==k+len(results)]) for k,r in enumerate(passed)],
                 offcenter_ogle=[m for m in matches if m['index']<len(results)])
    write_json(OUT/'summary.json',summary)
    log('summary','succeeded',live=len(live),events=len(passed),matches=len(matches))
