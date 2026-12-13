"""Read exact archived anchor photometry, native pixels, and DQ without acquiring data."""
import csv
import json
from pathlib import Path

import numpy as np
import asdf

from roman_dense_cutouts import sha
from roman_lmc_class_io import write_json
from roman_lmc_discovery_pixels import SATURATION, save_npz


REPO = Path('/repo')
ARCHIVES = Path('/roman-sweep/archives')
WORK = Path('/roman-sweep/work')
CANON = REPO/'outputs/roman-lmc-class-search/20261213T174013Z'
EXTRACTION = REPO/'outputs/roman-lmc-discovery'
HOLDOUT = REPO/'outputs/roman-lmc-holdout/20261211T044638Z'
PRECISION = ARCHIVES/'precision-holdout/20261212T013414Z'
SWEEP = ARCHIVES/'20261211T134603Z'
VET = ARCHIVES/'detector-vetting/20261211T231125Z'


def read(path):
    return json.loads(path.read_text())


def read_csv(path):
    with path.open(newline='') as stream:
        return list(csv.DictReader(stream))


def digests(path):
    return {name:digest for digest,name in (line.split('  ',1) for line in path.read_text().splitlines())}


def verify(path,expected_digest):
    if sha(path)!=expected_digest:
        raise ValueError(f'Local anchor artifact changed: {path}')
    return path


def remember(used,visit,data,indices):
    arrays = {}
    for layer in ('data','err','dq','origins'):
        values = data[layer]
        arrays[layer] = np.array(values[indices],copy=True)
    height,width = arrays['data'].shape
    if height>=31 and width>=31:
        dy,dx = (height-31)//2,(width-31)//2
        for layer in ('data','err','dq'):
            arrays[layer] = arrays[layer][dy:dy+31,dx:dx+31].copy()
        arrays['origins'] += (dx,dy)
    used[visit] = arrays


def wfi01(source,visits):
    manifest = REPO/'data/roman-lmc-cadence/manifest.json'
    archive = verify(EXTRACTION/'wfi01-cadence_extraction.json',
                     digests(EXTRACTION/'SHA256SUMS')['wfi01-cadence_extraction.json'])
    lock = read(archive)
    verify(manifest,lock['manifest_sha256'])
    checkpoint = REPO/'tmp/roman-lmc-discovery/wfi01-cadence_pixels.npz'
    with np.load(verify(checkpoint,lock['checkpoint_sha256'])) as arrays:
        flags = arrays['flags'][:,source]
        centers = dict(zip(arrays['visit'],arrays['centers'][:,source],strict=True))
    visit_map = {row['visit']:row for row in read(manifest)['verified']}
    stamps = {}
    for visit in visits:
        row = visit_map[visit]
        product = verify(manifest.parent/row['product'],row['cutout_sha256'])
        x,y = np.rint(centers[visit]-np.array(row['bounds'])).astype(int)
        with asdf.open(product,lazy_load=True) as frame:
            if min(x,y)<15 or x+16>frame['data'].shape[1] or y+16>frame['data'].shape[0]:
                continue
            stamp = np.s_[y-15:y+16,x-15:x+16]
            stamps[visit] = {layer:np.array(frame[layer][stamp]) for layer in ('data','err','dq')}
            stamps[visit]['origins'] = np.array(row['bounds'])+[x-15,y-15]
    return stamps, int(np.count_nonzero((flags&SATURATION)!=0)),len(flags),sha(checkpoint)


def wfi09(source,visits,patch_source):
    sums = digests(HOLDOUT/'SHA256SUMS')
    freeze = read(verify(HOLDOUT/'holdout_freeze.json',sums['holdout_freeze.json']))
    receipt = read(verify(HOLDOUT/'holdout_acquisition.json',sums['holdout_acquisition.json']))
    indices = {row['source']:i for i,row in enumerate(freeze['stars'])}
    index = indices[source]
    with np.load(verify(HOLDOUT/'holdout_flux.npz',sums['holdout_flux.npz'])) as flux:
        saturated = int(flux['saturation'][index])
    positions = {row['visit']:row for row in receipt['results']}
    root = REPO/'tmp/roman-lmc-holdout/20261211T044638Z/micro-stamps'
    stamps = {}
    for visit in sorted(set(positions)&visits):
        with np.load(verify(root/f'{visit}.npz',positions[visit]['sha256'])) as data:
            remember(stamps,visit,data,index)
    audited = len(positions)
    if patch_source is not None:
        label = 'wfi09-development'
        extraction = read(verify(EXTRACTION/f'{label}_extraction.json',
                                digests(EXTRACTION/'SHA256SUMS')[f'{label}_extraction.json']))
        path = REPO/f'tmp/roman-lmc-discovery/{label}_pixels.npz'
        with np.load(verify(path,extraction['checkpoint_sha256'])) as data:
            flags = data['flags'][:,patch_source]
            same = np.isin(data['visit'],list(positions))
            saturated += int(np.count_nonzero((flags[~same]&SATURATION)!=0))
            audited += int(np.count_nonzero(~same))
            centers = dict(zip(data['visit'],data['centers'][:,patch_source],strict=True))
        manifest = REPO/'data/roman-dense-lmc/manifest.json'
        verify(manifest,extraction['manifest_sha256'])
        indexed = {r['visit']:r for r in read(manifest)['visits']}
        for visit in sorted((visits-set(stamps))&indexed.keys()):
            row = indexed[visit]
            if visit not in centers or not np.isfinite(centers[visit]).all():
                continue
            artifact = verify(manifest.parent/row['cutout'],row['cutout_sha256'])
            with asdf.open(artifact,lazy_load=True) as content:
                data = content['patches']['development']
                origin = np.array(data['bounds'][:2])
                x,y = np.rint(centers[visit]-origin).astype(int)
                if min(x,y)<15 or y+16>data['data'].shape[0] or x+16>data['data'].shape[1]:
                    continue
                region = np.s_[y-15:y+16,x-15:x+16]
                stamps[visit] = {name:np.array(data[name][region]) for name in ('data','err','dq')}
                stamps[visit]['origins'] = origin + [x-15,y-15]
    return stamps,saturated,audited,sha(HOLDOUT/'holdout_flux.npz')


def wfi06(source,visits):
    sums = digests(PRECISION/'SHA256SUMS')
    freeze = read(verify(PRECISION/'precision_freeze.json',sums['precision_freeze.json']))
    index = next(i for i,row in enumerate(freeze['targets']) if row['source']==source)
    receipts = read(verify(PRECISION/'search_packs.json',sums['search_packs.json']))
    curve = verify(PRECISION/'search_photometry.npz',sums['search_photometry.npz'])
    with np.load(curve) as arrays:
        assert arrays['sources'][index]==source,source
        flags = arrays['saturation'][:,index]
    root = WORK/'precision-holdout/20261212T013414Z/search/packs'
    stamps = {}
    for row in receipts['packs']:
        if row['visit'] in visits:
            with np.load(verify(root/row['path'],row['sha256'])) as data:
                remember(stamps,row['visit'],data,index)
    return stamps,int(np.count_nonzero(flags)),len(flags),sums['search_photometry.npz']


def retained(field,source,visits):
    root,manifest = (SWEEP,'RUN_SHA256SUMS') if field=='WFI02' else (VET,'SHA256SUMS')
    path = root/'detectors'/field/'results'
    sums = digests(root/manifest)
    key = (path/'unmodified_light_curves.csv').relative_to(root).as_posix()
    all_visits = [r for r in read_csv(verify(root/key,sums[key])) if int(r['source'])==source]
    assert all_visits,source
    stamps = {}
    for visit in sorted(visits):
        path_pack = path/'retained'/f'{visit}.npz'
        registered = path_pack.relative_to(root).as_posix()
        if registered not in sums:
            continue
        with np.load(verify(path_pack,sums[registered])) as data:
            i = np.flatnonzero(data['source']==source)
            if len(i)==1:
                remember(stamps,visit,data,int(i[0]))
    return stamps,sum(r['saturation']=='True' for r in all_visits),len(all_visits),sums[key]


def control_ranges(root,alias):
    native = {}
    for checkpoint in sorted(root.glob('*.json')):
        receipt = read(checkpoint)
        status = next((r for r in receipt['targets'] if r['alias']==alias),None)
        if status is None or status['status']!='verified':
            continue
        artifact = verify(root/receipt['pack'],receipt['sha256'])
        with np.load(artifact) as raw:
            remember(native,receipt['visit'],raw,status['stamp_index'])
    return native


def collect(roster,output,log):
    sums = digests(CANON/'SHA256SUMS')
    members = read_csv(verify(CANON/'star_provenance.csv',sums['star_provenance.csv']))
    data_path = verify(CANON/'canonical.npz',sums['canonical.npz'])
    index = {r['star_uid']:i for i,r in enumerate(read(verify(CANON/'ingest.json',sums['ingest.json']))['stars'])}
    output.mkdir(exist_ok=True)
    with np.load(data_path) as data:
        source_visits = data['visits']
        offsets = data['offsets']
        curves = {name:data[name] for name in ('visit','t','arm','y','error')}
    for target in roster:
        uid,det,alias = (target[k] for k in ('star_uid','detector','alias'))
        tail = output/f'{alias}.json'
        if tail.is_file():
            receipt = read(tail)
            verify(output/f'{alias}_curve.npz',receipt['curve_sha256'])
            if receipt['native_sha256']:
                verify(output/f'{alias}_pixels.npz',receipt['native_sha256'])
            if receipt['native_visits']==receipt['usable_visits']:
                continue
        source = {r['field']:int(r['source']) for r in members if r['star_uid']==uid}
        i = index[uid]
        selected = slice(*offsets[i:i+2])
        visits = source_visits[curves['visit'][selected]]
        picked = set(visits)
        if det=='WFI01':
            native,saturated,n,digest = wfi01(source['wfi01-cadence'],picked)
        elif det=='WFI09':
            native,saturated,n,digest = wfi09(source[det],picked,source.get('wfi09-development'))
        elif det=='WFI06':
            native,saturated,n,digest = wfi06(source[det],picked)
        else:
            native,saturated,n,digest = retained(det,source[det],picked)
        if alias in ('VAL-17','VAL-18'):
            native.update(control_ranges(output.parent/'control_packs',alias))
        npz = output/f'{alias}_pixels.npz'
        ordered = sorted(native)
        if native:
            save_npz(npz,visits=np.asarray(ordered),**{k:np.stack([native[v][k] for v in ordered])
                     for k in ('data','err','dq','origins')})
        cp = output/f'{alias}_curve.npz'
        save_npz(cp,visits=visits,**{k:curves[k][selected] for k in ('t','arm','y','error')})
        receipt = dict(alias=alias,detector=det,usable_visits=len(visits),span_hr=float(np.ptp(curves['t'][selected])),
                       native_visits=len(native),saturated_visits=saturated,saturation_visits_audited=n,
                       saturated_visit_frac=saturated/n,source_photometry_sha256=digest,
                       source_canonical_sha256=sums['canonical.npz'],curve_sha256=sha(cp),
                       native_sha256=sha(npz) if native else None)
        write_json(tail,receipt)
        log('local_anchor','succeeded',**receipt)
        print(alias,receipt['usable_visits'],receipt['native_visits'],flush=True)
