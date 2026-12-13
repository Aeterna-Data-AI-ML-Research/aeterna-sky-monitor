"""Apply two independent detector ePSFs to verified held-out microstamps."""
from collections import defaultdict
import json
from pathlib import Path

import asdf
import numpy as np
from photutils.psf import ImagePSF

from roman_dense_cutouts import sha
from roman_dense_photometry import median_epsf, psf_samples
from roman_lmc_17det_analyze import detector_psfs, load_pack
from roman_lmc_class_ingest import A3
from roman_lmc_confirmation import archived
from roman_lmc_discovery_pixels import save_npz
from roman_lmc_offline_differences import localize
from roman_lmc_microstamps_science import frame_for, reference_shift
from roman_lmc_studentized_holdout import HEADERS, project


def read(path):
    return json.loads(path.read_text())


def compare(alert, source, visits, high, low, sign, stamps, centers, models, destination, origin):
    index = {visit:i for i,visit in enumerate(visits)}
    # The archived projected scene lists the target first, then preselected neighbors.
    # Off-stamp neighbors have zero support in the native scene operator.
    relative = np.array([centers[i]-stamps[i][3] for i in stamps])
    neighbors = [
        n for n in range(1,relative.shape[1])
        if np.all(np.isfinite(relative[:,n])) and np.all(np.linalg.norm(relative[:,n]-relative[:,0],axis=1)<=13.)
    ]
    alert.update(disposition='tested', pixel_origin=origin, source=source, high=high, low=low, direction=sign,
                 pixel_normalization='native calibrated detector rate, per-exposure fitted sky plane')
    pixels = dict(centers=centers, factor=np.ones(len(visits)))
    groups = [[index[v] for v in group] for group in (high,low)]
    for name, model in zip(('fitted','truth'),models,strict=True):
        result, image = localize(stamps,*groups,sign,pixels,0,neighbors,model,audit_pixels=A3)
        if A3:
            for audit in result.get('visit_masks',[]):
                audit['visit']=str(visits[audit.pop('index')])
        alert[name] = result
        if name=='fitted' and image is not None:
            save_npz(destination/f"{alert['star_uid']}-{alert['kind']}.npz", **image)
    alert['two_psf_passed'] = all(alert[k]['status']=='target_supported' for k in ('fitted','truth'))


def groups_for(archive, alert, supports, visits):
    high,low,sign = supports(archive,alert,set(visits))
    return (high,low,sign) if min(len(high),len(low))>=3 else None


def wfi09(archive, pending, fields, supports, destination, log, compare_measure=compare):
    lock = read(archived(Path('/original/holdout_freeze.json')))
    acq = read(archived(Path('/original/holdout_acquisition.json')))['results']
    visit_index = {r['visit']:(r,p) for r,p in zip(lock['visits'],acq,strict=True)}
    targets = {r['source']:(i,r) for i,r in enumerate(lock['stars'])}
    psfs = {}
    for alert, source in pending:
        groups = groups_for(archive,alert,supports,visit_index)
        if groups is None or source not in targets:
            alert['pixel_reason'] = 'WFI09 microstamps lack both held-out contrast groups'
            continue
        high,low,sign = groups
        visits = sorted(set(high)|set(low))
        target_index, target = targets[source]
        patch = target['patch']
        if patch not in psfs:
            psfs[patch] = tuple(ImagePSF(fields[patch][0][k],oversampling=4) for k in ('fitted','truth'))
        sky = np.array(target['sky_deg'])
        stamps, centers = {}, []
        for i, visit in enumerate(visits):
            row, receipt = visit_index[visit]
            path = Path('/native')/f'{visit}.npz'
            if receipt['visit']!=visit or sha(path)!=receipt['sha256']:
                raise ValueError(f'WFI09 native receipt mismatch {visit}')
            with np.load(path) as data:
                stamps[i] = tuple(data[k][target_index] for k in ('data','err','dq','origins'))
            centers.append(project(HEADERS/f'{visit}.asdf',row,sky))
        compare_measure(alert,source,visits,high,low,sign,stamps,np.asarray(centers),psfs[patch],destination,'WFI09 verified bright-cohort packs')
    log('two_epsf_microstamps','succeeded',field='WFI09',tested=sum(a['disposition']=='tested' for a,_ in pending))


def wfi06(archive, pending, supports, destination, log, compare_measure=compare):
    root = Path('/precision')
    freeze_path = archived(root/'precision_freeze.json')
    freeze = read(freeze_path)
    receipt = read(archived(root/'search_packs.json'))
    if sha(freeze_path)!=receipt['freeze_sha256'] or freeze['detector']!='WFI06':
        raise ValueError('WFI06 native freeze mismatch')
    targets = freeze['targets']
    training = freeze['psf_stars']
    all_stars = targets+training
    positions = {r['source']:i for i,r in enumerate(targets)}
    model_support = np.r_[0,np.cumsum([len(r['sky_deg']) for r in all_stars])]
    index = {r['visit']:r for r in receipt['packs']}
    work = Path('/precision-pixels')
    models = None
    for alert, source in pending:
        groups = groups_for(archive,alert,supports,index)
        if groups is None or source not in positions:
            alert['pixel_reason'] = 'WFI06 precision packs lack both held-out contrast groups'
            continue
        if models is None:
            models = detector_psfs(work,receipt['packs'],all_stars,training,log,'WFI06')
        target = positions[source]
        scene = slice(*model_support[target:target+2])
        high,low,sign = groups
        visits = sorted(set(high)|set(low))
        stamps, centers = {}, []
        for i, visit in enumerate(visits):
            with load_pack(work,index[visit]) as data:
                stamps[i] = tuple(data[k][target] for k in ('data','err','dq','origins'))
                centers.append(data['projected_scene'][scene])
        compare_measure(alert,source,visits,high,low,sign,stamps,np.asarray(centers),models,destination,'WFI06 verified precision packs')
    log('two_epsf_microstamps','succeeded',field='WFI06',tested=sum(a['disposition']=='tested' for a,_ in pending))


def vet_microstamps(archive, alerts, fields, supports, destination, log, *, compare_measure=compare, phased=False):
    aliases = defaultdict(list)
    for row in archive.maps:
        aliases[row['star_uid']].append((row['field'],int(row['source'])))
    jobs=defaultdict(list)
    for alert in alerts:
        if alert['disposition']=='tested':
            continue
        alert['pixel_reason'] = 'No archived held-out contrast groups with a verified independent same-detector ePSF pair'
        for field,source in aliases[alert['star_uid']]:
            if field in ('WFI02','WFI04','WFI05','WFI06','WFI09','WFI10'):
                jobs[field].append((alert,source))
    if jobs['WFI09']:
        wfi09(archive,jobs['WFI09'],fields,supports,destination,log,compare_measure)
    if jobs['WFI06']:
        wfi06(archive,jobs['WFI06'],supports,destination,log,compare_measure)
    for field in ('WFI02','WFI04','WFI05','WFI10'):
        if jobs[field]:
            retained(archive,jobs[field],field,supports,destination,log,compare_measure,phased)
    for alert in alerts:
        if alert['disposition']=='tested':
            alert.pop('pixel_reason',None)


def retained(archive, pending, field, supports, destination, log, compare_measure=compare, phased=False):
    """Use disjoint training visits when only the small retained reference cohort exists."""
    root = Path('/vet') if field in ('WFI04','WFI05') else Path('/sweep')
    directory = root/'detectors'/field
    manifest = root/('SHA256SUMS' if root.name=='vet' else 'RUN_SHA256SUMS')
    checks = dict(reversed(row.split('  ',1)) for row in manifest.read_text().splitlines())

    def verified(path):
        if sha(path)!=checks[path.relative_to(root).as_posix()]:
            raise ValueError(f'Changed retained {field} evidence: {path.name}')
        return path

    freeze = read(verified(directory/'cohort_freeze.json'))
    files = {path.stem:path for path in (directory/'results/retained').glob('*.npz')}
    if freeze['detector']!=field:
        raise ValueError(f'Retained {field} roster has a different detector')
    catalog = {r['source']:np.array(r['sky_deg']) for r in freeze['targets']}

    def load(visit, sources):
        with np.load(verified(files[visit])) as data:
            ids = list(data['source'])
            selected = [ids.index(source) for source in sources]
            arrays = {k:data[k][selected] for k in ('data','err','dq','origins')}
        with asdf.open(verified(directory/'headers'/f'{visit}.asdf'),lazy_load=True) as data:
            meta = data['roman']['meta']
            if str(meta['observation']['visit_id'])!=visit or str(meta['instrument']['detector'])!=field:
                raise ValueError(f'Identity mismatch in retained {field} {visit} WCS')
            wcs = meta['wcs']
            centers = [np.asarray(wcs.invert(*catalog[source].T,with_bounding_box=False)).T for source in sources]
        return arrays, centers

    with np.load(verified(files[min(files)])) as data:
        retained_ids = set(data['source'])
    # Reference shapes come from disjoint chronological blocks of discovery
    # images. Each ePSF uses the same available reference stars. Exclude all
    # A2 triggers and use only the verified catalog's isolated clean-core stars.
    blacklist = {s for _,s in pending}
    references = [r['source'] for r in freeze['targets'] if r['source'] in retained_ids
                  and r['source'] not in blacklist and r['clean_core'] and r['crowding']<=.12]
    for alert, source in pending:
        groups = groups_for(archive,alert,supports,files)
        if source not in retained_ids or groups is None:
            alert['pixel_reason'] = f'{field} retained stamps lack the target or both frozen held-out contrast groups'
            continue
        if len(references)<5:
            alert['pixel_reason'] = f'{field} retained only {len(references)} qualifying PSF reference stars'
            continue
        _,v,_,arms = archive.curve(alert['index'])
        discovery = [i for i in archive.arrays['visits'][v[arms==0]] if i in files]
        cohorts = np.array_split(discovery,2)
        samples, used, training_visits = ([],[]), (set(),set()), (set(),set())
        for side, rows in enumerate(cohorts):
            for j in np.unique(np.linspace(0,len(rows)-1,min(28,len(rows)),dtype=int)):
                visit = rows[j]
                arrays, centers = load(visit,references)
                for k, (name, center) in enumerate(zip(references,centers,strict=True)):
                    p = center[0]-arrays['origins'][k]
                    frame = frame_for(arrays,k)
                    shift = reference_shift(frame,p)
                    if shift is None:
                        continue
                    sample = psf_samples(frame,p+shift)
                    if sample is not None:
                        samples[side].append(sample)
                        used[side].add(name)
                        training_visits[side].add(visit)
        alert['psf_training'] = dict(independence='disjoint chronological discovery visits; same reference roster',
                                     references=[sorted(ids) for ids in used], visits=[sorted(ids) for ids in training_visits],
                                     samples=[len(group) for group in samples])
        if min(map(len,used))<5 or min(map(len,samples))<25:
            alert['pixel_reason'] = f'{field} retained training stamps cannot support two empirical PSFs'
            continue
        assert training_visits[0].isdisjoint(training_visits[1])
        high,low,sign = groups
        visits = sorted(set(high)|set(low))
        if not phased or alert['kind'] != 'periodic':
            assert set(visits).isdisjoint(training_visits[0]|training_visits[1])
        builder = median_epsf
        if A3 or phased:
            from roman_lmc_class_a3_pixels import supported_epsf
            builder = supported_epsf
        psfs = [builder(samples[i],used[i],log,f'{field}_retained_{i}') for i in range(2)]
        if A3:
            legacy = [median_epsf(samples[i],used[i],log,f'{field}_retained_A2_{i}') for i in range(2)]
            peaks = lambda models: [list(map(int,np.unravel_index(np.argmax(m.data),m.data.shape))) for m in models]
            log('epsf_training_support_repair','succeeded',patch=field,source=source,
                old_peak_grid=peaks(legacy),new_peak_grid=peaks(psfs))
        stamps, centers = {}, []
        for j, visit in enumerate(visits):
            arrays, scene = load(visit,[source])
            stamps[j] = tuple(arrays[k][0] for k in ('data','err','dq','origins'))
            centers.append(scene[0])
        compare_measure(alert,source,visits,high,low,sign,stamps,np.asarray(centers),psfs,destination,
                f'{field} checksum-verified retained stamps')
    log('two_epsf_retained','succeeded',field=field,tested=sum(a['disposition']=='tested' for a,_ in pending),
        alerts=len(pending))
