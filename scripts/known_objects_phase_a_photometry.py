"""Measure fixed native apertures and marshal the sealed Sprint B ingest arrays."""
import csv
import json

import numpy as np
from astropy.stats import sigma_clipped_stats
from photutils.psf import ImagePSF
from scipy.spatial import cKDTree

from real_photometry import sources
from roman_dense_cutouts import sha
from roman_lmc_class_ingest import normalize, split_hours
from roman_lmc_class_io import write_json
from roman_lmc_discovery_pixels import batch_apertures, save_npz
from roman_lmc_discovery_sed import smooth_local_psf
from roman_lmc_microstamps import header_tree
from roman_lmc_microstamps_science import frame_for
from roman_lmc_microstamps_transport import read_stamps
from roman_lmc_offline_colors import corrected_aperture
from roman_lmc_patch_psfs import build_patch_psfs, clean_references, reference_sample


def calibration(row,target,open_remote,folder,log,training_rows=()):
    path = folder/f'{target["alias"]}.npz'
    result = path.with_suffix('.json')
    if result.is_file():
        receipt = json.loads(result.read_text())
        if sha(path)!=receipt['sha256']:
            raise ValueError(f'Calibration checkpoint changed for {target["alias"]}')
        return
    for remote,wcs,prefix,identity in open_remote(row):
        size = 481
        center = np.array(wcs.invert(target['ra_deg'],target['dec_deg'],with_bounding_box=False))
        origin = np.clip(np.rint(center).astype(int) - size//2,0,4088-size)
        center -= origin
        images = read_stamps(prefix,remote.read,remote.size,[(*origin,*(origin+size))],read_ahead=1024**2)
        frame = frame_for(images,0)
        _,sky,scatter = sigma_clipped_stats(frame[0],mask=frame[3],sigma=3.)
        catalog,xy = sources(np.where(frame[3],0.,frame[0]-sky),frame[3],scatter)
        radial = np.linalg.norm(xy-center,axis=1)
        nearest = cKDTree(xy).query(xy,k=2)[0][:,1]
        isolated = np.flatnonzero((radial>18.) & (nearest>9.) & (xy.min(axis=1)>10) &
                                  (xy.max(axis=1)<size-11))
        ordered = isolated[np.argsort(-np.asarray(catalog['flux'])[isolated],kind='stable')]
        # Positions come from an independent detection on the reference scene.
        neighbors = xy[(radial>1.4)&(radial<=9.)]
        scene = np.column_stack(wcs(*(neighbors+origin).T)) if len(neighbors) else np.empty((0,2))
        references = clean_references(frame,center,exclusion=18.)
        sky_references = np.column_stack(wcs(*(references+origin).T)) if len(references) else np.empty((0,2))
        field_poses = []
        stamps = []
        if len(sky_references)>=10:
            for training in training_rows:
                for source,projection,header,access in open_remote(training):
                    predicted = np.asarray(projection.invert(*sky_references.T,with_bounding_box=False)).T
                    good = np.flatnonzero(np.isfinite(predicted).all(axis=1) &
                                          ((predicted>=12)&(predicted<=4075)).all(axis=1))
                    starts = np.rint(predicted[good]).astype(int)-12
                    bounds = [(*p,*(p+25)) for p in starts]
                    if bounds:
                        frames = read_stamps(header,source.read,source.size,bounds,read_ahead=1024**2)
                        for k,j in enumerate(good):
                            sample = reference_sample(frame_for(frames,k),predicted[j]-starts[k])
                            if sample is not None:
                                stamps.append((int(j),training['visit'],sample))
                    field_poses.append(dict(visit=training['visit'],product=training['product'],
                                            etag=access['etag'],range_bytes=source.transferred))
        pair,groups = build_patch_psfs(len(sky_references),stamps,log,target['alias'])
        try:
            psf = pair[0] if pair else smooth_local_psf(frame,xy[ordered[:60]])
        except ValueError as error:
            raise ValueError(f'{target["alias"]} local ePSF failed with {len(ordered)} isolated candidates') from error
        arrays = dict(psf=psf.data,neighbors_sky=scene)
        if pair:
            arrays['psf2'] = pair[1].data
        save_npz(path,**arrays)
        receipt = dict(alias=target['alias'],product=row['product'],etag=identity['etag'],sha256=sha(path),
                       input_bytes=remote.transferred,training_candidates=min(len(ordered),60),
                       training_region_px=size,
                       neighbors=len(scene),detector=row['detector'],oversampling=4,
                       psf_count=2 if pair else 1,training_groups=groups,reference_visits=field_poses,
                       reference_sky_deg=sky_references.tolist(),
                       calibration_status='independent_pair' if pair else 'insufficient_clean_reference_support')
        write_json(result,receipt)
        log('cold_scene_calibration','succeeded',**receipt)
        return


def load_models(root):
    models = {}
    for path in root.glob('VAL-*.json'):
        receipt = json.loads(path.read_text())
        file = path.with_suffix('.npz')
        if sha(file)!=receipt['sha256']:
            raise ValueError(f'Calibration digest failed for {path.name}')
        with np.load(file) as values:
            models[receipt['alias']] = (ImagePSF(values['psf'],oversampling=4),values['neighbors_sky'])
    return models


def native_photometry(data,item,model,neighbors,wcs):
    i = item['stamp_index']
    frame = frame_for(data,i)
    center = data['centers'][i]-data['origins'][i]
    row = dict(bjd_tdb_day=float(data['bjd_tdb'][i]),t_hours=float(data['t_hr'][i]),
               saturated=item['saturated'],core_usable=item['core_usable'])
    if not item['core_usable']:
        return dict(row,quality='native_core_dq')
    raw,error,throughput = batch_apertures(frame,center[None,:],model)[0]
    if np.isfinite(raw) and error>0 and throughput>0:
        row.update(aperture_rate=float(raw/throughput),aperture_error=float(error/throughput))
    scene = center[None,:]
    if len(neighbors):
        projected = np.asarray(wcs.invert(*neighbors.T,with_bounding_box=False)).T-data['origins'][i]
        if not np.isfinite(projected).all():
            raise ValueError('A frozen neighbor is missing a native WCS projection')
        scene = np.vstack((scene,projected))
    try:
        corrected = corrected_aperture(frame,scene,model,refit_center=False)
    except ValueError as error:
        return dict(row,quality='scene_fit_failed',quality_detail=str(error))
    return dict(row,neighbor_subtracted_rate=corrected['rate'],neighbor_subtracted_error=corrected['formal'],
                neighbor_contamination_rate=corrected['contamination'],core_error_inflation=corrected['core_inflation'],
                scene_chi2_red=corrected['full_scene_chi2'],quality='accepted')


def measure(directory,models,output,log):
    output.mkdir(exist_ok=True)
    for marker in sorted(directory.glob('*.json')):
        receipt = json.loads(marker.read_text())
        path = output/marker.name
        if path.is_file():
            if json.loads(path.read_text())['native_sha256'] != receipt.get('sha256'):
                raise ValueError(f'Photometry does not match native input {marker.name}')
            continue
        results = []
        if receipt.get('pack'):
            pack = directory/receipt['pack']
            if sha(pack)!=receipt['sha256']:
                raise ValueError(f'Native input digest failed for {pack.name}')
            with np.load(pack) as data:
                _,wcs,_ = header_tree(data['wcs_asdf_prefix'].tobytes())
                for item in receipt['targets']:
                    if item['status']!='verified':
                        results.append(dict(alias=item['alias'],quality=item['status']))
                        continue
                    model,neighbors = models[item['alias']]
                    results.append(dict(alias=item['alias'],**native_photometry(data,item,model,neighbors,wcs)))
        else:
            results = [dict(alias=item['alias'],quality=item['status']) for item in receipt['targets']]
        write_json(path,dict(native_sha256=receipt.get('sha256'),visit=receipt['visit'],rows=results))
    log('cold_forced_photometry','succeeded',products=len(list(output.glob('*.json'))))


def canonical_cold(entries):
    good = sorted((r for r in entries if r['quality']=='accepted' and r['neighbor_subtracted_error']>0),
                  key=lambda row:row['t_hours'])
    t = np.array([r['t_hours'] for r in good])
    arm,rule = split_hours(t,a2=True)
    if rule.startswith('too_few'):
        return {},rule
    y = np.array([r['neighbor_subtracted_rate'] for r in good])
    error = np.array([r['neighbor_subtracted_error'] for r in good])
    clean = normalize(y,error,arm,np.zeros(len(t),dtype=int),t)
    if clean is None:
        return {},'nonpositive_training_normalization'
    return dict(t=t,arm=arm,y=clean[0],error=clean[1],visits=np.array([r['visit'] for r in good])),rule


def write_csv(path,rows,fields):
    with path.open('w',newline='') as stream:
        writer = csv.DictWriter(stream,fieldnames=fields)
        writer.writeheader()
        writer.writerows(rows)
