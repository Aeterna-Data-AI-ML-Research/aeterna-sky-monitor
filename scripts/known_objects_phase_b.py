"""Run the frozen production finder on an anonymous, sealed validation roster."""
import csv
import io
import json
from pathlib import Path
import sqlite3
import sys
import tarfile

import numpy as np
from photutils.psf import ImagePSF

from progress import progress_run
from roman_dense_cutouts import sha
from roman_lmc_class_b import FLARES_STATUS, POLICIES, configured_split, dry_run_cohort, score_shuffled_quiet, scores
from roman_lmc_class_b_catalogs import ROSTER, match, reference_epoch
from roman_lmc_class_b_pixels import phase_basis, phased_localize
from roman_lmc_class_io import write_json
from roman_lmc_class_v2_stages import Archive
from roman_lmc_class_v2_pixels import supports
from roman_lmc_confirmation import archived
from roman_lmc_microstamps import header_tree
from roman_lmc_microstamps_science import frame_for
from roman_lmc_offline_differences import localize, pixel_gate, pixel_winner
from roman_lmc_patch_psfs import build_patch_psfs, clean_references, reference_sample, register_static_scene
from stage_a_fetch_roman import load_config

BLIND = Path('/blind')
OUT = Path('/result')


def read(path):
    return json.loads(path.read_text())


def input_archive():
    manifest = read(Path('/inputs/known_objects.json'))
    source = archived(BLIND/'canonical.npz')
    if sha(source) != manifest['canonical_sha256']:
        raise ValueError('Anonymous canonical digest differs from the validation manifest')
    for filename in ('ingest.json','star_provenance.csv'):
        archived(BLIND/filename)
    a = Archive(BLIND)
    if list(a.uid_index) != manifest['aliases']:
        raise ValueError('The blind archive and validation roster disagree')
    return a


def blind(a, config):
    for section, frozen in POLICIES.items():
        if any(config[section][k] != value for k,value in frozen.items()):
            raise ValueError(f'Configured {section} differs from the frozen production policy')
    assert config['split_policy']['multi_epoch_gap_h'] == 24
    assert config['classes']['flares'] == dict(enabled=False,mode=FLARES_STATUS)
    assert not Path('/sealed').exists()
    rows = []
    with progress_run(OUT/'progress.sqlite3','known-objects-phase-b-blind') as log:
        for index, star in enumerate(a.stars):
            t,v,y,arm = a.curve(index)
            if len(t):
                np.testing.assert_array_equal(configured_split(t,config['split_policy']),arm)
                result = scores((t,v,y,arm),config)
                assert result['flare'] is None and result['reverse'] is None
            else:
                result = dict(status='no_usable_light_curve',periodic=None,dip=None)
            row = dict(index=index,star_uid=star['star_uid'],visits=len(t),**result)
            rows.append(row)
            log('blind_score','succeeded',alias=row['star_uid'],scorer_status=row['status'],
                alerts=[kind for kind in ('periodic','dip') if (row[kind] or {}).get('passed')])
        path = OUT/'blind_scores.json'
        write_json(path,rows)
        (OUT/'blind_scores.sha256').write_text(sha(path)+'\n')


def cold_pixels(a, target, item, packs, config, hashes):
    alias = item['star_uid']
    bundled = BLIND/'calibration'/f'{alias}.npz'
    file = archived(bundled,BLIND/'SHA256SUMS') if bundled.is_file() else Path('/phase-a-cache/calibration')/f'{alias}.npz'
    if not file.is_file() or sha(file) != hashes.get(alias):
        return dict(status='calibration_unavailable',two_psf_passed=False)
    with np.load(file) as model:
        models = [ImagePSF(model[k],oversampling=4) for k in ('psf','psf2') if k in model]
        neighbors = model['neighbors_sky']
    if item['kind']=='periodic':
        phases = phase_basis(a,item,config['split_policy']['multi_epoch_gap_h'])
        wanted = set(phases)
    else:
        all_visits = set(a.arrays['visits'][a.curve(item['index'])[1]])
        high,low,sign = supports(a,item,all_visits)
        wanted = set(high+low)
    _,codes,_,arms = a.curve(item['index'])
    discovery = a.arrays['visits'][codes[arms==0]]
    training_visits = set(discovery[np.unique(np.linspace(0,len(discovery)-1,min(len(discovery),32),dtype=int))])
    science_visits = set(wanted)
    wanted |= training_visits
    stamps,centers,visits,projections = {},[],[],[]
    for visit in sorted(wanted):
        prefix = f'r{visit}_0001_{target["detector"].lower()}_f146_cal.asdf'
        receipt = json.load(packs.extractfile(prefix+'.json'))
        index = next(r['stamp_index'] for r in receipt['targets'] if r['alias']==alias)
        payload = packs.extractfile(prefix+'.npz').read()
        with np.load(io.BytesIO(payload)) as data:
            stamp = tuple(data[k][index] for k in ('data','err','dq','origins'))
            scene = data['centers'][index][None,:]
            _,wcs,_ = header_tree(data['wcs_asdf_prefix'].tobytes())
            if len(neighbors):
                scene = np.vstack((scene,np.asarray(wcs.invert(*neighbors.T,with_bounding_box=False)).T))
        stamps[len(visits)] = stamp
        visits.append(visit)
        centers.append(scene)
        projections.append(wcs)
    if not visits:
        return dict(status='no_usable_native_visits',two_psf_passed=False)
    centers = np.asarray(centers)
    training = [i for i,v in enumerate(visits) if v in training_visits]
    support = dict(status='two_archived_independent_psfs', reference_count=None)
    if len(models)==1:
        support = dict(status='no_clean_reference_visits',reference_count=0)
        for i in training:
            image,error,dq,origin = stamps[i]
            frames = dict(data=image[None],err=error[None],dq=dq[None])
            references = clean_references(frame_for(frames,0),centers[i,0]-origin)
            if len(references) > support['reference_count']:
                support = dict(status='insufficient_disjoint_reference_stars',reference_count=len(references))
            if len(references)<10:
                continue
            sky = np.column_stack(projections[i](*(references+origin).T))
            samples = []
            for j in training:
                image,error,dq,start = stamps[j]
                frame = frame_for(dict(data=image[None],err=error[None],dq=dq[None]),0)
                coordinates = np.asarray(projections[j].invert(*sky.T,with_bounding_box=False)).T-start
                for ref,point in enumerate(coordinates):
                    if np.isfinite(point).all() and (sample:=reference_sample(frame,point)) is not None:
                        samples.append((ref,visits[j],sample))
            pair, groups = build_patch_psfs(len(sky),samples,lambda *a,**k:None,alias)
            support = dict(status='trained_disjoint_pair' if pair else 'insufficient_clean_reference_samples',
                           reference_count=len(sky),groups=groups)
            if pair:
                models = pair
                break
    ids = list(range(1,len(centers[0])))
    fits = []
    for psf in models:
        registration = register_static_scene(stamps,centers,training,psf)
        adjusted = centers.copy()
        adjusted[:,0] += registration['applied_offset_px']
        pixels = dict(centers=adjusted,factor=np.ones(len(visits)))
        if item['kind']=='periodic':
            result = phased_localize(stamps,visits,pixels,0,ids,psf,phases,config['pixel_vet_policy'],
                                     [i for i,v in enumerate(visits) if v in science_visits])
        else:
            index = {visit:i for i,visit in enumerate(visits)}
            if min(len(high),len(low)) < config['pixel_vet_policy']['minimum_visits_per_quadrature']:
                return dict(status='insufficient_usable_stamps',two_psf_passed=False)
            result,_ = localize(stamps,[index[v] for v in high],[index[v] for v in low],sign,
                                pixels,0,ids,psf,audit_pixels=True)
        result['static_registration'] = registration
        fits.append(result)
    passed = len(fits)==2 and all(r['status']=='target_supported' and r['static_registration']['status']=='registered'
                                  for r in fits)
    return dict(status=fits[0]['status'],two_psf_passed=passed,
                mode='two_independent_psfs' if len(fits)==2 else 'one_frozen_phase_a_psf',
                result=fits[0],fits=fits,reference_support=support)


def warm_pixels(a,target,item,prior,previous,policy):
    uid = target['star_uid']
    p = prior.get((uid,item['kind']))
    if p is None or p['result']!=item['result']:
        return dict(status='no_matching_two_psf_replay',two_psf_passed=False)
    new_t,new_v,new_y,new_arm = a.curve(item['index'])
    old_t,old_v,old_y,old_arm = previous.curve(previous.uid_index[uid])
    assert np.array_equal(a.arrays['visits'][new_v],previous.arrays['visits'][old_v])
    assert all(np.array_equal(l,r) for l,r in ((new_t,old_t),(new_y,old_y),(new_arm,old_arm)))
    fits = []
    for k in ('fitted','truth'):
        fit = p.get(k,{})
        if 'significance' not in fit:
            fits.append(fit)
            continue
        contrast = np.asarray(fit.get('cos_flux',fit.get('contrasts')))
        score = np.asarray(fit['significance'])
        winner = pixel_winner(contrast,score,policy['maximum_rival_fraction'])
        split = fit['temporal_split_significance'] if fit['source_ids'][winner]==fit['best_source'] else [None,None]
        xy = fit.get('signed_target_dipole_px')
        limits = {k:policy[k] for k in ('minimum_target_snr','maximum_rival_fraction','minimum_split_snr','maximum_dipole_px')}
        status,reasons,rivals = pixel_gate(contrast,score,winner,split,np.linalg.norm(xy) if xy is not None else None,**limits)
        fits.append(dict(fit,status=status,failure_reasons=reasons,significant_rivals=[fit['source_ids'][j] for j in rivals]))
    passed = all(r.get('status')=='target_supported' for r in fits)
    return dict(status='target_supported' if passed else 'unresolved',two_psf_passed=passed,
                mode='verified_archived_two_psf_revet_same_curve_and_score',
                per_psf=[r.get('status') for r in fits],fits=fits)


def compare(a,config):
    path = OUT/'blind_scores.json'
    if sha(path)!=(OUT/'blind_scores.sha256').read_text().strip():
        raise ValueError('Blind scores changed before unblinding')
    blinded = read(path)
    truth = read(Path('/sealed/truth.json'))['targets']
    if [r['star_uid'] for r in blinded]!=[r['alias'] for r in truth]:
        raise ValueError('Blind scores and sealed labels differ in order or membership')
    previous_root = Path('/previous-curves')
    for name in ('canonical.npz','star_provenance.csv','ingest.json'):
        archived(previous_root/name)
    previous = Archive(previous_root)
    prior = {(r['star_uid'],r['kind']):r
             for r in read(archived(Path('/previous-verification/pixel_vetting.json')))}
    with sqlite3.connect('file:/sealed/phase_a.sqlite3?mode=ro&immutable=1',uri=True) as db:
        hashes = {r['alias']:r['sha256'] for (text,) in db.execute(
            "SELECT details FROM events WHERE stage='cold_scene_calibration' AND status='succeeded'")
                  if (r:=json.loads(text))}
    epoch = reference_epoch(config)
    rows = []
    evidence = {}
    with (tarfile.open('/sealed/catalogs.tar') as catalogs,
          tarfile.open(BLIND/'original_pixel_packs/cold_native_pixel_packs.tar') as packs,
          progress_run(OUT/'progress.sqlite3','known-objects-phase-b-compare') as log):
        rng,controls,sample = dry_run_cohort(previous)
        nulls = []
        for index in sample:
            curve = previous.curve(index)
            rng.permutation(len(curve[0]))  # Same row-permutation draw as Sprint B.
            if index in controls:
                nulls.append(dict(star_uid=previous.stars[index]['star_uid'],
                                  alerts=score_shuffled_quiet(curve,rng,config)))
        alert_count = sum(bool(row['alerts']) for row in nulls)
        write_json(OUT/'quiet_controls.json',dict(trials=nulls,alerts=alert_count))
        log('shuffled_quiet_controls','failed' if alert_count else 'succeeded',trials=len(nulls),alerts=alert_count)
        if alert_count or len(nulls)!=20:
            raise ValueError(f'Unexpected shuffled-control outcome: {alert_count}/{len(nulls)} alerts')
        for target,row in zip(truth,blinded,strict=True):
            alias = row['star_uid']
            receipts = json.load(catalogs.extractfile(f'catalog_cones/{alias}.json'))
            assert set(receipts['catalogs'])==ROSTER and receipts['complete_groups']==25
            t,_,_,arm = a.curve(row['index'])
            span = float(np.ptp(t[arm==0])) if len(t) else None
            p = (row['periodic'] or {}).get('period_h')
            cat = match(receipts['target'],receipts['catalogs'],epoch,
                        {name:receipts['context_radius_arcsec'] for name in receipts['catalogs']},p,span)
            alert = {k for k in ('periodic','dip') if (row[k] or {}).get('passed')}
            pixels = {}
            for kind in sorted(alert):
                item = dict(row,kind=kind,result=row[kind])
                pixels[kind] = (cold_pixels(a,target,item,packs,config,hashes) if target['role']=='cold'
                                else warm_pixels(a,target,item,prior,previous,config['pixel_vet_policy']))
            refs = target['period_hours_catalog'] or []
            kind = target['expected_class']
            prior_period = {'uncataloged':1.59095854,'rival_neighbor':1.677636}.get(kind)
            p_ref = refs[0] if refs else prior_period
            compatible = bool(p and p_ref and span and abs(1/p-1/p_ref)<=.5/span)
            if p and p_ref and span and kind.startswith('ECL'):
                compatible |= abs(1/p-2/p_ref)<=.5/span
            associations = cat['associations']
            identifiers = [r['identifier'] for r in associations if r['identifier']]
            catalog_id = target.get('catalog_id')
            expected_match = any(identifier.casefold()==catalog_id.casefold() for identifier in identifiers) if catalog_id else not associations
            if kind=='quiet':
                passed = not alert and not associations and bool(len(t))
                reason = 'quiet control' if passed else 'quiet control alerted or associated'
            elif kind=='catalog_veto':
                passed = expected_match
                reason = 'expected catalog veto' if passed else 'catalog veto missing'
            elif not len(t):
                passed,reason = False,'no usable light curve'
            elif not alert:
                passed,reason = False,'no passing alert'
            elif 'periodic' not in alert or not compatible:
                passed,reason = False,'period unresolved or outside reference lobe'
            elif not expected_match:
                passed,reason = False,'catalog expectation mismatch'
            else:
                passed = pixels['periodic']['two_psf_passed']
                reason = 'period and two PSFs pass' if passed else 'two-PSF localization unverified'
            found = f'{p:.4f}' if p is not None else '—'
            if p is not None and 'periodic' not in alert:
                found += ' (rejected)'
            if 'dip' in alert:
                found += f"; dip spacing {row['dip']['event_spacing_h']:.3f} h"
            pixel = ', '.join(f"{k}: {x['status']}" + (' (1 PSF)' if x.get('mode')=='one_frozen_phase_a_psf'
                      else ' (archived 2 PSFs)' if x.get('mode','').startswith('verified_archived') else '')
                      for k,x in pixels.items()) or '—'
            r = dict(alias=alias,star=target['exact_id'],reference_h=f'{p_ref:.4f}'+(' (Roman)' if prior_period else '')
                     if p_ref else '—',found_h=found,pixel=pixel,
                     catalog=catalog_id if catalog_id and expected_match else
                     (identifiers[0] if identifiers else f'{len(associations)} catalog matches' if associations else 'No variable match'),
                     verdict='PASS' if passed else 'FAIL',reason=reason)
            rows.append(r)
            evidence[alias] = dict(catalog=cat,pixels=pixels,reference_period_h=p_ref,period_in_reference_lobe=compatible,
                                   passing_branches=sorted(alert))
            log('unblinded_comparison','succeeded',alias=alias,verdict=r['verdict'])
    write_json(OUT/'comparison_details.json',evidence)
    with (OUT/'comparison.csv').open('w',newline='') as stream:
        writer=csv.DictWriter(stream,fieldnames=list(rows[0]))
        writer.writeheader()
        writer.writerows(rows)
    print((OUT/'comparison.csv').read_text(),end='')


def main():
    config = load_config(Path('/inputs/survey.json'))
    a = input_archive()
    if sys.argv[1]=='blind':
        blind(a,config)
    else:
        compare(a,config)


if __name__=='__main__':
    main()
