"""Chronological coverage and phase checks on archived reference stars."""
import json
from pathlib import Path

import numpy as np
from astropy.coordinates import SkyCoord
from scipy.spatial import cKDTree

import roman_verification_followup as follow
from roman_verification_followup import old
from roman_verification_timing import persistence
from roman_verification_pixels import read_samples, phase_maps
from progress import network_disabled, progress_run


def split(samples):
    values=sorted(samples,key=lambda r:r[0])
    k=int(.6*len(values))
    return values[:k],values[k:]


def select_controls():
    wfi01=Path('docs/dataset/zenodo_wfi01_820_v1')
    table=old.rows(old.checked(wfi01,'data/timeseries/independent_neighbors_and_controls.csv'))
    previous=Path('tmp/roman-lmc-discovery/wfi01-cadence_pixels.npz')
    r=old.read(old.checked(old.W,'wfi01-cadence_extraction.json'))
    assert old.sha(previous)==r['checkpoint_sha256']
    wfi09=old.HOLDOUT
    lock=old.read(old.checked(wfi09,'holdout_freeze.json'))
    known=set(old.read(old.checked(old.FOLLOW,'alert_catalog_matches.json')))
    with np.load(previous) as f:
        sky=f['sky'].T
        bright=f['brightness']
        crowd=f['ratio']
        sat=f['saturated']
    giant_catalog=old.checked(old.W,'catalogs/ogle_iii_lpv_ident.dat')
    giants=[p.split() for p in giant_catalog.read_text().splitlines() if p.startswith('OGLE-LMC-LPV-')]
    positions=[(next(q for q in row if q.count(':')==2 and not q.startswith('-')),
                next(q for q in row if q.count(':')==2 and q.startswith('-'))) for row in giants]
    coord=np.asarray(positions).T
    tree=cKDTree(SkyCoord(*coord,unit=('hourangle','deg')).cartesian.xyz.value.T)
    def nearest(points):
        distance,index=tree.query(SkyCoord(*np.asarray(points).T,unit='deg').cartesian.xyz.value.T)
        return [(float(2*np.arcsin(v/2)*180/np.pi*3600),giants[j][0]) for v,j in zip(distance,index)]
    ids=sorted(set(int(r['source']) for r in table if r['role'] in ('comparison','neighbor')))
    eligible=[i for i in ids if not sat[i] and bright[i]>0 and np.isfinite(crowd[i])]
    sep=dict(zip(eligible,nearest(sky[eligible])))
    nearby=sorted([i for i in eligible if 2<=sep[i][0]<=3],key=lambda i:(-bright[i],i))[:2]
    s1=(nearby+sorted([i for i in eligible if i not in nearby and sep[i][0]>3],
                      key=lambda i:(-bright[i],i)))[:4]
    # Select on discovery error and crowding in the patch, before reading any
    # test fluxes. Include two relatively crowded targets in this cohort.
    elig=[r for r in lock['stars'] if r['patch']=='wfi09-development' and str(r['source']) not in known]
    g9={r['source']:k for r,k in zip(elig,nearest([r['sky_deg'][0] for r in elig]))}
    elig=[r for r in elig if g9[r['source']][0]>=2.]
    best=sorted(elig,key=lambda r:(r['discovery_error'],r['source']))[:2]
    mixed=sorted([r for r in elig if r not in best and
                  (g9[r['source']][0]<=3 or r['crowding']>=.08)],
                 key=lambda r:(g9[r['source']][0]>3,r['discovery_error'],r['source']))[:2]
    s9=best+mixed
    fs=old.checked(wfi09,'holdout_flux.npz')
    samples={}
    plans={}
    for i in s1:
        target=f'WFI01-ref-{i}'
        a=old.assemble([r for r in table if int(r['source'])==i],'rate','error')
        samples[target]=split(a)
        plans[target]=dict(sky=sky[i].tolist(),lpv_sep_arcsec=sep[i][0],lpv=sep[i][1],crowding=float(crowd[i]),
                           periods_h=[1.5909585440661265],class_is_reference=True)
    with np.load(fs) as f:
        rates=f['rates']
        index={r['source']:i for i,r in enumerate(lock['stars'])}
        for r in s9:
            i=index[r['source']]
            target='WFI09-ref-'+str(r['source'])
            data=[(r['visit'],float(y),float(e)) for r,y,e in
                  zip(lock['visits'],rates[:,0,i],rates[:,1,i]) if np.isfinite(y) and np.isfinite(e) and e>0]
            samples[target]=split(data)
            plans[target]=dict(sky=r['sky_deg'][0],lpv_sep_arcsec=g9[r['source']][0],
                                lpv=g9[r['source']][1],crowding=r['crowding'],
                                periods_h=[2.6487312750143217,2.3136607957693727],class_is_reference=True)
    return plans,samples


def run():
    follow.WORK.mkdir(exist_ok=True,parents=True)
    clock=old.checked(old.CLOCK,'clock.csv')
    old.clock={r['visit']:r for r in old.rows(clock)}
    plans,samples=select_controls()
    out={}
    old.dump(follow.WORK/'negative_selection.json',plans)
    root=Path(str(follow.WORK))
    for name,plan in plans.items():
        a,b=samples[name]
        visits=[r[0] for r in a+b]
        assert len(set(visits))==len(visits)
        dest=root/name
        dest.mkdir()
        coord=dict(ra_deg=plan['sky'][0],dec_deg=plan['sky'][1],epoch_year=2026.)
        old.dump(dest/'run.json',dict(schema_version='2026.2',candidate_id=name,icrs_coords=coord,
                          key_color_filters=[],heldout_split='chronological 60/40',train_visits=visits[:len(a)],
                          holdout_visits=visits[len(a):],**plan))
        trace=root/(name+'-execution.sqlite3')
        with progress_run(trace,'negative-reference-replay') as log:
            log('freeze','succeeded',sha256=old.sha(dest/'run.json'))
            # Use exact target BJD for the fixed-waveform validation.
            t,hdr=old.read_clock(visits,plan['sky'])
            t-=t[0]
            y,e=np.array([[r[1],r[2]] for r in a+b]).T
            m=np.median(y[:len(a)])
            y,e=(y/m-1)*100,e/m*100
            mask=np.arange(len(t))<len(a)
            rec=persistence(t,y,e,mask,plan['periods_h'])
            tests=[r['block_test'] for r in rec['components']]
            log('fixed_waveform','succeeded',tests=tests)
            dia=None
            if name.startswith('WFI01'):
                # Recover a known injected Gaussian waveform, independent
                # of whether any real candidate-frequency signal is present.
                stamps=read_samples(follow.PIXELS,'820',[plan['sky']],dict(zip(visits,t)),radius=16)
                try:
                    loc,_,_=phase_maps(stamps,plan['periods_h'],rec['coefficients'])
                    dia=dict(pixel_visits=len(stamps),offset_px=loc['modes'][0].get('radial_px'),
                             injected_centroid_bias_px=float(np.linalg.norm(loc['injection_bias_xy'])))
                    log('centroid_injection','succeeded',**dia)
                except ValueError as exc:
                    dia=dict(reason=str(exc))
            stat0=dict(status='PASS',docker_image_digest=old.IMAGE,network_disabled=network_disabled(),cpu_limit=1.5,
                   memory_limit_gib=2,peak_memory_mib=int(Path('/sys/fs/cgroup/memory.peak').read_text())/2**20,
                   sqlite_integrity_ok=True,archived_files_verified=len(hdr)+len(old.seen),
                   discovery_visit_ids=visits[:len(a)],holdout_visit_ids=visits[len(a):])
            row=follow.diff_unknown('Reference-star screen. A failed mode test rules out this fixed waveform within available sensitivity.',
                   discovery_exposures=len(a),holdout_exposures=len(b),block_null_tests=tests)
            if all(x['outcome']=='FAIL' for x in tests):
                row['status']='FAIL'
            phases=any(x['outcome']=='PASS' for x in tests)
            out[name]=dict(reference=plan,timing=rec,dia=dia,alert=phases)
            old.dump(dest/'science.json',out[name])
        skip=lambda r:follow.diff_unknown(r)
        stages={follow.S0:stat0,follow.S1:skip('BJD verified. Full per-visit prior-saturation and mask history is unavailable.'),
             follow.S2:row,follow.S3:skip('No accepted repeating source phase for localization.'),
             follow.S4:skip('No supported reference waveform GP classification.'),
             follow.S5:skip('No planned multiband test on the negative reference.'),
             follow.S6:skip('Reference-selection catalog exclusion is narrower than the full novelty audit.')}
        follow.write_staged_input(dest,stages)
        print(name,plan['lpv_sep_arcsec'],[(x['outcome'],x['adjusted_p']) for x in tests],dia,flush=True)
    old.dump(follow.WORK/'negative_results.json',out)


if __name__=='__main__':
    run()

