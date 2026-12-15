"""Apply the existing Roman finders to incidental stars in archived WFI09 stamps."""
from pathlib import Path
import json
import sys
import resource
import sqlite3
import asdf
import numpy as np
from astropy.stats import sigma_clipped_stats
from scipy.spatial import cKDTree

from progress import progress_run
from real_photometry import sources
from roman_lmc_class_io import write_json
from roman_lmc_class_ingest import clock_arrays, unit_vectors, RADIUS
from roman_lmc_confirmation import archived
from roman_lmc_discovery_pixels import batch_apertures
from roman_lmc_studentized_holdout import DISCOVERY, DISCOVERY_SHA, HEADERS, project, model_arrays
from roman_verification_archive import sha, rows, read

OUT = Path('/output')
ORIGINAL = Path('/original')
CLASS = Path('outputs/roman-lmc-class-search/20261213T174013Z')
CONFIG = Path('configs/lmc_commissioning_m.json')


def inputs():
    lock = read(archived(ORIGINAL/'holdout_freeze.json'))
    acquisition = read(archived(ORIGINAL/'holdout_acquisition.json'))
    assert acquisition['freeze_sha256'] == sha(ORIGINAL/'holdout_freeze.json')
    assert len(lock['visits']) == acquisition['verified'] == 438
    return lock, acquisition['results']


def load_pack(row, receipt):
    path = Path('/native')/(row['visit']+'.npz')
    assert receipt['visit'] == row['visit'] and sha(path) == receipt['sha256'], path
    with np.load(path) as z:
        return {k:z[k] for k in ('data','err','dq','origins')}


def candidates(lock, log):
    """Detect on the separate planning frame, keeping one owner per detection."""
    assert sha(DISCOVERY) == DISCOVERY_SHA == lock['reference_sha256']
    xy = np.array([s['xy'] for s in lock['stars']])
    with asdf.open(DISCOVERY, lazy_load=True) as af:
        roman = af['roman']
        left, bottom = np.floor(xy.min(0)).astype(int)-18
        right, top = np.ceil(xy.max(0)).astype(int)+19
        rect = np.s_[bottom:top,left:right]
        im, err, dq = [np.array(roman[k][rect]) for k in ('data','err','dq')]
        bad = (dq!=0)|~np.isfinite(im)|~np.isfinite(err)|(err<=0)
        _, sky, noise = sigma_clipped_stats(im, mask=bad)
        cat, loc = sources(np.where(bad, 0., im-sky),bad,noise)
        loc += [left,bottom]
        distance, owner = cKDTree(xy).query(loc, p=np.inf)
        take = (distance<=12) & (np.linalg.norm(loc-xy[owner],axis=1)>=5) & (np.asarray(cat['flux'])>0)
        coords = np.column_stack(roman['meta']['wcs'](*loc[take].T))
    prior = rows(archived(CLASS/'star_provenance.csv'))
    tree = cKDTree(unit_vectors(np.array([[float(r['ra_deg']),float(r['dec_deg'])] for r in prior])))
    sep, _ = tree.query(unit_vectors(coords))
    new = sep>RADIUS
    log('independent_reference_detection','succeeded',reference=DISCOVERY_SHA,
        found=int(len(coords)),prior_within_quarter_arcsec=int((~new).sum()),new_positions=int(new.sum()))
    print('Off-center detections, outside earlier roster',len(coords),new.sum())
    return coords[new], owner[take][new], loc[take][new]


def extract(log):
    lock, receipts = inputs()
    world, owners, ref_xy = candidates(lock,log)
    models = model_arrays()
    patches = np.array([lock['stars'][i]['patch'] for i in owners])
    ids = [v['visit'] for v in lock['visits']]
    assert len(set(ids)) == 438
    mid, pos = clock_arrays(ids)
    times = mid[:,None]+pos@unit_vectors(world).T
    assert (np.diff(times,axis=0)>0).all()
    rates = np.full((*times.shape,2),np.nan)
    centers = np.empty((*times.shape,2))
    # Separate stamps with 10 masked pixels on each side, so sky annuli can
    # never borrow pixels from an adjacent stamp. Coordinates are x,y.
    for k,(row,receipt) in enumerate(zip(lock['visits'],receipts,strict=True)):
        pack = load_pack(row,receipt)
        centers[k] = project(HEADERS/(ids[k]+'.asdf'),row,world) - pack['origins'][owners]
        def strip(name, fill):
            return np.pad(pack[name],((0,0),(10,10),(10,10)),constant_values=fill).reshape(-1,53)
        im, err, dq = strip('data',0), strip('err',1).astype(float), strip('dq',1)
        bad = (dq!=0)|~np.isfinite(im)|~np.isfinite(err)|(err<=0)
        frame = (np.where(bad,0.,im),np.where(bad,1.,err),dq,bad,0.)
        use = ((centers[k]>=3.5)&(centers[k]<=28.5)).all(1)
        for name, model in models.items():
            ix = np.flatnonzero(use & (patches==name))
            xy = centers[k,ix]+10
            xy[:,1] += 53*owners[ix]
            rates[k,ix] = batch_apertures(frame,xy,model)[:,:2]
        if (k+1)%50==0 or k+1==len(ids):
            log('native_photometry','succeeded',verified_packs=k+1)
            print('Verified and extracted',k+1,flush=True)
    np.savez_compressed(OUT/'curves.npz',sky=world,owner=owners,reference_xy=ref_xy,
                        rates=rates,visit=ids,centers=centers,t=times)
    log('curves','succeeded',sha256=sha(OUT/'curves.npz'),stars=len(world),
        valid_measurements=int(np.isfinite(rates[:,:,0]).sum()))


def main():
    stage,parent = sys.argv[1:]
    with progress_run(OUT/'progress.sqlite3','roman_offcenter_'+stage) as log:
        log('inputs','succeeded',parent=parent,script=sha(Path(__file__)),config=sha(CONFIG))
        if stage=='extract':
            extract(log)
        elif stage=='vet':
            from roman_lmc_offcenter_vet import vet
            vet(Path('outputs/roman-lmc-offcenter')/parent,log)
        elif stage=='diagnose':
            from roman_lmc_offcenter_vet import diagnose
            diagnose(Path('outputs/roman-lmc-offcenter')/parent, log)
        elif stage=='search':
            from roman_lmc_offcenter_search import search
            search(Path('outputs/roman-lmc-offcenter')/parent,log)
        else:
            raise ValueError(stage)
        log('resources','succeeded',maxrss_kib=resource.getrusage(resource.RUSAGE_SELF).ru_maxrss)
    with sqlite3.connect(OUT/'progress.sqlite3') as db:
        assert db.execute('PRAGMA integrity_check').fetchall()==[('ok',)]
        assert not db.execute('PRAGMA foreign_key_check').fetchall()
    (OUT/'SHA256SUMS').write_text(''.join(f'{sha(p)}  {p.name}\n' for p in sorted(OUT.iterdir()) if p.is_file()))


if __name__=='__main__':
    main()
