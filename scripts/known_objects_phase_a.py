"""Plan and preflight the locked 19-source Roman Dataset M validation."""
import argparse
import csv
from collections import defaultdict
import io
import json
import re
from pathlib import Path
import subprocess
import sys
from concurrent.futures import FIRST_COMPLETED, ThreadPoolExecutor, wait
import time

import numpy as np
import requests

from progress import progress_run
from roman_dense_cutouts import sha
from roman_lmc_class_io import write_json
from roman_lmc_17det_acquire import open_named_product
from roman_lmc_microstamps_transport import read_stamps
from roman_lmc_microstamps import TransportError
from roman_lmc_discovery_pixels import save_npz
from roman_lmc_microstamps_science import frame_for
from roman_lmc_17det_core import core_quality
from astropy.time import Time
from astropy.utils import iers
from stage_a_fetch_roman import load_config
from known_objects_phase_a_catalogs import freeze
from known_objects_phase_a_local import collect
from known_objects_phase_a_bundle import coverage, photo_rows, prepare, seal
from known_objects_phase_a_photometry import calibration, load_models, measure

REPO = Path('/repo')
SWEEP = Path('/roman-sweep')
OUTPUT = Path('/output')
MIB = 1024**2
HALF = 15
CUTOUT = 2 * HALF + 1
PID = 1018
ACQUISITION_WORKERS = 32
TAP = 'https://mast.stsci.edu/vo-tap/api/v0.1/caom/sync'
PUBLIC = 'stpubdata.s3.us-east-1.amazonaws.com/roman/public/1018/L2/'
VISITS = REPO / 'outputs/roman-independent-transits/metadata/visits_M.csv'
CANON = REPO / 'outputs/roman-lmc-class-search/20261213T174013Z'
B_RUN = REPO / 'outputs/roman-lmc-class-search/20261213T192505Z'
# Order, identifiers and supplied coordinates are part of the experiment.
COLD = (
    ('OGLE-LMC-DSCT-01398','WFI10',80.5027500,-69.5832222,'DSCT',2.094368),
    ('OGLE-LMC-DSCT-01336','WFI09',80.1772917,-69.2296667,'DSCT',2.420864),
    ('OGLE-LMC-DSCT-01464','WFI04',80.7569583,-69.3843611,'DSCT',1.978939),
    ('OGLE-LMC-DSCT-08933','WFI01',80.6064583,-69.5267222,'DSCT',1.656519),
    ('OGLE-LMC-DSCT-01348','WFI13',80.2647917,-69.8013333,'DSCT',2.536759),
    ('OGLE-LMC-ECL-31768','WFI14',79.8840000,-69.7759167,'ECL-C',6.689105),
    ('OGLE-LMC-ECL-47843','WFI17',79.9055833,-69.8749167,'ECL-NC',10.506864),
    ('OGLE-LMC-ECL-47699','WFI06',79.7646667,-69.3172222,'ECL-NC',10.803334),
    ('OGLE-LMC-ECL-48058','WFI02',80.1282500,-69.5209444,'ECL-NC',10.849133),
    ('OGLE-LMC-ECL-47620','WFI15',79.6920000,-69.7166667,'ECL-NC',11.549093),
    ('OGLE-LMC-RRLYR-11845','WFI09',80.0651250,-69.1921111,'RRc',5.965018),
)
LOCAL = (
    ('WFI06-18389','WFI06','Sf89befabddef1e9c',None,'RRab',11.2461456),
    ('WFI05-83636','WFI05','S7f58eab1c7d48bbc',None,'catalog_veto',None),
    ('WFI01-820','WFI01','S072718cc8acf02bb',(80.3740844,-69.5322668),'uncataloged',None),
    ('WFI09-180283','WFI09','S6ab20ef85b3cde26',None,'rival_neighbor',None),
    ('S9355deab87edc893','WFI01','S9355deab87edc893',(80.3892772,-69.5221503),'quiet',None),
    ('Sa74cb5076ff84c46','WFI02','Sa74cb5076ff84c46',(80.0629204,-69.4214420),'quiet',None),
    ('Sfb5705e2f979659d','WFI04','Sfb5705e2f979659d',(80.6328132,-69.3842575),'quiet',None),
    ('S92e3e8c29584f33f','WFI09','S92e3e8c29584f33f',(80.3631451,-69.1587310),'quiet',None),
)


def sealed(root, filename, manifest='SHA256SUMS'):
    path = root / filename
    expected = {p: h for h,p in (line.split('  ',1) for line in (root/manifest).read_text().splitlines())}
    assert expected[filename] == sha(path), path
    return path


def read_json(path):
    return json.loads(path.read_text())


def targets():
    stars = {s['star_uid']:s for s in read_json(sealed(CANON,'ingest.json'))['stars']}
    cohort = []
    for ident,det,ra,dec,kind,period in COLD:
        cohort.append(dict(exact_id=ident,detector=det,ra_deg=ra,dec_deg=dec,role='cold',
                           expected_class=kind,published_period_h=period))
    for ident,det,uid,xy,kind,period in LOCAL:
        star = stars[uid]
        exact = (star['ra_deg'],star['dec_deg'])
        if xy is not None:
            assert max(map(abs,np.subtract(xy,exact))) < 5.1e-8, (ident,xy,exact)
        ra,dec = xy or exact
        cohort.append(dict(exact_id=ident,detector=det,star_uid=uid,ra_deg=ra,dec_deg=dec,role='local',
                           expected_class=kind,published_period_h=period))
    assert len({r['exact_id'] for r in cohort}) == 19
    return [dict(row,alias=f'VAL-{i:02}') for i,row in enumerate(cohort,1)]


def official():
    path = sealed(REPO/'outputs/roman-independent-transits/metadata','visits_M.csv') if (
        REPO/'outputs/roman-independent-transits/metadata/SHA256SUMS').is_file() else VISITS
    expected = read_json(sealed(SWEEP/'archives/20261211T134603Z','visit_freeze.json','RUN_SHA256SUMS'))['official_sha256']
    assert sha(path)==expected, path
    with path.open(encoding='utf-8-sig') as stream:
        rows = {r['visit_id']:r for r in csv.DictReader(stream)
                if r['exposure_type']=='WFI_IMAGE' and r['filters']=='F146×1'}
    assert len(rows)==795
    return rows


def mast_metadata():
    query = ("SELECT obs_id,s_region,MIN(t_min) AS t_min "
             "FROM ivoa.obscore WHERE obs_collection='ROMAN' AND calib_level=2 "
             "AND (obs_id LIKE 'r010180100300100%_0001_wfi%_f146' "
             "OR obs_id LIKE 'r010180200100100%_0001_wfi%_f146') "
             "GROUP BY obs_id,s_region")
    params = dict(REQUEST='doQuery',LANG='ADQL',FORMAT='csv',MAXREC=30000,QUERY=query)
    response = requests.get(TAP,params=params,timeout=(10,45))
    response.raise_for_status()
    rows = csv.DictReader(io.StringIO(response.text))
    assert {'obs_id','s_region','t_min'} == set(rows.fieldnames or []), response.text[:180]
    records = list(rows)
    if len(records) >= 30000:
        raise ValueError("MAST response reached MAXREC and may be incomplete")
    return records,response.url


def unit_vectors(coords):
    ra,dec = np.deg2rad(np.asarray(coords)).T
    return np.stack((np.cos(ra)*np.cos(dec), np.sin(ra)*np.cos(dec), np.sin(dec)),axis=-1)


def contains(poly, point):
    vals = re.fullmatch(r'POLYGON(?: ICRS)?\s+([.\d\s+-]+)',poly)
    if vals is None:
        raise ValueError(f'Expected calibrated detector polygon, got {poly!r}')
    corners = unit_vectors(np.array(list(map(float,vals[1].split()))).reshape(-1,2))
    normals = np.cross(corners,np.roll(corners,-1,axis=0))
    return bool(np.all((normals@point)*(normals@corners.mean(axis=0))>0))


def local_headers():
    archives = SWEEP/'archives'
    index = {}
    for root in (archives/'20261211T134603Z',archives/'detector-vetting/20261211T231125Z'):
        manifest = root/('RUN_SHA256SUMS' if root.name=='20261211T134603Z' else 'SHA256SUMS')
        for digest,path in (line.split('  ',1) for line in manifest.read_text().splitlines()):
            match = re.fullmatch(r'detectors/(WFI\d{2})/headers/(\d{19})\.asdf',path)
            if match and (root/path).is_file():
                index[match.groups()] = (str(root/path),digest)
    auxiliaries = (
        (SWEEP/'work/precision-holdout/20261212T013414Z/headers','WFI06'),
        (REPO/'tmp/roman-lmc-discovery/repeat-audit/micro-headers','WFI09'),
        (REPO/'tmp/roman-lmc-new-leads/20261213T013838Z/WFI02/headers','WFI02'),
        (REPO/'tmp/roman-lmc-new-leads/20261213T013838Z/WFI04/headers','WFI04'),
        (SWEEP/'work/source-820-independent/20261212T030500Z/headers','WFI01'),
        (SWEEP/'work/source-820-mode-repeat/20261212T061000Z/headers','WFI01'),
    )
    for directory,detector in auxiliaries:
        for path in directory.glob('*.json'):
            if path.name.startswith('.'):
                continue
            item=read_json(path)
            digest=item.get('header_sha256') or item.get('sha256')
            visit=item.get('visit')
            header=path.with_suffix('.asdf')
            if visit and digest and header.is_file():
                index.setdefault((detector,visit),(str(header),digest))
    return index


def build_plan(log):
    cohort = targets()
    visits = official()
    raw,request_url = mast_metadata()
    write_json(OUTPUT/'mast_metadata_receipt.json',dict(url=request_url,rows=raw))
    parsed = {}
    for r in raw:
        key = re.fullmatch(r'r(01018\d{14})_0001_(wfi\d{2})_f146',r['obs_id'],re.I)
        if key is None or key[1] not in visits or not r['s_region']:
            continue
        identifier=key[1],key[2].upper()
        if identifier in parsed and parsed[identifier]['s_region']!=r['s_region']:
            raise ValueError(f'Conflicting detector footprint {identifier}')
        parsed[identifier]=r
    headers=local_headers()
    records=[]
    for t in cohort[:11]:
        point=unit_vectors([(t['ra_deg'],t['dec_deg'])])[0]
        target_count=0
        for (visit,det),r in sorted(parsed.items(),key=lambda x:visits[x[0][0]]['start_utc']):
            if det!=t['detector'] or not contains(r['s_region'],point):
                continue
            path,digest=headers.get((det,visit),(None,None))
            product=r['obs_id']+'_cal.asdf'
            records.append(dict(tile_id=t['alias'],program_id=str(PID),visit=visit,
                                detector=det,utc=visits[visit]['start_utc'],filter='F146',
                                data_uri=f'mast:ROMAN/product/{product}',product=product,header_wcs_overlaps=True,
                                exact_native_wcs_pending=True,
                                local_header=path,local_header_sha256=digest))
            target_count+=1
        if target_count<150:
            raise ValueError(f'Only {target_count} MAST footprint exposures for {t["alias"]}')
        log('manifest_target','succeeded',alias=t['alias'],exposures=target_count)
    config=load_config(REPO/'configs/lmc_commissioning_m.json')
    spec=config['stage_a_fetch']
    spec['sky_tiles']=[dict(tile_id=r['alias'],ra_deg=r['ra_deg'],dec_deg=r['dec_deg'],radius_arcmin=1.)
                       for r in cohort[:11]]
    spec['byte_range_cutout'].update(width_px=CUTOUT,height_px=CUTOUT)
    spec['max_local_disk_gb']=2.
    write_json(OUTPUT/'stage_a_manifest.json',records)
    write_json(OUTPUT/'stage_a_budget_config.json',config)
    small=json.loads(json.dumps(config))
    small['stage_a_fetch']['max_local_disk_gb']=.0001
    write_json(OUTPUT/'stage_a_low_cap_config.json',small)
    command=[sys.executable,str(REPO/'scripts/stage_a_fetch_roman.py'),'--mock-manifest',str(OUTPUT/'stage_a_manifest.json')]
    cap=subprocess.run([*command,'--config',str(OUTPUT/'stage_a_low_cap_config.json')],capture_output=True,text=True)
    assert cap.returncode!=0 and 'DiskBudgetExceeded' in cap.stderr, (cap.returncode,cap.stderr)
    guard=subprocess.run([*command,'--config',str(OUTPUT/'stage_a_budget_config.json')],check=True,capture_output=True,text=True)
    report=dict(**json.loads(guard.stdout),low_cap_exit_code=cap.returncode,low_cap_error=cap.stderr.splitlines()[-1],
                selected_exposures=len(records),mast_detector_rows=len(parsed),official_visit_sha256=sha(VISITS),
                local_header_exposures=sum(r['local_header'] is not None for r in records))
    write_json(OUTPUT/'stage_a_budget.json',report)
    log('disk_cap','succeeded',**report)


def open_remote(row):
    network_errors=(requests.RequestException,TransportError,RuntimeError)
    failures=[]
    for pin in (PUBLIC+row['product'],None):
        try:
            with requests.Session() as session:
                remote,wcs,prefix,identity=open_named_product(session,row['product'],row['visit'],
                                                             row['detector'],'F146',pinned_cloud=pin)
                yield remote,wcs,prefix,identity
                return
        except network_errors as error:
            failures.append(f'{type(error).__name__}: {error}')
    raise RuntimeError(f'No range transport for {row["product"]}: {failures}')


def cutout_probe(row,target):
    start=time.monotonic()
    for remote,wcs,prefix,identity in open_remote(row):
        xy=np.asarray(wcs.invert(target['ra_deg'],target['dec_deg'],with_bounding_box=False),dtype=float)
        if not np.all(np.isfinite(xy)):
            raise ValueError(f'Nonfinite WCS for {row["product"]}')
        origin=np.rint(xy).astype(int)-HALF
        if np.any(origin<0) or np.any(origin+CUTOUT>4088):
            raise ValueError(f'{row["product"]} lacks a complete {CUTOUT}-pixel stamp')
        pixels=read_stamps(prefix,remote.read,remote.size,[(*origin,*(origin+CUTOUT))],read_ahead=1024**2)
        assert set(pixels)=={'data','err','dq'} and all(v.shape==(1,CUTOUT,CUTOUT) for v in pixels.values())
        return dict(alias=row['tile_id'],product=row['product'],visit=row['visit'],detector=row['detector'],
                    range_bytes=remote.transferred,full_object_bytes=remote.size,etag=identity['etag'],
                    finite_pixels=int(np.count_nonzero(np.isfinite(pixels['data']))),
                    elapsed_seconds=time.monotonic()-start)


def probe(log):
    records=read_json(OUTPUT/'stage_a_manifest.json')
    roster={r['alias']:r for r in targets()}
    jobs=[]
    for alias in roster:
        rows=[r for r in records if r['tile_id']==alias]
        if rows:jobs.append((rows[len(rows)//2],roster[alias]))
    with ThreadPoolExecutor(max_workers=5) as pool:
        tasks=[pool.submit(cutout_probe,r,t) for r,t in jobs]
        output=[]
        for task in tasks:
            receipt=task.result()
            output.append(receipt)
            log('range_cutout_probe','succeeded',**receipt)
    write_json(OUTPUT/'transport_preflight.json',output)
    print(json.dumps(output,indent=2))


def native_times(prefix, target, mid_utc):
    match = re.search(rb'\bephemeris: \{([^}]+)\}',prefix)
    if match is None:
        raise ValueError('Roman header has no spacecraft ephemeris')
    e = dict(tuple(field.strip().split(': ', 1)) for field in match[1].decode().split(','))
    if e['ephemeris_reference_frame'] != 'ICRS/BCRS':
        raise ValueError('Unrecognized spacecraft ephemeris frame')
    state_time = Time(float(e['time']), format='mjd', scale='utc')
    mid = Time(mid_utc, format='isot', scale='utc')
    elapsed = (mid - state_time).sec
    if abs(elapsed) >= 300:
        raise ValueError('Spacecraft state is too far from exposure midpoint')
    position = np.array([float(e[f'spatial_{axis}']) + elapsed * float(e[f'velocity_{axis}'])
                         for axis in 'xyz'])
    unit = unit_vectors([(target['ra_deg'],target['dec_deg'])])[0]
    correction_days = (position @ unit) / (299792.458 * 86400)
    jd_zero = 2461374.5
    days = (mid.tdb.jd1 - jd_zero) + mid.tdb.jd2 + correction_days
    return float(jd_zero + days), float(days * 24.)


def capture(job, roster, clocks, directory):
    row = job[0]
    destination = directory / f'{row["product"]}.npz'
    checkpoint = destination.with_suffix('.json')
    if checkpoint.is_file():
        receipt = read_json(checkpoint)
        if receipt['aliases'] != [r['tile_id'] for r in job]:
            raise ValueError(f'Frozen alias membership changed for {destination.name}')
        if 'sha256' in receipt and sha(destination) != receipt['sha256']:
            raise ValueError(f'Checkpoint checksum failed for {destination.name}')
        return receipt
    if destination.is_file():
        raise ValueError(f'Orphaned pack without verification receipt: {destination.name}')
    for remote, wcs, prefix, identity in open_remote(row):
        positions, bounds, timing, statuses = [], [], [], []
        for item in job:
            target = roster[item['tile_id']]
            xy = np.array(wcs.invert(target['ra_deg'],target['dec_deg'],with_bounding_box=False), dtype=float)
            if not np.all(np.isfinite(xy)) or np.any(xy < HALF) or np.any(xy > 4087 - HALF):
                statuses.append(dict(alias=item['tile_id'], status='outside_complete_native_stamp'))
                continue
            origin = np.rint(xy).astype(int) - HALF
            bounds.append((*origin, *(origin+CUTOUT)))
            positions.append(xy)
            timing.append(native_times(prefix, target, clocks[item['visit']]))
            statuses.append(dict(alias=item['tile_id'], status='verified',stamp_index=len(positions)-1))
        receipt = dict(product=row['product'],visit=row['visit'],detector=row['detector'],
                       aliases=[r['tile_id'] for r in job],targets=statuses,full_object_bytes=remote.size,
                       etag=identity['etag'])
        if bounds:
            images = read_stamps(prefix,remote.read,remote.size,bounds,read_ahead=1024**2)
            origins = np.array(bounds)[:, :2]
            centers = np.array(positions)
            for item in statuses:
                if item['status'] != 'verified':
                    continue
                index = item['stamp_index']
                good,saturated = core_quality(frame_for(images,index), centers[index]-origins[index])
                item.update(core_usable=good,saturated=saturated)
            save_npz(destination,**images,origins=origins,centers=centers, bjd_tdb=np.array(timing)[:,0],
                     t_hr=np.array(timing)[:,1],wcs_asdf_prefix=np.frombuffer(prefix,dtype=np.uint8))
            with np.load(destination) as saved:
                if not all(np.array_equal(saved[k],v,equal_nan=True) for k,v in images.items()):
                    raise ValueError(f'Native stamp read-back mismatch for {destination.name}')
            receipt.update(pack=destination.name,sha256=sha(destination),retained_bytes=destination.stat().st_size)
        receipt['network_bytes'] = remote.transferred
        write_json(checkpoint,receipt)
        return receipt


def acquire(log,controls=False):
    iers.conf.auto_download = False
    roster = {r['alias']:r for r in targets()}
    manifest_name = 'control_range_manifest.json' if controls else 'stage_a_manifest.json'
    rows = read_json(OUTPUT/manifest_name)
    directory = OUTPUT/('control_packs' if controls else 'packs')
    directory.mkdir(exist_ok=True)
    clock_file = sealed(REPO/'outputs/roman-lmc-180283-review/20261212T140500Z','clock.csv')
    with clock_file.open() as stream:
        clock = {row['visit']:row['mid_utc'] for row in csv.DictReader(stream)}
    groups = defaultdict(list)
    for row in rows:
        groups[row['product']].append(row)
    jobs = iter(sorted(groups.values(),key=lambda group:(group[0]['utc'],group[0]['detector'])))
    budget = read_json(OUTPUT/'stage_a_budget.json')['budget_bytes']
    sibling = OUTPUT/('packs' if controls else 'control_packs')
    used = sum(path.stat().st_size for location in (directory,sibling) for path in location.glob('*.npz'))
    already_counted = {path.stem for path in directory.glob('*.npz')}
    work = {}
    attempts = defaultdict(int)
    failures = []
    workers = 12 if controls else ACQUISITION_WORKERS
    with ThreadPoolExecutor(max_workers=workers) as pool:
        def submit(job):
            attempts[job[0]['product']] += 1
            work[pool.submit(capture,job,roster,clock,directory)] = job

        for _ in range(min(workers,len(groups))):
            submit(next(jobs))
        while work:
            done,_ = wait(work,return_when=FIRST_COMPLETED)
            for task in done:
                job = work.pop(task)
                product = job[0]['product']
                try:
                    receipt = task.result()
                except (TransportError, requests.RequestException, RuntimeError) as exc:
                    if attempts[product] < 3:
                        log('cutout_retry','started',product=product,error=str(exc))
                        submit(job)
                        continue
                    failures.append(dict(product=product,error=str(exc)))
                    log('native_cutout','failed',**failures[-1])
                else:
                    if product not in already_counted:
                        used += receipt.get('retained_bytes',0)
                    if used >= budget:
                        raise ValueError(f'Native pack budget reached {used} of {budget} bytes')
                    log('native_cutout','succeeded',**receipt)
                job = next(jobs,None)
                if job is not None:
                    submit(job)
    status = 'control_acquisition_status.json' if controls else 'acquisition_status.json'
    write_json(OUTPUT/status,dict(failures=failures,products=len(groups),
                                                    measured_retained_bytes=sum(p.stat().st_size for p in directory.iterdir())))
    if failures:
        raise RuntimeError(f'{len(failures)} products exhausted native range retries')
    if not controls:
        calibrate(log)


def cover_controls(log):
    controls = [r for r in targets() if r['alias'] in ('VAL-17','VAL-18')]
    decisions = read_json(sealed(CANON,'ingest.json'))['stars']
    roster = {star['star_uid']:i for i,star in enumerate(decisions)}
    official_rows = official()
    source = read_json(OUTPUT/'mast_metadata_receipt.json')['rows']
    lookup = {r['obs_id']:r for r in source}
    root = OUTPUT/'control_range_manifest.json'
    rows = []
    with np.load(sealed(CANON,'canonical.npz')) as canonical:
        slots = canonical['offsets']
        sequence = canonical['visits']
        visit_index = canonical['visit']
        for target in controls:
            i = roster[target['star_uid']]
            point = unit_vectors([(target['ra_deg'],target['dec_deg'])])[0]
            for visit in sequence[visit_index[slots[i]:slots[i+1]]]:
                visit = str(visit)
                product = f'r{visit}_0001_{target["detector"].lower()}_f146'
                meta = lookup[product]
                if not contains(meta['s_region'],point):
                    raise ValueError(f'Existing control observation outside MAST footprint: {product}')
                rows.append(dict(tile_id=target['alias'],program_id=str(PID),visit=visit,detector=target['detector'],
                                 utc=official_rows[visit]['start_utc'],filter='F146',product=product+'_cal.asdf',
                                 data_uri=f'mast:ROMAN/product/{product}_cal.asdf',header_wcs_overlaps=True,
                                 exact_native_wcs_pending=True))
    write_json(root,rows)
    config = read_json(OUTPUT/'stage_a_budget_config.json')
    config['stage_a_fetch']['sky_tiles'].extend(dict(tile_id=r['alias'],ra_deg=r['ra_deg'],dec_deg=r['dec_deg'],
                                                    radius_arcmin=1.) for r in controls)
    guarded = OUTPUT/'combined_stage_a_budget_config.json'
    write_json(guarded,config)
    manifest = OUTPUT/'combined_stage_a_manifest.json'
    write_json(manifest,read_json(OUTPUT/'stage_a_manifest.json')+rows)
    command = [sys.executable,str(REPO/'scripts/stage_a_fetch_roman.py'),'--mock-manifest',str(manifest),
               '--config',str(guarded)]
    result = subprocess.run(command,check=True,capture_output=True,text=True)
    report = dict(**json.loads(result.stdout),authorized_control_visits=len(rows))
    write_json(OUTPUT/'combined_stage_a_budget.json',report)
    log('authorized_control_disk_guard','succeeded',**report)
    acquire(log,controls=True)

def calibrate(log):
    rows = read_json(OUTPUT/'stage_a_manifest.json')
    probes_path = OUTPUT/'transport_preflight.json'
    probes = {p['alias']:p['product'] for p in read_json(probes_path)} if probes_path.is_file() else {}
    by_target = defaultdict(list)
    for row in rows:
        by_target[row['tile_id']].append(row)
    roster = {r['alias']:r for r in targets()}
    directory = OUTPUT/'calibration'
    directory.mkdir(exist_ok=True)
    with ThreadPoolExecutor(max_workers=4) as pool:
        jobs = []
        for alias, candidates in by_target.items():
            reference = next((r for r in candidates if r['product']==probes.get(alias)),candidates[len(candidates)//2])
            ix = np.unique(np.linspace(0,len(candidates)-1,min(len(candidates),24),dtype=int))
            training = [candidates[i] for i in ix if candidates[i]['visit']!=reference['visit']]
            jobs.append(pool.submit(calibration,reference,roster[alias],open_remote,directory,log,training))
        for job in jobs:
            job.result()


def photometry(log):
    models = load_models(OUTPUT/'calibration')
    if set(models)!={t['alias'] for t in targets() if t['role']=='cold'}:
        raise ValueError('A cold target is missing its independent local ePSF')
    measure(OUTPUT/'packs',models,OUTPUT/'photometry',log)


def main():
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument('stage',choices=('plan','probe','acquire','controls','catalogs','calibrate','photometry','local',
                                       'status','bundle'))
    parser.add_argument('--run',required=True)
    args=parser.parse_args()
    if args.stage=='status':
        print(json.dumps(coverage(OUTPUT,targets(),photo_rows(OUTPUT)),indent=2))
        return
    with progress_run(OUTPUT/'progress.sqlite3',f'known-objects-phase-a-{args.stage}') as log:
        dict(plan=build_plan,probe=probe,acquire=acquire,controls=cover_controls,
             calibrate=calibrate,photometry=photometry,
             local=lambda log:collect([r for r in targets() if r['role']=='local'],OUTPUT/'local_anchors',log),
             bundle=lambda log:prepare(OUTPUT,targets(),args.run,log),
             catalogs=lambda log:freeze(OUTPUT,targets(),log))[args.stage](log)
    if args.stage=='bundle':
        seal(OUTPUT)


if __name__=='__main__':
    main()
