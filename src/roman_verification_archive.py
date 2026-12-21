"""Retrospective protocol replay on prepared Roman photometry and sealed catalogs."""
import csv
import hashlib
import json
import re
from pathlib import Path

import numpy as np
from astropy.time import Time
from functools import lru_cache

D = Path('docs/dataset')
W = Path('outputs/roman-lmc-discovery')
CLOCK = Path('outputs/roman-lmc-180283-review/20261212T140500Z')
HOLDOUT = Path('outputs/roman-lmc-holdout/20261211T044638Z')
FOLLOW = Path('outputs/roman-lmc-followup/20261211T052729Z')
IMAGE = 'sha256:9665fba5e966ddf97c20b23ab5e60f09f3c680f648aabf1b05d49bc8ec462d0c'
HEADERS = Path('tmp/roman-lmc-discovery/repeat-audit/micro-headers')
STAGED_STATES = Path('outputs/roman-verification-replay/roman-six-replay-20261212/scripts/spacecraft.json')
FILTERS = [f'F{v}' for v in ('062', '087', '106', '129', '146', '158', '184', '213')]
BLOCK = .5
seen = {}
clock = {}  # visit -> clock.csv row, assigned by the calling module before use


def sha(path):
    with path.open('rb') as stream:
        return hashlib.file_digest(stream, 'sha256').hexdigest()

def checked(base, name):
    path = base / name
    manifest = dict((n, h) for h,n in (s.split('  ',1) for s in (base/'SHA256SUMS').read_text().splitlines()))
    digest = sha(path)
    assert manifest[name] == digest, path
    seen[str(path)] = digest
    return path

def read(path):
    return json.loads(path.read_text())

def dump(path, obj):
    path.write_text(json.dumps(obj, indent=2, allow_nan=False)+'\n')

def rows(path):
    with path.open(newline='') as f:
        return list(csv.DictReader(f))

def assemble(group, flux, error):
    return [(r['visit'], float(r[flux]), float(r[error])) for r in group
            if r.get(flux) and r.get(error) and float(r[error]) > 0]

def configure(target):
    if target == 'dsct':
        screen = json.loads(Path('outputs/roman-verification-replay/roman-six-replay-20261212/scripts/known_screen.log').read_text().splitlines()[-1])
        obj = next(r for r in screen if r['name'] == 'OGLE-LMC-DSCT-08557')
        name, pos, sep = obj['name'], obj['sky'], obj['sep_arcsec']
        cat = checked(W, 'catalogs/dsct_dsct.dat')
        line = next(x for x in cat.read_text().splitlines() if x.startswith(name+' '))
        periods = [24*float(line[36:46])]
        patch = obj['patch']
        checkpoint = Path('tmp/roman-lmc-discovery') / (patch+'_pixels.npz')
        digest = sha(checkpoint)
        assert read(checked(W, patch+'_extraction.json'))['checkpoint_sha256'] == digest
        seen[str(checkpoint)] = digest
        with np.load(checkpoint) as a:
            i = obj['i']
            assert np.allclose(a['sky'][:,i],pos)
            data = [(str(v), float(f), float(e)) for v,f,e in
                    zip(a['visit'],a['flux'][:,i],a['error'][:,i])
                    if np.isfinite(f) and np.isfinite(e) and e>0]
        kind = 'δ Scuti'
    elif target == 'rrlyr':
        name = 'OGLE-LMC-RRLYR-12442'
        freeze = read(checked(HOLDOUT, 'holdout_freeze.json'))
        i, = [i for i,r in enumerate(freeze['stars']) if r['source']==223189]
        catalogrow, = [r for r in rows(checked(HOLDOUT, 'holdout_cohort.csv')) if r['source']=='223189']
        pos = [float(catalogrow[k]) for k in ('sky_ra','sky_dec')]
        with np.load(checked(HOLDOUT, 'holdout_flux.npz')) as a:
            assert a['rates'].shape==(len(freeze['visits']),2,len(freeze['stars']))
            data = [(r['visit'], float(f), float(e)) for r,f,e in
                    zip(freeze['visits'],a['rates'][:,0,i],a['rates'][:,1,i])
                    if np.isfinite(f) and np.isfinite(e) and e>0]
        match, = read(checked(FOLLOW, 'alert_catalog_matches.json'))['223189']['matches']
        assert match['identifier']==name
        sep = match['separation_arcsec']
        line = next(x for x in checked(W,'catalogs/rrlyr_RRab.dat').read_text().splitlines() if x.startswith(name+' '))
        periods = [24*float(line.split()[3])]
        kind = 'RR Lyrae (RRab)'
    else:
        path = D / ('zenodo_lmc_1272_v1' if target=='1272' else 'zenodo_wfi01_820_v1' if target=='820' else f'zenodo_wfi09_{target}_v1')
        build = read(checked(path,'provenance/build.json'))
        name, pos, sep, kind = build['source'], [build['ra_deg'],build['dec_deg']], None, 'Discovery object'
        if target=='820':
            fixed = read(checked(path,'data/derived/independent_period_report.json'))['primary']['fixed_period']
            periods = [fixed['period_hours']]
            first = assemble(rows(checked(path,'data/timeseries/discovery.csv')),'relative_flux','error')
            second = assemble(rows(checked(path,'data/timeseries/independent_target.csv')),'relative_flux','relative_error')
            first = [(v,1+f,e) for v,f,e in first]
        elif target=='1272':
            periods = []
            series = [r for r in rows(checked(path,'data/timeseries/target.csv'))
                      if r['usable']=='True' and r['model']=='components_3']
            first,second = [assemble([r for r in series if r['sample']==part],'flux','effective_error')
                            for part in ('discovery','holdout')]
        else:
            series = [r for r in rows(checked(path,'data/timeseries/native_target.csv'))
                      if r['usable']=='True' and r['model']=='wcs_native' and r['detector']=='WFI09']
            first,second = [assemble([r for r in series if r['cohort']==part],'flux','flux_error')
                            for part in ('wfi09_discovery','wfi09_additional')]
            if target=='184508':
                freeze = read(checked(path,'data/derived/phase_transfer_freeze.json'))['original_to_additional']
                periods = freeze['periods_hours']
            else:
                freeze = read(checked(path,'data/derived/strict/wfi08_transfer_freeze.json'))
                periods = [freeze['period_hours']]
        return name, pos, sep, kind, periods,first,second,path
    data.sort()
    # Discovery and test visits are disjoint. Interleaving whole half-hour
    # blocks gives both controls phase coverage. This is same-field validation.
    hours = np.array([float(clock[v]['bjd_tdb']) for v,_,_ in data])*24
    arm = np.floor((hours-hours[0]+1e-6)/BLOCK).astype(int)%2
    return name,pos,sep,kind,periods,[r for r,a in zip(data,arm) if a==0],[r for r,a in zip(data,arm) if a==1],None

@lru_cache(maxsize=795)
def spacecraft(v, digest):
    if STAGED_STATES.is_file() and v in staged_states():
        row = staged_states()[v]
        assert row[4] == digest
        return row
    paths = (CLOCK/'headers'/f'{v}.asdf', HEADERS/f'{v}.asdf')
    p = next(p for p in paths if p.is_file())
    data = p.read_bytes()
    h = hashlib.sha256(data).hexdigest()
    assert h == digest, v
    match = re.search(rb'\bephemeris: \{([^}]+)\}',data)
    e = dict([tuple(x.strip().split(': ',1)) for x in match[1].decode().split(',')])
    from roman_bjd_tdb import icrs_barycentric_state
    pos, vel = icrs_barycentric_state(
        [float(e['spatial_'+k]) for k in 'xyz'],
        [float(e['velocity_'+k]) for k in 'xyz'],
        e['ephemeris_reference_frame'])
    return (e['time'], list(pos), list(vel), str(p), h)

@lru_cache(maxsize=1)
def staged_states():
    """Batch extracted metadata. stage_headers.py verified each source header."""
    return read(STAGED_STATES)

def read_clock(visits, pos):
    pos = np.deg2rad(pos)
    target = np.array([np.cos(pos[1])*np.cos(pos[0]),np.cos(pos[1])*np.sin(pos[0]),np.sin(pos[1])])
    mid = Time([clock[v]['mid_utc'] for v in visits], format='isot', scale='utc')
    used = [spacecraft(v,clock[v]['sha256']) for v in visits]
    rawt, ps, vs, paths, hashes = zip(*used)
    state = Time(np.array(rawt,dtype=float),format='mjd',scale='utc')
    dt = (mid-state).sec
    assert np.max(np.abs(dt))<300
    geometric_s = ((np.array(ps)+np.array(vs)*dt[:,None])@target)/299792.458
    jd = (mid.tdb.jd1-2461374.5)+mid.tdb.jd2+geometric_s/86400
    return jd*24, dict((v,[p,h]) for v,p,h in zip(visits,paths,hashes))

def photometry(path):
    if path is None:
        return dict(status='UNAVAILABLE',reason='No controlled Dataset Q extraction packaged for this target.')
    available = rows(checked(path,'data/multiband/exposures.csv'))
    support = {f:set() for f in FILTERS}
    best = {}
    for r in available:
        if r.get('estimator','adopted') != 'adopted':
            continue
        f, s = r['filter'], r['status']
        if s in ('measured','nondetection'):
            support[f].add(r['product'])
        if s=='measured' and r.get('ab_mag_error') and r.get('ab_mag'):
            if f not in best or float(r['ab_mag_error'])<float(best[f]['ab_mag_error']):
                best[f]=r
    counts={f:len(v) for f,v in support.items()}
    keys=['F106','F213']
    ceiling=any(counts[f]==1 for f in keys)
    fit=None
    if ceiling and len(best)>=2:
        names=sorted(best)
        m=np.array([float(best[f]['ab_mag']) for f in names])
        sigma=np.array([float(best[f]['ab_mag_error']) for f in names])
        w=1/sigma**2
        offset=float(np.average(m,weights=w))
        fit=dict(model_id='Flat AB (constant Fnu) diagnostic', filters=names,
                 chi2=float(np.sum(w*(m-offset)**2)), dof=len(names)-1,offset_mag=offset)
    reason='Archived photometry lacks a uniformly verified phase and scene error budget.'
    if ceiling:
        reason+=' A key band has one usable exposure.'
        if fit:
            reason+=' The all-band flat-AB fit tests a reference shape using reported diagonal errors.'
    if any(counts[f]==0 for f in keys):
        reason+=' A key band lacks usable photometry.'
    return dict(status='UNAVAILABLE',reason=reason,n_exposures_per_filter=counts,
                key_color_filters=keys,exposure_count_ceiling=ceiling,
                evaluation_mode='FULL_SED' if ceiling else 'STANDARD',sed_fit=fit)
