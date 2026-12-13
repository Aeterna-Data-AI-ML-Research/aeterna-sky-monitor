"""Offline period, neighbor and color checks on Roman WFI09 source 180283."""
import csv
import json
import sys
from datetime import datetime,timezone
from pathlib import Path
import numpy as np
from astropy.coordinates import SkyCoord
from progress import progress_run
from real_photometry import resource_log
from roman_dense_cutouts import sha
from roman_lmc_confirmation import archived, dataset_clock
from roman_lmc_class_io import write_json, csv_output, save_bytes
from roman_lmc_pair_checks import basis, nuisance, project_out, metric

O,A,S,F,M=map(Path,('/output','/audit','/search','/phase','/metadata'))
SOURCE=180283
TARGET=[80.24307168737056,-69.22948787725444]

def read(p):
    return json.loads(archived(p).read_text())

def pack(p):
    with np.load(archived(p)) as z:
        return {k:z[k] for k in z.files}

REF=read(A/'time.json')['WFI09']
P=REF['period']
U=np.asarray(REF['reference'])
assert np.allclose([REF['ra'],REF['dec']],TARGET,atol=1.e-10,rtol=0)
assert abs(P-1.6776360671482182)<1.e-12

def companions():
    cat=read(A/'cones-WFI09.json')
    assert cat['row']['source']==SOURCE
    q=cat['queries']
    pos=SkyCoord(*TARGET,unit='deg')
    nearby=[]
    for k in ('gaia_dr3','vista_vmc'):
        assert q[k]['status']=='queried'
        for a in q[k]['matches']:
            if k=='gaia_dr3':
                coord=a['roman_epoch_radec_deg']
                colors={key:a[key] for key in ('phot_g_mean_mag','bp_rp','phot_variable_flag')}
                sid=a['source_id']
            else:
                row=a['columns']
                coord=[float(row[t]) for t in ('_RAJ2000','_DEJ2000')]
                colors={key:row[key] or None for key in ('Y-Jpnt','e_Y-Jpnt','J-Kspnt','e_J-Kspnt')}
                sid=row['SrcID']
            sep=float(pos.separation(SkyCoord(*coord,unit='deg')).arcsec)
            assert abs(sep-a['separation_arcsec'])<.001
            if sep<2: nearby.append(dict(catalog=k,id=sid,deg=coord,sep_arcsec=sep,values=colors))
    gaia=[x for x in nearby if x['catalog']=='gaia_dr3']
    assert len(gaia)==2 and all(x['sep_arcsec']>.7 for x in nearby)
    for row in nearby:
        if row['catalog']=='vista_vmc':
            dist=[float(SkyCoord(*row['deg'],unit='deg').separation(SkyCoord(*a['deg'],unit='deg')).arcsec) for a in gaia]
            row.update(nearest_gaia=gaia[np.argmin(dist)]['id'],distance_to_gaia_arcsec=min(dist))
    return nearby

def color_pairs(phot):
    import itertools
    vals={r['filter']:r for r in phot if r['status']=='measured'}
    out=[]
    for first,last in itertools.combinations(sorted(vals),2):
        a,b=vals[first],vals[last]
        def magerr(x):
            return x.get('ab_mag_error') or 2.5/np.log(10)*x['error_microjy']/x['flux_microjy']
        out.append(dict(color=first+'-'+last,ab=float(a['ab_mag']-b['ab_mag']),
                        sigma_independent=float(np.hypot(magerr(a),magerr(b)))))
    return out

def colors(record):
    import roman_lmc_phase_lead_data as q
    q.STAMPS=Path('/lead-pixels')
    neighbors=companions()
    print('context',neighbors)
    positions=[TARGET]+[x['deg'] for x in neighbors if x['catalog']=='gaia_dr3']
    with (M/'visits_Q.csv').open(encoding='utf-8-sig') as f:
        schedule={v['visit_id']:v for v in csv.DictReader(f)}
    prior=[r for r in read(F/'lead_q_apertures.json') if r['source']==SOURCE]
    rows=[r for k in ('lead_q_products','lead_q_retries') for a in read(F/(k+'.json'))
          for r in a['results'] if r['source']==SOURCE]
    assert len(prior)==len(set(x['filter'] for x in prior))==8
    assert len(set(r['product'] for r in rows))==len(rows)
    assert {r['product'] for r in prior}<={r['product'] for r in rows}
    verified=[]
    for r in rows:
        v,b=r['visit'],r['filter']
        schedule_row=schedule[v]
        assert schedule_row['filters']==b+'×1' and v.startswith('01006')
        assert r['product']==f'r{v}_0001_{r["detector"].lower()}_{b.lower()}_cal.asdf'
        dt=datetime.fromisoformat(r['utc']).replace(tzinfo=timezone.utc)-datetime.fromisoformat(schedule_row['start_utc'])
        assert abs(dt.total_seconds())<1
        assert np.allclose(r['scene_positions_deg'][0],TARGET,atol=1.e-8,rtol=0)
        forced=dict(r,scene_positions_deg=positions)
        frame,centers=q.native(forced)
        assert np.max(abs(centers[0]-120))<1 and np.all(np.isfinite(centers))
        item=dict(visit=v,product=r['product'],filter=b,sha256=r['sha256'],centers=centers.tolist(),utc=r['utc'])
        if not q.good_q_core(forced):
            item.update(status='masked')
        else:
            try:
                item.update(q.q_color(forced,record))
            except (ValueError,IndexError,RuntimeError,np.linalg.LinAlgError) as exc:
                item.update(status='unresolved',reason=str(exc))
        verified.append(item)
        print(v,b,item['status'],item.get('ab_mag'),item.get('error_microjy'),item.get('reason'))
        record('q_stamp','succeeded',visit=v,band=b,classification=item['status'],hash=r['sha256'])
    paired=[]
    for r in prior:
        x,=[x for x in verified if x['product']==r['product']]
        if r['status']=='measured' and x['status']=='measured': paired.append(x)
    report=dict(nearby=neighbors,original=prior,original_colors=color_pairs(prior),forced=verified,
                forced_colors_same_products=color_pairs(paired),schedule_sha=sha(M/'visits_Q.csv'))
    write_json(O/'colors.json',report)
    print('same-product colors',report['forced_colors_same_products'])

def main():
    stage=sys.argv[1]
    with progress_run(O/'progress.sqlite3','180283-'+stage) as record:
        record('provenance','started',source=SOURCE,trial_h=P,code={a.name:sha(a) for a in Path(__file__).parent.glob('roman_lmc_180283*.py')},
               archives={str(p):sha(p/'SHA256SUMS') for p in (A,S,F)})
        with resource_log(O/(stage+'_resources.csv'),working_set_guard=True) as resources:
            if stage=='colors': colors(record)
            else:
                import roman_lmc_180283_tests as tests
                getattr(tests,stage)(record)
        record('resources','succeeded',**resources)
    if stage=='report': tests.seal()

if __name__=='__main__': main()
