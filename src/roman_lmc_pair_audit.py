"""Recheck two retrospective periodic leads. See docs/research/roman-lmc-classes/PAIR_AUDIT.md."""
from pathlib import Path
import csv
import sys
import json
from datetime import datetime, timezone
import asdf
import numpy as np
from progress import progress_run
from real_photometry import resource_log
from roman_lmc_class_io import write_json, csv_output, save_bytes
from roman_dense_cutouts import sha
from roman_lmc_confirmation import archived, dataset_clock
from roman_lmc_discovery_pixels import save_npz
from roman_lmc_studentized_holdout import HEADERS

O, S = Path('/output'), Path('/search')
FIELDS={'WFI09':180283,'WFI05':83636}
clock=dataset_clock(Path('/metadata'))

def leads():
    rows=json.loads(archived(S/'long.json').read_text())
    assert len(clock)==795
    for field,s in FIELDS.items():
        r,=[x for x in rows if x['kind']=='periodic' and x['field']==field and x['source']==s]
        with np.load(archived(S/f'long-{field}.npz')) as a:
            d={k:a[k] for k in a.files}
        i=r['i']
        assert d['source'][i]==s
        assert np.allclose(d['sky'][i],[r['ra'],r['dec']],rtol=0,atol=1e-9)
        v=d['visit']
        t=np.array([clock[w]['epoch'] for w in v])/3600
        assert len(set(v))==len(v)==438 and np.all(np.diff(t)>0) and np.ptp(t-d['t'])<1e-6
        yield field,s,r,d

def extract(record):
    for field,s,r,d in leads():
        w=field=='WFI05'
        dest=O/(field+'.npz')
        if w:
            root=Path('/vet')
            hashes={p:h for h,p in [x.split('  ',1) for x in (root/'SHA256SUMS').read_text().splitlines()]}
            def check(p):
                p=f'detectors/{field}/'+p
                if sha(root/p)!=hashes[p]:
                    raise ValueError(p)
                return root/p
            lock=json.loads(check('cohort_freeze.json').read_text())
            stars=lock['targets']
            ids=list(map(int,np.load(check('results/retained/'+d['visit'][0]+'.npz'))['source']))
        else:
            stars=json.loads(archived(Path('/original/holdout_freeze.json')).read_text())
            rows,stars=stars['visits'],stars['stars']
            receipts=json.loads(archived(Path('/original/holdout_acquisition.json')).read_text())['results']
            ids=[x['source'] for x in sorted(stars,key=lambda x:x['crowding']) if x['source']!=s][:14]
        ids=[s]+[u for u in ids if u!=s]
        idx=[next(i for i,x in enumerate(stars) if x['source']==u) for u in ids]
        sky=np.array([stars[i]['sky_deg'][0] for i in idx])
        assert np.allclose(sky[0],d['sky'][r['i']],rtol=0,atol=1e-9)
        print(field,ids,flush=True)
        data=[]; errors=[]; flags=[]; centers=[]; origins=[]; audit=[]
        for j,v in enumerate(d['visit']):
            if w:
                path=check(f'results/retained/{v}.npz')
                header=check(f'headers/{v}.asdf')
            else:
                path=Path('/native')/(v+'.npz')
                header=HEADERS/(v+'.asdf')
                if (rows[j]['visit']!=v or receipts[j]['visit']!=v or sha(path)!=receipts[j]['sha256']
                    or sha(header)!=rows[j]['header_sha256']):
                    raise ValueError(v)
            with asdf.open(header,lazy_load=True) as h:
                m=h['roman']['meta']
                assert str(m['observation']['visit_id'])==v and str(m['instrument']['detector'])==field
                assert str(m['instrument']['optical_element'])=='F146'
                observed=str(m['exposure']['start_time'])
                dt=datetime.fromisoformat(observed).replace(tzinfo=timezone.utc).timestamp()-clock[v]['epoch']
                if abs(dt)>1.0: raise ValueError((v,observed,dt))
                xy=np.asarray(m['wcs'].invert(*sky.T,with_bounding_box=False)).T
            with np.load(path) as pack:
                ii=[list(pack['source']).index(u) for u in ids] if w else idx
                data.append(pack['data'][ii])
                errors.append(pack['err'][ii])
                flags.append(pack['dq'][ii])
                origins.append(pack['origins'][ii])
                centers.append(xy-origins[-1])
            audit.append(dict(visit=str(v),utc=clock[v]['start_utc'],delta_seconds=dt,detector=field,
                              stamp_sha256=sha(path),header_sha256=sha(header)))
            if (j+1)%100==0:
                record('verified','succeeded',field=field,count=j+1)
                print(field,j+1)
        save_npz(dest,source=ids,data=data,err=errors,dq=flags,xy=centers,origin=origins,visit=d['visit'],sky=sky)
        csv_output(O/f'{field}_receipts.csv',audit,fields=list(audit[0]))
        record('extracted','succeeded',field=field,n=len(audit),pack=sha(dest))
        if w: continue
        rows=[a for x in json.loads(archived(Path('/phase/lead_m_products.json')).read_text())
              for a in x['results'] if int(a['source'])==s and a['detector']==field]
        rows.sort(key=lambda x:clock[x['visit']]['epoch'])
        assert len(set(a['visit'] for a in rows))==len(rows) and not set(a['visit'] for a in rows)&set(d['visit'])
        extra={k:[] for k in ['data','err','dq','xy','origin','visit','sha256']}
        for a in rows:
            path=Path('/lead-pixels')/a['path']
            assert sha(path)==a['sha256'] and a['filter']=='F146' and a['visit'] in a['product']
            assert abs(datetime.fromisoformat(a['utc']).timestamp()-clock[a['visit']]['epoch'])<1
            with asdf.open(path) as h:
                for k in ['data','err','dq']: extra[k].append(np.array(h[k])[None])
                xy=np.asarray(h['wcs'].invert(*sky[:1].T,with_bounding_box=False)).T
                extra['xy'].append(xy-a['bounds'])
                extra['origin'].append([a['bounds']])
                for k in ('visit','sha256'): extra[k].append(a[k])
        save_npz(O/'extra.npz',source=[s],sky=sky[:1],**extra)
        record('disjoint','succeeded',field=field,n=len(rows),pack=sha(O/'extra.npz'))
        print('additional',len(rows))

def main():
    stage=sys.argv[1]
    if stage=='seal':
        from roman_lmc_pair_checks import seal
        return seal()
    with progress_run(O/'progress.sqlite3','pair-'+stage) as record:
        record('input','started',code={p.name:sha(p) for p in Path(__file__).parent.glob('roman_lmc_pair_*.py')},
               prior=sha(S/'SHA256SUMS'),visits=sha(Path('/metadata/visits_M.csv')))
        with resource_log(O/(stage+'_resources.csv'),working_set_guard=True) as resources:
            if stage=='extract': extract(record)
            elif stage in ('catalogs','crosscheck'):
                import roman_lmc_pair_catalogs as cats
                getattr(cats,stage)(record)
            else:
                import roman_lmc_pair_checks as checks
                getattr(checks,stage)(record)
        record('resources','succeeded',**resources)

if __name__=='__main__': main()
