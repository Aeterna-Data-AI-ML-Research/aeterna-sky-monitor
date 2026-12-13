"""Fetch fresh cone receipts separately from the offline analysis."""
from concurrent.futures import ThreadPoolExecutor
from datetime import datetime,timezone
from xml.etree.ElementTree import ParseError
import requests
import roman_lmc_source_820_catalogs as cat
from roman_lmc_pair_audit import O, leads,write_json,sha
from roman_lmc_repeat_catalogs import SIMBAD
from roman_lmc_17det_catalogs import tap_cone

def catalogs(record):
    cat.CONTEXT=10.
    rows=[dict(patch=f,source=s,ra_deg=r['ra'],dec_deg=r['dec']) for f,s,r,d in leads()]
    rows.append(dict(patch='control',source=223189,ra_deg=80.31095520314898,dec_deg=-69.21577286399365))
    for row in rows:
        name=row['patch']
        cat.RECEIPTS=O/'receipts'/name
        cat.RECEIPTS.mkdir(exist_ok=True,parents=True)
        calls={
          'ogle_ocvs':lambda:cat.ogle_tap(row),
          'gaia_dr3':lambda:cat.gaia(row),
          'simbad':lambda:dict(matches=tap_cone(SIMBAD[::-1],'basic AS a','a.main_id,a.ra,a.dec,a.otype',
                          'a.ra,a.dec',row,cat.RECEIPTS,'simbad',radius=cat.CONTEXT)),
          'vsx':lambda:cat.vsx(row),
          **{k:(lambda k=k,t=t:cat.vizier_cone(k,t,row)) for k,t in cat.VIZIER_TABLES.items()
             if name!='control' or k in ('vsx_vizier','ogle_iii_1')}
        }
        def get(k):
            try:
                return k,dict(status='queried',**calls[k]())
            except (ValueError,KeyError,RuntimeError,requests.RequestException,ParseError) as e:
                return k,dict(status='unresolved',error=str(e)[:500])
        results={}
        with ThreadPoolExecutor(max_workers=2) as pool:
            for k,v in pool.map(get,calls):
                results[k]=v
                print(name,k,len(v.get('matches',[])) if v['status']=='queried' else v['error'][:115])
                record('cone','succeeded',field=name,service=k,status_query=v['status'],n=len(v.get('matches',[])))
        dest=O/f'cones-{name}.json'
        write_json(dest,dict(row=row,utc=datetime.now(timezone.utc).isoformat(),queries=results))
        record('catalogs','succeeded',field=name,sha256=sha(dest))

def crosscheck(record):
    """Read all rows without positional constraints, independently of the cone parser."""
    import io,csv,hashlib
    import numpy as np
    from astropy.coordinates import SkyCoord
    url='https://vizier.cfa.harvard.edu/viz-bin/asu-tsv'
    args={'-source':'J/A+A/566/A43/table2','-out':'recno,EROS-ID,RAJ2000,DEJ2000,Per,Vclass','-out.max':'unlimited'}
    res=requests.get(url,params=args,timeout=(15,100))
    res.raise_for_status()
    lines=(x for x in res.text.splitlines() if x.strip() and not x.startswith('#'))
    rows=[{k.strip():v.strip() for k,v in x.items()} for x in csv.DictReader(lines,delimiter='\t')
          if x.get('recno','').strip().isdigit()]
    if len(rows)!=150115 or len({x['recno'] for x in rows})!=150115: raise ValueError((len(rows),res.text[:290]))
    sky=SkyCoord([float(x['RAJ2000']) for x in rows],[float(x['DEJ2000']) for x in rows],unit='deg')
    out=dict(url=res.url,sha256_response=hashlib.sha256(res.content).hexdigest(),n=len(rows))
    for f,s,r,d in leads():
        sep=sky.separation(SkyCoord(r['ra'],r['dec'],unit='deg')).arcsec
        out[f]=[dict(row=rows[j],separation=float(sep[j]),period_h=float(rows[j]['Per'])*24)
                for j in np.argsort(sep)[:4]]
        print(f,out[f][:2])
    write_json(O/'eros_full.json',out)
    record('eros_full','succeeded',sha256=sha(O/'eros_full.json'),n=len(rows))
