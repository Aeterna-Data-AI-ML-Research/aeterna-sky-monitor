"""Fill missing cone receipts and check the short list in the VSX variable-star index."""
from concurrent.futures import ThreadPoolExecutor
from pathlib import Path

import requests
from roman_lmc_class_io import write_json
from roman_lmc_class_review import OUT, load
from roman_lmc_repeat_catalogs import SIMBAD, GAIA, OGLE, tap_query, official_vsx, key


def supplement(record):
    rows=load('review.json')+[r for r in load('long.json') if r['kind']=='flare' and r['field']=='WFI09']
    targets={f"{r['field']}-{r['source']}":dict(patch=r['field'],source=r['source'],ra_deg=r['ra'],dec_deg=r['dec'])
             for r in rows}
    data=load('cones.json')
    root=OUT/'receipts'/'supplement'
    root.mkdir(exist_ok=True)
    for name,url in [('gaia_dr3',GAIA),('ogle_ocs',OGLE),('simbad',SIMBAD[1])]:
        missing=[r for k,r in targets.items() if name not in data.get(k,{})]
        for j in range(0,len(missing),8):
            folder=root/f'{name}-{j}'
            folder.mkdir(exist_ok=True)
            try:
                result=tap_query(name,url,folder,missing[j:j+8])
            except (requests.RequestException,ValueError,KeyError) as e:
                print(name,'unavailable',str(e)[:90],flush=True)
                record('supplement_unavailable','succeeded',name=name,error=str(e)[:160])
                if isinstance(e,requests.HTTPError) and e.response.status_code in (403,404):
                    break
                continue
            for k,v in result.items():
                data.setdefault(k,{})[name]=v
            record('supplement','succeeded',name=name,queries=len(result),matches=sum(map(len,result.values())))
            write_json(OUT/'cones.json',data)
    shortlist={'WFI09-180283','WFI05-83636','WFI04-58529','wfi09-holdout-7613','WFI09-205451',
               'WFI02-63244','wfi01-cadence-2187','wfi09-fresh-1717','WFI09-200137','WFI09-243430',
               'WFI09-198776','wfi09-holdout-6506','wfi09-fresh-8839','wfi09-development-5025',
               'WFI09-171591','WFI09-169408','WFI09-193764','WFI09-161177','WFI09-197109','WFI03-92678','wfi09-holdout-8959','wfi09-development-2305'}
    def query(r):
        try:
            return key(r),dict(status='queried',matches=official_vsx(r,root))
        except (requests.RequestException,SyntaxError,ValueError) as e:
            return key(r),dict(status='unavailable',reason=str(e)[:120])
    checks=load('vsx.json') if (OUT/'vsx.json').exists() else {}
    with ThreadPoolExecutor(max_workers=2) as pool:
        checks.update(pool.map(query,[targets[k] for k in sorted(shortlist) if k in targets and k not in checks]))
    write_json(OUT/'vsx.json',checks)
    record('vsx_summary','succeeded',total=len(checks),completed=sum(v['status']=='queried' for v in checks.values()))
    print('VSX',len(checks),sum(v['status']=='queried' for v in checks.values()))
