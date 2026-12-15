"""Public-coordinate catalog requests for the off-center study's localized event."""
from concurrent.futures import ThreadPoolExecutor
from pathlib import Path
from xml.etree import ElementTree
import requests
import sys
from progress import progress_run
from roman_lmc_source_820_catalogs import (gaia, ogle_tap, vizier_cone, vsx, VIZIER_TABLES,
                                            RECEIPTS, tap_cone, SIMBAD)
from roman_lmc_class_io import write_json
from roman_lmc_confirmation import archived
from roman_verification_archive import sha, read

OUT = Path('/output')


def query(log):
    evidence = archived(Path('/vet/followup.json'))
    report = read(evidence)
    assert report['source']==156699 and all(p['status']=='target_supported' for p in report['pixels'].values())
    ra,dec=report['sky']
    row=dict(patch='wfi09-fresh',source=report['source'],ra_deg=ra,dec_deg=dec)
    RECEIPTS.mkdir()
    calls = dict(gaia_dr3=lambda:gaia(row),ogle_ocvs=lambda:ogle_tap(row),aavso_vsx=lambda:vsx(row),
                 simbad=lambda:dict(matches=tap_cone(SIMBAD,'basic AS a','a.main_id,a.ra,a.dec,a.otype',
                                        'a.ra,a.dec',row,RECEIPTS,'simbad',radius=5.)))
    for name,table in VIZIER_TABLES.items():
        calls[name]=lambda n=name,t=table:vizier_cone(n,t,row)
    if sys.argv[1:] == ['gaia-mirror']:
        calls = {name: lambda n=name,t=table:vizier_cone(n,t,row)
                 for name,table in [('gaia_sources','I/355/gaiadr3'),('gaia_variability','I/358/varisum')]}
    def attempt(name):
        try:
            return name,dict(status='queried',**calls[name]())
        except (ValueError,OSError,RuntimeError,requests.RequestException,ElementTree.ParseError) as exc:
            return name,dict(status='unavailable',error=str(exc)[:500])
    results={}
    with ThreadPoolExecutor(max_workers=4) as pool:
        for name,response in pool.map(attempt,calls):
            results[name]=response
            print(name,response['status'],len(response.get('matches',[])),flush=True)
            log('catalog_response','succeeded',catalog=name,availability=response['status'])
    write_json(OUT/'catalogs.json',dict(target=row,input_sha256=sha(evidence),catalogs=results))


if __name__=='__main__':
    with progress_run(OUT/'progress.sqlite3','offcenter_catalogs') as log:
        query(log)
    files=sorted(p for p in OUT.rglob('*') if p.is_file())
    (OUT/'SHA256SUMS').write_text(''.join(f'{sha(p)}  {p.relative_to(OUT)}\n' for p in files))
