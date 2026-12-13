"""Validate header/stamp alignment across mirrors after sealing, without modifying the run."""
import json
import asdf
import numpy as np
from roman_lmc_180283_review import O,P,TARGET,records,rows,sha,cached,load,data_rows
from astropy.constants import G

def verify():
    stars={r['visit']:r for r in records('m_products')}
    assert len(stars)==357
    stamps={d:cached(d) for d in ['WFI08','WFI09']}
    ids={r['visit']:i for d in stamps for i,r in enumerate(data_rows(d))}
    delta=[]
    etags=0
    for rec in rows(O/'clock.csv'):
        v=rec['visit']
        if v not in stars: continue
        header=O/'headers'/(v+'.asdf')
        prop=json.loads(header.with_suffix('.json').read_text())
        r=stars[v]
        assert r['product']==prop['product'] and sha(header)==rec['sha256'] and sha(P/r['path'])==r['sha256']
        with asdf.open(header,lazy_load=True) as h:
            m=h['roman']['meta']
            center=np.asarray(m['wcs'].invert(*TARGET,with_bounding_box=False))-r['bounds']
            cal=m['photometry']
            assert np.allclose([cal['conversion_megajanskys'],cal['pixel_area'],cal['conversion_megajanskys_uncertainty']],
                       [r['conversion_megajanskys'],r['pixelarea_steradians'],r['conversion_uncertainty']],rtol=1e-7,atol=0)
        delta.append(float(np.linalg.norm(center-stamps[r['detector']]['xy'][ids[v]])))
        etags+=int(prop['etag']==prop['old_etag'])
    assert len(delta)==357 and max(delta)<1e-4
    # Equal mass, circular, Roche-filling scenario. Density in g/cm^3.
    p=load('predictions')['hypotheses'][2]['period_h']*2
    rl=0.49/(0.6+np.log(2))
    density=3*np.pi/(2*G.cgs.value*(p*3600)**2*rl**3)
    print(json.dumps(dict(n=len(delta),etag_equal=etags,max_wcs_delta_px=max(delta),calibration_checked=True,
        equal_mass_orbit_h=p,required_mean_density_g_cm3=density),indent=2))

if __name__=='__main__':
    verify()
