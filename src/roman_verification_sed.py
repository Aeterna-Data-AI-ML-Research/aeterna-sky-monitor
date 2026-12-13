"""Two fixed CALSPEC reference shapes through the archived Roman passbands."""
from pathlib import Path
import hashlib
import io

from astropy.io import fits
from astropy.io.votable import parse_single_table
import numpy as np

HOT="hd14943_stis_006.fits"
COOL="vb8_stiswfcnic_004.fits"
SUPPLEMENT={
    COOL:"3f7900d9cdc5c2992c49591d7538ba94c96a66ad6e42e7edfc028a8e3f70a47e",
    "F129.xml":"cef6205362c907c66a7857219190c34895adf5bd5f9964238653b10e2ae074c5",
}


def comparison(observed, root, calibration, manifest):
    def payload(name):
        if name in SUPPLEMENT:
            data=(root/name).read_bytes()
            checksum=SUPPLEMENT[name]
        else:
            data=(calibration/name).read_bytes()
            checksum=manifest[name]
        assert hashlib.sha256(data).hexdigest()==checksum,name
        return data
    models={}
    for name in (HOT,COOL):
        with fits.open(io.BytesIO(payload(name)),memmap=False) as hdus:
            t=hdus[1].data
            w,f=np.asarray(t['WAVELENGTH'],float),np.asarray(t['FLUX'],float)
        keep=np.isfinite(w)&np.isfinite(f)&(w>0)
        models[name]=(w[keep], f[keep]*w[keep]**2)
    bands={}
    for name in sorted(observed):
        tab=parse_single_table(io.BytesIO(payload(name+'.xml')))
        q=tab.to_table()
        props={p.name:p.value for p in tab.params}
        assert str(props['filterID'])==f'Roman/WFI.{name}' and int(props['DetectorType'])==1
        w=np.array(q['Wavelength'].quantity.to_value('Angstrom'))
        r=np.array(q['Transmission'])
        mask=r>r.max()*1e-5
        bands[name]=(w[mask],r[mask])
    m,e=np.array([observed[f] for f in bands]).T
    wt=1/e**2
    results={}
    # Apply a common mild reddening proxy, as adopted from the existing
    # local map's E(V-I) ≈ 0.048 mag. It is a screen scenario, not membership.
    rv=3.1
    for name,(w,f) in models.items():
        points={k:[] for k in (0.,.12,.4)}
        for x,r in bands.values():
            if x.min()<w.min() or x.max()>w.max():
                return None
            flux=np.interp(x,w,f)
            if (flux<=0).any():
                return None
            inu=1e4/x
            red=(.574-.527/rv)*inu**1.61
            y=inu-1.82
            a=np.polynomial.polynomial.polyval(y,[1,.17699,-.50447,-.02427,.72085,.01979,-.77530,.32999])
            b=np.polynomial.polynomial.polyval(y,[0,1.41338,2.28305,1.07233,-5.38434,-.62251,5.30260,-2.09002])
            red=np.where(inu<1.1,red,a+b/rv)
            for av in points:
                value=np.trapezoid(flux*10**(-.4*av*red)*r/x,x)/np.trapezoid(r/x,x)
                points[av].append(-2.5*np.log10(value))
        results[name]={}
        for av,shape in points.items():
            d=m-shape
            off=np.average(d,weights=wt)
            results[name][str(av)]=float(np.sum(wt*(d-off)**2))
    return dict(filters=list(bands), hot_A5V=results[HOT], cool_M7V=results[COOL],
                av_mag=.12, rv=rv, delta_chi2=results[COOL]['0.12']-results[HOT]['0.12'],
                dof=len(bands)-1)

