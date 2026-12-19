"""Verify the WFI01 cutouts and extract fixed detector-pixel history for source 820."""
import hashlib
import io
from concurrent.futures import ThreadPoolExecutor
from pathlib import Path

import asdf
import numpy as np
from astropy.time import Time

import roman_verification_archive as archive

CADENCE=Path('data/roman-lmc-cadence')
SWEEP=Path('/sweep')
INDEPENDENT=SWEEP/'source-820-independent/20261212T030500Z'
REPEAT=SWEEP/'source-820-mode-repeat/20261212T061000Z'
SOURCE=Path('docs/dataset/zenodo_wfi01_820_v1')
RADIUS=63


def cohorts():
    first=archive.rows(archive.checked(SOURCE,'data/timeseries/discovery.csv'))
    second=archive.rows(archive.checked(SOURCE,'data/timeseries/independent_target.csv'))
    third=archive.rows(archive.checked(REPEAT,'light_curve.csv'))
    third=[r for r in third if r['usable']=='True' and r['target_error']]
    return first,[r for r in second if r['relative_error']],third


def products():
    all_rows={}
    p=CADENCE/'manifest.json'
    archive.seen[str(p)]=archive.sha(p)
    for r in archive.read(p)['verified']:
        if r['dataset']=='M' and r['detector']=='WFI01':
            all_rows[r['visit']]=(CADENCE/r['product'],CADENCE/'headers'/r['product'],r,r['cutout_sha256'],0)
    for a,code in ((INDEPENDENT,1),(REPEAT,2)):
        for r in archive.read(archive.checked(a,'cutout_receipts.json'))['attempts']:
            if r['status']=='verified' and r['detector']=='WFI01':
                assert r['visit'] not in all_rows
                all_rows[r['visit']]=(a/'cutouts'/r['product'],a/'headers'/r['product'],r,r['sha256'],code)
    return all_rows


def clock_row(path,r):
    if not path.is_file():
        return None
    data=path.read_bytes()
    sha=hashlib.sha256(data).hexdigest()
    if 'header_sha256' in r and sha!=r['header_sha256']:
        raise ValueError(f'WFI01 header digest changed {r["visit"]}')
    with asdf.open(io.BytesIO(data),lazy_load=True) as f:
        m=f['roman']['meta']
        assert m['instrument']['detector']=='WFI01' and str(m['observation']['visit_id'])==str(r['visit'])
        start,end,ep=(str(m['exposure']['start_time']),str(m['exposure']['end_time']),dict(m['ephemeris']))
        props=dict(start=start,end=end,ephemeris=ep,roll_deg=float(m['pointing']['pa_aperture']),
                   sha256=sha,path=str(path))
    return props


def observations(ra,dec,sky,wanted,all_rows,log,work):
    visit=sorted(all_rows)
    r=RADIUS
    shape=(2*r+1,)*2
    # Keep good flags, supporting footprints and original flux separately. A
    # padded pixel is unobserved and cannot count as a clean predecessor.
    def extract(v):
        path,header,row,digest,c=all_rows[v]
        blob=path.read_bytes()
        assert hashlib.sha256(blob).hexdigest()==digest,v
        with asdf.open(io.BytesIO(blob),lazy_load=True) as f:
            xy=np.asarray(f['wcs'].invert(*np.asarray(sky).T,with_bounding_box=False)).T
            # WCS positions are in full detector coordinates.
            cx,cy=np.rint(xy[0]).astype(int)
            origin=np.asarray(row['bounds'])
            xx=np.arange(cx-r,cx+r+1)-origin[0]
            yy=np.arange(cy-r,cy+r+1)-origin[1]
            shape_in=f['dq'].shape
            gx=(xx>=0)&(xx<shape_in[1]);gy=(yy>=0)&(yy<shape_in[0])
            if not (gx[r] and gy[r]):
                raise ValueError(f'Target geometry is outside cutout {v}')
            valid=np.outer(gy,gx)
            dq=np.zeros(shape,dtype=np.uint32)
            dq[valid]=np.asarray(f['dq'])[np.ix_(yy[gy],xx[gx])].ravel()
            image=np.full(shape,np.nan,np.float32)
            image[valid]=np.asarray(f['data'])[np.ix_(yy[gy],xx[gx])].ravel()
            err=None
            if v in wanted:
                err=np.full(shape,np.nan,np.float32)
                err[valid]=np.asarray(f['err'])[np.ix_(yy[gy],xx[gx])].ravel()
            center=np.array([cx-r,cy-r])
            hdr=clock_row(header,row) if v in wanted else None
            if hdr is None and v in wanted:
                if c!=0:
                    raise ValueError(f'Missing WFI01 timing header {v}')
                from astropy import units as u
                start=Time(row['utc'].strip().replace('+00:00',''),scale='utc')
                hdr=dict(start=start.isot,end=(start+row['exposure_seconds']*u.s).isot,
                         roll_deg=None,source='WFI01 cutout start/duration and shared visit trajectory')
            return dict(visit=v,header=hdr,path=str(path),sha256=digest,source=c,
                        data=image,err=err,dq=dq,cover=valid,origin=center,xy=xy-center)
    out=[]
    with ThreadPoolExecutor(max_workers=4) as pool:
        for a in pool.map(extract,visit):
            out.append(a)
            if len(out)%100==0:
                log('cutouts_verified','succeeded',count=len(out))
                print('Verified WFI01 cutouts',len(out),flush=True)
    archive.dump(work/'images.json',[{k:r[k] for k in ('visit','path','sha256','source','header')} for r in out])
    log('native_input','succeeded',count=len(out),clock_headers=sum(r['header'] is not None for r in out))
    return out


def barycentric(row, ra, dec, fallback, target):
    at0,at1=[Time(row[x],scale='utc') for x in ('start','end')]
    mid=at0+(at1-at0)*.5
    arc=Time(fallback['mid_utc'],scale='utc')
    assert abs((mid-arc).sec)<2.0
    if 'ephemeris' in row:
        ep=row['ephemeris']
        from roman_bjd_tdb import icrs_barycentric_state
        position, velocity = icrs_barycentric_state(
            [ep[f'spatial_{k}'] for k in 'xyz'], [ep[f'velocity_{k}'] for k in 'xyz'],
            ep['ephemeris_reference_frame'])
        state, position, velocity = ep['time'], list(position), list(velocity)
    else:
        state,position,velocity,path,sha=archive.spacecraft(target,fallback['sha256'])
        row.update(state_receipt=dict(path=path,sha256=sha))
    dt=(mid-Time(float(state),format='mjd',scale='utc')).sec
    assert abs(dt)<300
    xyz=np.asarray(position)+dt*np.asarray(velocity)
    a,d=np.deg2rad([ra,dec])
    vector=np.array([np.cos(a)*np.cos(d),np.sin(a)*np.cos(d),np.sin(d)])
    delay=(xyz@vector)/299792.458
    return float((mid.tdb.jd1-2461374.5)+mid.tdb.jd2+delay/86400)*24

