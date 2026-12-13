"""Recheck localization, timing and classification of Roman 180283 on archived imaging."""
import csv, sys, io, json, sqlite3, time, hashlib
from datetime import datetime, timezone
from concurrent.futures import ThreadPoolExecutor
from pathlib import Path
import numpy as np
import asdf, requests
from scipy.ndimage import map_coordinates, maximum_filter, gaussian_filter
from scipy.linalg import cholesky, solve_triangular, block_diag
from scipy.optimize import least_squares
from scipy.special import logsumexp
from astropy.time import Time
from astropy.coordinates import SkyCoord
from astropy.utils import iers
from roman_lmc_180283 import (A,F,O,S,SOURCE,TARGET,pack,read,sha,progress_run,
    resource_log,write_json,save_bytes,csv_output,companions,nuisance)
from roman_lmc_microstamps import YAML_END
from roman_lmc_confirmation import archived
from roman_lmc_discovery_pixels import save_npz
iers.conf.auto_download=False
J=Path('/joint')
P=Path('/lead-pixels')
BANDS=['WFI08','WFI09']
periods=np.array([1.6844813076960223,1.6751317878860619,1.6658859858239055])
gaia=[x['deg'] for x in companions() if x['catalog']=='gaia_dr3']
def rows(path):
    with path.open() as f: return list(csv.DictReader(f))
ledger=rows(archived(J/'visits.csv'))
def table(name,result):
    csv_output(O/(name+'.csv'),result,fields=list(result[0]))
def out(name,body):
    write_json(O/(name+'.json'),body)
def load(name):
    return json.loads((O/(name+'.json')).read_text())
def cached(name):
    with np.load(O/(name+'.npz')) as z: return {k:z[k] for k in z.files}
def records(k):
    return [r for o in read(F/('lead_'+k+'.json')) for r in o['results'] if r['source']==SOURCE]
def main():
    stage=sys.argv[1]
    with progress_run(O/'progress.sqlite3','180283-review-'+stage) as record:
        record('inputs','started',code=sha(Path(__file__)),archives={str(i):sha(i/'SHA256SUMS') for i in (A,F,S,J)})
        with resource_log(O/(stage+'_resources.csv'),working_set_guard=True) as resources:
            globals()[stage](record)
        record('resources','succeeded',**resources)
    if stage=='report': seal()

def metadata(record):
    """Fetch missing ASDF header prefixes only. Keep resumable, verified receipts."""
    from roman_pilot import cloud_download
    directory=O/'headers'
    directory.mkdir(exist_ok=True)
    local={x['visit']:x['header_sha256'] for x in rows(archived(A/'WFI09_receipts.csv'))}
    prev={x['visit']:x for x in read(F/'lead_m_products.json')}
    def fetch(r):
        v,d=r['visit'],r['detector']
        name='r'+v+'_0001_'+d.lower()+'_f146_cal.asdf'
        file=directory/(v+'.asdf')
        if v in local:
            path=Path('/headers')/(v+'.asdf')
            assert sha(path)==local[v]
            return 'cached'
        assert prev[v]['product']==name
        if file.is_file() and file.with_suffix('.json').exists():
            assert sha(file)==json.loads(file.with_suffix('.json').read_text())['sha']
            return 'resumed'
        for attempt in range(4):
            try:
                url=('https://stpubdata.s3.us-east-1.amazonaws.com/roman/public/1018/L2/'+name
                     if attempt%2==0 else cloud_download(name)[0])
                with requests.get(url,headers={'Range':'bytes=0-131071'},timeout=(10,35),stream=True) as res:
                    if res.status_code!=206 or not res.headers['Content-Range'].startswith('bytes 0-131071/'):
                        raise ValueError('Range status '+str(res.status_code))
                    payload=res.content
                    stop=YAML_END.search(payload)
                    assert len(payload)==131072 and stop and payload.startswith(b'#ASDF')
                    buf=payload[:stop.end()]
                    assert ('filename: '+name).encode() in buf
                    save_bytes(file,buf)
                    info=dict(product=name,sha=sha(file),etag=res.headers.get('ETag'),old_etag=prev[v].get('etag'),
                              bytes_fetched=len(payload),url=url.split('?')[0])
                    write_json(file.with_suffix('.json'),info)
                    return 'fetched'
            except Exception as e:
                if attempt==3: return 'failed-'+type(e).__name__
                time.sleep(1+attempt)
    from collections import Counter
    counts=Counter()
    with ThreadPoolExecutor(max_workers=4) as pool:
        for i,result in enumerate(pool.map(fetch,ledger)):
            counts[result]+=1
            if i%40==39 or i==794:
                print(i+1,counts)
                record('headers','succeeded',n=i+1,counts=dict(counts))
    if any(x.startswith('failed') for x in counts): raise RuntimeError(counts)
    assert len(ledger)==795 and len(local)==438

def timing(record):
    local={x['visit']:x['header_sha256'] for x in rows(archived(A/'WFI09_receipts.csv'))}
    coords=SkyCoord(*TARGET,unit='deg').cartesian.xyz.value
    items=[]
    for r in ledger:
        v,d=r['visit'],r['detector']
        f=(Path('/headers') if v in local else O/'headers')/(v+'.asdf')
        digest=sha(f)
        if v in local:
            assert digest==local[v]
        else:
            receipt=json.loads(f.with_suffix('.json').read_text())
            assert digest==receipt['sha']
        with asdf.open(f,lazy_load=True) as h:
            m=h['roman']['meta']
            assert m['filename']==f'r{v}_0001_{d.lower()}_f146_cal.asdf'
            assert str(m['observation']['visit_id'])==v and m['instrument']['detector']==d
            e=m['ephemeris']
            assert e['type'] in ('DEFINITIVE','PREDICTED') and e['ephemeris_reference_frame']=='ICRS/BCRS', (v,e)
            t0,t1=[Time(str(m['exposure'][x+'_time']),scale='utc') for x in ('start','end')]
            assert abs((t0-Time(datetime.fromisoformat(r['utc']))).sec)<1 and 60<(t1-t0).sec<80
            mid=t0+(t1-t0)*.5
            delta=(mid-Time(e['time'],format='mjd',scale='utc')).sec
            pos,vel=[np.array([e[k+'_'+s] for s in 'xyz']) for k in ('spatial','velocity')]
            assert abs(delta)<300 and 1.4e8<np.linalg.norm(pos)<1.6e8 and 25<np.linalg.norm(vel)<35,(v,delta,pos)
            delay=float((pos+vel*delta)@coords/299792.458)
            bjd=float(mid.tdb.jd1+mid.tdb.jd2+delay/86400)
            # Direct projection must agree with the angle to the observer's position vector.
            direction=SkyCoord(*pos,representation_type='cartesian',unit='km')
            assert abs(np.linalg.norm(pos)*np.cos(direction.separation(SkyCoord(*TARGET,unit='deg')).rad)/299792.458-pos@coords/299792.458)<1.e-7
            if not any(x['detector']==d for x in items):
                c=np.array(m['wcs'].invert(*np.array([TARGET]+gaia).T,with_bounding_box=False)).T
                out(d+'_geometry',dict(xy=c.tolist(),offsets=(c-c[0]).tolist()))
            items.append(dict(visit=v,detector=d,used=int(r['used']),mid_utc=mid.utc.isot,
                bjd_tdb=bjd,light_s=delay,ephem_dt_s=float(delta),vector=e['type'],
                vel_proj_kms=float(vel@coords),pa_v3_deg=float(m['pointing']['pa_v3']),
                pa_ap_deg=float(m['pointing']['pa_aperture']),jitter_major=float(m['guide_star']['jitter_major']),
                jitter_minor=float(m['guide_star']['jitter_minor']),sha256=digest))
        if len(items)%100==0: print(len(items),mid.isot,bjd,delay)
    assert np.all(np.diff([x['bjd_tdb'] for x in items])>0)
    for a,b in zip(items,items[1:]):
        dt=(b['bjd_tdb']-a['bjd_tdb'])*86400
        if dt<600:
            assert abs(b['light_s']-a['light_s']-dt*a['vel_proj_kms']/299792.458)<.005
    table('clock',items)
    for d in BANDS:
        for key in ['light_s','ephem_dt_s','pa_v3_deg','pa_ap_deg']:
            print(d,key,np.percentile([x[key] for x in items if x['detector']==d],[0,50,100]))
    record('midpoint','succeeded',n=len(items),digest=sha(O/'clock.csv'))

def valid(a,e,d):
    return (d==0)&np.isfinite(a)&np.isfinite(e)&(e>0)
def cutout(r):
    path=P/r['path']
    assert sha(path)==r['sha256']
    with asdf.open(path,lazy_load=True) as f:
        xy=np.asarray(f['wcs'].invert(*np.asarray([TARGET]+gaia).T,with_bounding_box=False)).T-r['bounds']
        return [np.array(f[k]) for k in ['data','err','dq']],xy
def data_rows(d):
    return [r for r in ledger if r['detector']==d]
def clock(d):
    return np.array([float(r['bjd_tdb']) for r in rows(O/'clock.csv') if r['detector']==d])
def accepted(d):
    return np.array([r['used']=='1' for r in data_rows(d)])
def pixels(record):
    early={r['visit']:r for r in records('m_products') if r['detector']=='WFI08'}
    main,extra=[pack(A/(x+'.npz')) for x in ['WFI09','extra']]
    for d in BANDS:
        frames=[]
        if d=='WFI08':
            for r in data_rows(d):
                item=early[r['visit']]
                arrays,p=cutout(item)
                assert arrays[0].shape==(129,129)
                frames.append(arrays+[p[0],item['bounds']])
        else:
            indices={v:(a,j) for a in [main,extra] for j,v in enumerate(a['visit'])}
            for r in data_rows(d):
                a,j=indices[r['visit']]
                assert a['source'][0]==SOURCE
                frames.append([a[k][j,0] for k in ['data','err','dq','xy','origin']])
        a,e,q,x,o=map(np.stack,zip(*frames))
        xy=np.array([[float(r['x']),float(r['y'])] for r in data_rows(d)])
        assert np.max(abs(x-np.rint(x)+16-xy))<1e-4
        save_npz(O/(d+'.npz'),data=a,err=e,dq=q,xy=x,origin=o)
        print(d,a.shape,x.min(0),x.max(0),np.unique(q,return_counts=True)[0][:20],o[:2])
        record('verified_inputs','succeeded',detector=d,count=len(x))


def wave(t,p):
    return np.c_[np.cos(2*np.pi*t/p),np.sin(2*np.pi*t/p)]
def relative(d):
    return (clock(d)-2461374.5)*24
def phot(d,arm='primary'):
    a=cached(d)
    m=accepted(d)
    if arm!='primary': m=np.array([r['matched']=='1' for r in data_rows(d)])
    rate=np.array([float(r[arm]) for r,k in zip(data_rows(d),m) if k])
    return relative(d)[m],100*(rate/np.median(rate)-1),np.c_[np.ones(m.sum()),nuisance(a['xy'][m])]

def jack(vals):
    return np.std(vals,axis=0)*np.sqrt(len(vals)-1)
def diffs(d):
    # Native-pixel fit of a matched reference and the variable light simultaneously.
    # First fit kernel coefficients away from the target, then let each pixel have
    # its own response to these coefficients and to measured fractional phase.
    a=cached(d)
    use=accepted(d)
    data,err,dq,xy=[a[k][use] for k in ('data','err','dq','xy')]
    c=np.rint(xy).astype(int)
    gy,gx=np.mgrid[-16:17,-16:17]
    take=np.arange(len(c))[:,None,None],gy+c[:,1,None,None],gx+c[:,0,None,None]
    im=data[take].astype(float)
    good=valid(im,err[take],dq[take])
    sky=np.nanmedian(np.where(good,im,np.nan),axis=(1,2))
    im-=sky[:,None,None]
    ref=np.nanmedian(np.where(good,im,np.nan),axis=0)
    # Unsupported pixels cannot enter the matching kernel fit or phase maps.
    radius=np.hypot(gx,gy)
    smooth=gaussian_filter(np.nan_to_num(ref),.6)
    grad=np.gradient(smooth)
    ker=np.stack([np.ones_like(gx),smooth,*grad,gaussian_filter(smooth,1)-smooth],axis=-1)
    weights=1/np.sqrt(np.maximum(abs(smooth),np.nanmedian(abs(smooth))))
    coef=[]
    for i in range(len(c)):
        m=good[i]&np.isfinite(ref)&(radius>4.5)&(radius<15.5)
        coef.append(np.linalg.lstsq(ker[m]*weights[m,None],(im[i,m]-ref[m])*weights[m],rcond=None)[0])
    t=relative(d)[use]
    z=np.c_[np.ones(len(c)),nuisance(xy-c+16),coef]
    clock_wave=wave(t,periods[0])
    y=100*(np.array([float(v['primary']) for v in data_rows(d) if v['used']=='1']))
    b=np.linalg.lstsq(np.c_[z,clock_wave],y,rcond=None)[0][-2:]
    u=b/np.linalg.norm(b)
    X=np.c_[z,clock_wave@u,clock_wave@[-u[1],u[0]]]
    # Assemble per-pixel normal equations in manageable groups of equal masks.
    flat=im.reshape(len(c),-1)
    validpix=good.reshape(len(c),-1)
    masks,g=np.unique(validpix.T,axis=0,return_inverse=True)
    blocks=np.floor(t-t.min())
    maps=[]
    for group in [None]+list(np.unique(blocks)):
        coeff=np.full((2,flat.shape[1]),np.nan)
        for j,mask in enumerate(masks):
            m=mask if group is None else mask&(blocks!=group)
            if m.sum()<len(t)*.45: continue
            sel=np.flatnonzero(g.flatten()==j)
            coeff[:,sel]=(np.linalg.pinv(X[m])[-2:])@(flat[m][:,sel]-ref.flatten()[sel])
        maps.append(coeff.reshape(2,33,33))
    return ref,np.array(maps),np.median(xy-c,axis=0),good.mean(0),np.array(coef),u

def dia(record):
    summary={}
    for d in BANDS:
        ref,maps,sub,cover,params,u=diffs(d)
        save_npz(O/('difference_'+d+'.npz'),median=ref,maps=maps,coverage=cover,kernel=params,phase=u)
        gy,gx=np.mgrid[-16:17,-16:17]
        def center(img):
            m=(np.hypot(gx,gy)<3.2)&np.isfinite(img)
            x,y=gx[m],gy[m]
            v=img[m]
            def cost(p):
                a,b,dx,dy,sx,sy=p
                return v-a*np.exp(-.5*(((x-dx)/sx)**2+((y-dy)/sy)**2))-b
            return least_squares(cost,[v.max(),np.median(v),0,0,.8,.8],
                bounds=([0,-np.inf,-1.8,-1.8,.35,.35],[np.inf,np.inf,1.8,1.8,2.0,2.0])).x
        static=center(ref)
        position=np.array([center(v[0])[2:4] for v in maps])
        displacement=position[0]-static[2:4]
        err=jack(position[1:])
        report=dict(ref_xy=static[2:4].tolist(),wcs_xy=sub.tolist(),variable_xy=position[0].tolist(),
            delta_xy=displacement.tolist(),radial_px=float(np.linalg.norm(displacement)),se_xy=err.tolist(),
            phase_direction=u.tolist(),locations=[])
        for k,(cx,cy) in enumerate(np.array(load(d+'_geometry')['offsets'])+static[2:4]):
            # Use same template and derivative support on each delete-block replicate.
            x,y=gx-cx,gy-cy
            radius=np.hypot(x,y)
            m=(radius<3.4)&np.isfinite(maps).all((0,1))
            psf=np.exp(-.5*((x/static[4])**2+(y/static[5])**2))
            core=(radius<=1.6)
            row=dict(star=['target','near','far'][k],pixels=int(m.sum()),core=int(np.sum(core&m)),total_core=int(core.sum()))
            if m.sum()>10 and np.sum(core&m)>=2:
                X=np.stack([psf,x*psf,y*psf,1+0*x,x,y],axis=-1)[m]
                betas=maps[:,:,m]@np.linalg.pinv(X).T
                val,sig=betas[0,:,:3],jack(betas[1:,:,:3])
                row.update(peak_dx_dy=val.tolist(),se=sig.tolist(),z=(val/sig).tolist())
            report['locations'].append(row)
        summary[d]=report
        print(d,report)
        record('localization','succeeded',field=d,offset=report['radial_px'])
    out('dia',summary)


def stars(a,e,q):
    from astropy.stats import sigma_clipped_stats
    from real_photometry import sources
    from scipy.spatial import cKDTree
    from roman_dense_photometry import psf_samples
    g=valid(a,e,q)
    _,bg,noise=sigma_clipped_stats(a,mask=~g)
    frame=np.where(g,a-bg,0.),e,q,~g,noise
    cat,xy=sources(frame[0],frame[3],noise)
    flux=np.maximum(np.array(cat['flux']),1e-9)
    rat=np.array([flux[k].sum() for k in cKDTree(xy).query_ball_point(xy,7.)])/flux-1
    dist=np.linalg.norm(xy-np.array(a.shape[::-1])/2,axis=1)
    ids=[j for j in np.argsort(-flux) if dist[j]>18 and rat[j]<.35 and psf_samples(frame,xy[j]) is not None]
    return frame,xy,ids

def offsets(img,forced,center):
    # Static peaks within 15 pixels, including forced sky positions of the two bright stars.
    from astropy.stats import sigma_clipped_stats
    _,bg,s=sigma_clipped_stats(img,mask=~np.isfinite(img))
    im=np.nan_to_num(img-bg)
    y,x=np.indices(img.shape)
    r=np.hypot(x-center[0],y-center[1])
    peaks=np.argwhere((im==maximum_filter(im,3))&(r<=15)&(im>5*s))
    pos=list(forced)
    for i,j in sorted(peaks,key=lambda k:-im[tuple(k)]):
        v=np.maximum(im[i-1:i+2,j-1:j+2],0.)
        delta=np.array([j,i])-center+np.average(np.indices((3,3))[::-1].reshape(2,-1),axis=1,weights=v.ravel())-1
        if np.min(np.linalg.norm(pos-delta,axis=1))>1.65: pos.append(delta)
    return np.array(pos)

def multi_fit(a,e,q,positions,model):
    """Fit signed fluxes with fixed relative astrometry and a shared planar sky."""
    x0,y0=positions[0]
    yy,xx=np.mgrid[-16:17,-16:17]
    x,y=xx+round(x0),yy+round(y0)
    im,unc,flags=a[y,x],e[y,x],q[y,x]
    g=valid(im,unc,flags)
    core=np.hypot(x-x0,y-y0)<2.4
    if (g&core).sum()<9: raise ValueError('Insufficient unflagged core')
    # Use full PSF normalization even for a clipped neighbor at the edge.
    sx,sy=positions.T
    planes=np.maximum(model.evaluate(x[:,:,None],y[:,:,None],1.,sx,sy),0)
    norm=np.sum(np.maximum(model.evaluate(xx[:,:,None]+np.rint(sx),yy[:,:,None]+np.rint(sy),1.,sx,sy),0),axis=(0,1))
    planes/=norm
    mat=np.concatenate([planes,np.stack([np.ones_like(xx),xx/16,yy/16],axis=-1)],axis=2)
    X=mat[g]/unc[g,None]
    Y=im[g]/unc[g]
    coeff,_,rank,_=np.linalg.lstsq(X,Y,rcond=None)
    if rank!=X.shape[1]: raise ValueError('Degenerate design')
    r=Y-X@coeff
    inflation=max(1.,np.sqrt(np.mean(r[core[g]]**2)))
    return coeff[:3],float(np.sqrt(np.linalg.inv(X.T@X)[0,0])),float(inflation),float(r@r/(len(Y)-rank))

def scene(record):
    from roman_dense_photometry import psf_samples,median_epsf
    from roman_lmc_microstamps_science import frame_for
    summary={}
    for d in BANDS:
        a=cached(d)
        ref=cached('difference_'+d)['median']
        scene_xy=offsets(ref,np.array(load(d+'_geometry')['offsets']),np.array([16.,16.]))
        samples=[]; ids=set()
        if d=='WFI09':
            b=pack(A/'WFI09.npz')
            for i in range(1,len(b['source'])):
                for j in range(0,438,6):
                    v=psf_samples(frame_for({k:b[k][j] for k in ('data','err','dq')},i),b['xy'][j,i])
                    if v is not None: samples.append(v); ids.add(i)
        else:
            for j in range(0,216,4):
                frame,xy,stars_j=stars(*[a[k][j] for k in ('data','err','dq')])
                for idx in stars_j:
                    samples.append(psf_samples(frame,xy[idx]))
                    ids.add(tuple(np.rint((xy[idx]-a['xy'][j])/3).astype(int)))
        print(d,'samples',len(samples),'ref groups',len(ids),'scene',len(scene_xy))
        psf=median_epsf(samples,ids,record,d)
        measurements=[]
        for j in np.flatnonzero(accepted(d)):
            pos=scene_xy+a['xy'][j]
            b,se,inf,chi=multi_fit(a['data'][j],a['err'][j],a['dq'][j],pos,psf)
            measurements.append(dict(visit=data_rows(d)[j]['visit'],flux=b[0],near=b[1],far=b[2],formal=se,
                                      core_inflation=inf,reduced_chi2=chi))
        table('scene_'+d,measurements)
        t,y,z=phot(d)
        v=np.array([x['flux'] for x in measurements])
        w=100*(v/np.median(v)-1)
        X=np.c_[z,wave(t,periods[0])]
        def fit(value,m):
            b=np.linalg.lstsq(X[m],value[m],rcond=None)[0]
            return np.r_[b[-2:],np.linalg.norm(b[-2:]),np.std(value[m]-X[m]@b)]
        def summaryfit(signal):
            p=fit(signal,np.ones(len(t),bool))
            groups=np.floor(t-t.min())
            se=jack([fit(signal,groups!=b) for b in np.unique(groups)])
            return dict(semi=float(p[2]),se=float(se[2]),rms=float(p[3]),phase=float(np.arctan2(p[1],p[0])/2/np.pi))
        info=dict(positions=scene_xy.tolist(),psf=summaryfit(w),aperture=summaryfit(y),
                  n_samples=len(samples),n_groups=len(ids),median_chi2=float(np.median([x['reduced_chi2'] for x in measurements])))
        print(d,info['psf'],info['aperture'],info['median_chi2'])
        summary[d]=info
        record('scene','succeeded',stars=len(scene_xy),n=len(t),field=d)
    out('scene',summary)


def colors(record):
    from roman_lmc_discovery_sed import smooth_local_psf
    from roman_lmc_offline_colors import core_floor
    from roman_dense_photometry import median_epsf,psf_samples
    from scipy.spatial import cKDTree
    rec=records('q_products')+records('q_retries')
    assert len(rec)==19 and len(set(r['product'] for r in rec))==19
    # Project detections into a local tangent plane. Require two independent stamps
    # for a new neighbor. The two Gaia neighbors are always in the fit.
    scale=np.array([np.cos(np.deg2rad(TARGET[1])),1.])*3600/.11
    sky=list((np.array([TARGET]+gaia)-TARGET)*scale)
    stack=[]
    for j,r in enumerate(rec):
        (a,e,q),centers=cutout(r)
        delta=offsets(np.where(valid(a,e,q),a,np.nan),centers-centers[0],centers[0])
        if len(delta)<=3: continue
        with asdf.open(P/r['path']) as f:
            sky_i=np.array(f['wcs'](*(delta[3:]+centers[0]+r['bounds']).T)).T
        stack.extend([(v,j) for v in (sky_i-TARGET)*scale])
    if stack:
        tree=cKDTree([v for v,j in stack])
        clusters=[]
        for v,j in stack:
            ids=tree.query_ball_point(v,.8)
            n=len(set(stack[i][1] for i in ids))
            if n>=2: clusters.append((n,np.median([stack[i][0] for i in ids],axis=0)))
        for n,c in sorted(clusters,key=lambda x:-x[0]):
            if np.min(np.linalg.norm(sky-c,axis=1))>1.65: sky.append(c)
    world=TARGET+np.array(sky)/scale
    out('q_positions',world.tolist())
    result=[]
    for r in rec:
        (a,e,q),pos=cutout(r)
        with asdf.open(P/r['path']) as f:
            centers=np.array(f['wcs'].invert(*world.T,with_bounding_box=False)).T-r['bounds']
        assert np.allclose(centers[:3],pos)
        center=centers[0]
        yy,xx=np.indices(a.shape)
        clean=valid(a,e,q)
        masked=int((~clean&(np.hypot(xx-center[0],yy-center[1])<=1.75)).sum())
        item=dict(visit=r['visit'],band=r['filter'],core_masked=masked,n_stars=len(world),status='masked')
        result.append(item)
        if masked: continue
        frame,xy,ids=stars(a,e,q)
        item['n_psf']=len(ids)
        try:
            if len(ids)<10: raise ValueError('Insufficient independent ePSF training stars')
            fits=[]
            for part in [ids[::2],ids[1::2]]:
                model=smooth_local_psf(frame,xy[part])
                b,s,h,chi=multi_fit(a,e,q,centers,model)
                fits.append((b[0],s,h,chi))
            primary=smooth_local_psf(frame,xy[ids])
            flux,formal,infl,chi=multi_fit(a,e,q,centers,primary)
            rate=flux[0]
            factor=r['conversion_megajanskys']*r['pixelarea_steradians']*1e12
            # Estimate model response using disjoint stars, with no tuning on Q colors.
            calib=[]
            for tr,test in [(ids[::2],ids[1::2]),(ids[1::2],ids[::2])]:
                try: calib.append(core_floor(frame,xy,smooth_local_psf(frame,xy[tr]),test))
                except ValueError: pass
            if not calib: raise ValueError('Insufficient withheld calibrators')
            floor=max(x[0] for x in calib)
            sys=max(abs(fits[0][0]-fits[1][0]),abs(rate)*floor)
            if len(ids)>=25:
                emp=median_epsf([psf_samples(frame,xy[i]) for i in ids],set(ids),record,r['visit'])
                alternative=multi_fit(a,e,q,centers,emp)[0][0]
                sys=max(sys,abs(rate-alternative))
            terms=np.array([formal*infl,sys,rate*r['conversion_uncertainty']/r['conversion_megajanskys']])*factor
            unc=np.linalg.norm(terms)
            value=rate*factor
            detect=value>3*unc
            item.update(status='measured' if detect else 'weak',flux_ujy=value,err_ujy=unc,formal_ujy=formal*factor,
                core_err_ujy=terms[0],model_ujy=terms[1],scale_ujy=abs(terms[2]),floor_frac=floor,
                n_cal=sum(k for _,k in calib),chi2=chi,mag_ab=23.9-2.5*np.log10(value) if detect else None,
                err_mag=2.5/np.log(10)*unc/value if detect else None)
        except (ValueError,RuntimeError,np.linalg.LinAlgError) as exc:
            item.update(status='unresolved',reason=str(exc))
        print(r['filter'],r['visit'][-4:],len(ids),item['status'],item.get('reason',''),item.get('mag_ab'),item.get('err_mag'))
    csv_output(O/'colors.csv',result,fields=list(dict.fromkeys(k for v in result for k in v)))
    record('colors','succeeded',count=len(result),scene=len(world))


def independent_phase():
    from scipy.optimize import minimize_scalar
    data=[phot(d) for d in BANDS]
    t0=data[0][0].mean()
    def fit(data,f,m):
        t,y,z=data
        X=np.c_[z,wave(t-t0,1/f)]
        b=np.linalg.lstsq(X[m],y[m],rcond=None)[0]
        res=y[m]-X[m]@b
        return res@res,np.arctan2(b[-1],b[-2])/(2*np.pi)
    def result(m):
        f=minimize_scalar(lambda x:fit(data[1],x,m)[0],method='bounded',bounds=(.58,.61),options={'xatol':1.e-11}).x
        p9=fit(data[1],f,m)[1]
        p8=fit(data[0],f,slice(None))[1]
        return np.array([1/f,(p8-p9+.5)%1-.5])
    value=result(slice(None))
    rec=[]
    for width in (.5,1,2):
        sigma=[]
        for i,(t,y,z) in enumerate(data):
            groups=np.floor((t-t.min())/width)
            if i==1:
                test=np.array([result(groups!=k) for k in np.unique(groups)])
                err=jack(test[:,0])
                delta=test[:,1]-value[1]
            else:
                f=1/value[0]
                delta=np.array([fit(data[0],f,groups!=k)[1] for k in np.unique(groups)])-fit(data[0],f,slice(None))[1]
            sigma.append(float(jack((delta+.5)%1-.5)))
        rec.append(dict(block_h=width,period_h=float(value[0]),se_h=float(err),phase_offset=float(value[1]),
             phase08_se=sigma[0],propagated09_se=sigma[1],combined_se=float(np.linalg.norm(sigma)),
             first_order=float((data[1][0].mean()-t0)*err/value[0]**2)))
    return rec

def gp_terms(d,fg,scale,ratios,tau,arm):
    """Project out separate nuisance terms. Return log-L quadratic in a common sine."""
    t,y,z=phot(d,arm)
    dt=np.abs(t[:,None]-t)
    waves=np.hstack([wave(t,1/f) for f in fg])
    series=[]
    for r in ratios:
        for h in (tau if r else [1]):
            a=dt*np.sqrt(3)/h
            L=cholesky(np.eye(len(y))+r*r*(1+a)*np.exp(-a),lower=True)
            T=solve_triangular(L,np.c_[z,y,waves],lower=True)
            k=z.shape[1]
            Q,R=np.linalg.qr(T[:,:k])
            Y=T[:,k:]-Q@(Q.T@T[:,k:])
            W=Y[:,1:].reshape(len(t),len(fg),2)
            b=Y[:,0]@Y[:,1:]
            g=np.einsum('ijk,ijl->jkl',W,W)
            ldet=-np.log(np.diag(L)).sum()-np.log(abs(np.diag(R))).sum()
            base=ldet-(len(y)-k)*np.log(scale)-.5*(Y[:,0]@Y[:,0])/scale**2
            # Constant prior over each fixed grid of log noise scales.
            terms=np.column_stack([g[:,0,0],g[:,0,1],g[:,1,1],b.reshape(-1,2)])
            series.append((base,terms,r,h))
    return series

def marginal(a,b,idx,scale,prior_sd=4.,sparse=False):
    # Match equal-prior cells across hypotheses. Drop cells many log-units
    # below the single-epoch profile before combining the two detectors.
    sets=[]
    for seq in (a,b):
        terms=np.stack([x[1][idx] for x in seq])
        c0=np.array([x[0] for x in seq])
        H=np.column_stack([np.full(len(scale),v[2]) for v in seq]).T
        if sparse:
            terms,c0,H=terms[::2],c0[::2,::2],H[::2,::2]
        g,j,h,u,v=terms.T
        gain=(u*u*h+v*v*g-2*j*u*v)/(g*h-j*j)
        sc=scale[::2] if sparse else scale
        top=c0+gain[:,None]/2/sc**2
        ii,jj=np.where(top>top.max()-27)
        sets.append(np.c_[c0[ii,jj]-np.log(top.size),terms[ii]/sc[jj,None]**2,H[ii,jj]])
    left,right=sets
    g,j,h,u,v=[left[:,k,None]+right[:,k] for k in range(1,6)]
    g+=prior_sd**-2
    h+=prior_sd**-2
    det=g*h-j*j
    s=left[:,0,None]+right[:,0]+.5*((h*u*u+g*v*v-2*j*u*v)/det-np.log(det))-2*np.log(prior_sd)
    ll=logsumexp(s)
    prob=np.exp(s-ll)
    return ll, np.array([np.sum(prob*(h*u-j*v)/det),np.sum(prob*(g*v-j*u)/det)]), [float(left[:,-1]@prob.sum(1)),float(right[:,-1]@prob.sum(0))]

def noise(record):
    out('phase_transfer',independent_phase())
    print(load('phase_transfer'))
    gap=phot('WFI09')[0].mean()-phot('WFI08')[0].mean()
    ref=1/periods[0]
    strict=1/read(J/'joint.json')['exclude8']['best']['period_h']
    print('strict offset',gap*(strict-ref))
    results={}
    for arm in ['primary','exclude8','r25']:
        # Integrate frequency over equal-width cycle-count cells, including
        # the nearest longer-period options. Keep the frequency prior fixed.
        cells=np.arange(-2,4)
        grid=ref+(cells[:,None]+np.linspace(-.5,.5,81))/gap
        scale=np.geomspace(.32,6.,49)
        tau=np.geomspace(.035,3.,7)
        ratios=np.geomspace(.03,3.,7)
        fg=grid.ravel()
        ds=[gp_terms(d,fg,scale,ratios,tau,arm) for d in BANDS]
        table_rows=[]
        for mode in ['default','wide_signal_prior','sparse_grid']:
            if arm!='primary' and mode!='default':continue
            fits=[marginal(*ds,j,scale,10. if mode=='wide_signal_prior' else 4.,mode=='sparse_grid') for j in range(len(fg))]
            ll=np.array([r[0] for r in fits]).reshape(grid.shape)
            wt=np.ones(81);wt[[0,-1]]=.5
            evid=logsumexp(ll+np.log(wt),axis=1)-np.log(80)
            mass=np.exp(evid-logsumexp(evid))
            res=[]
            for k,c in enumerate(cells):
                q=np.exp(ll[k]-logsumexp(ll[k],b=wt))*wt
                p=1/grid[k]
                avg=q@p
                i=int(np.argmax(ll[k]))
                _,coef,red=fits[k*81+i]
                rec=dict(cycle=int(c),mode_period_h=float(p[i]),period_mean_h=float(avg),
                        within_sd_h=float(np.sqrt(q@(p-avg)**2)),ln_B0_over_k=float(evid[2]-evid[k]),
                        weight=float(mass[k]),phase_max_cycles=float(np.arctan2(coef[1],coef[0])/2/np.pi),semi=float(np.linalg.norm(coef)),
                        red_to_white=red)
                res.append(rec)
                if mode=='default':
                    for j,v in enumerate(grid[k]):
                        table_rows.append(dict(cycle=int(c),freq_h=v,relative_log_likelihood=ll[k,j]-ll.max()))
            print(arm,mode,[(r['cycle'],round(r['ln_B0_over_k'],3),round(r['weight'],4)) for r in res])
            results[arm+'_'+mode]=res
            out('bayes',results)
        table('profile_'+arm,table_rows)
        record('gp','succeeded',arm=arm)


def catalogs(record):
    """Use the MAST ObsCore TAP endpoint. Preserve exact queries and footprint checks."""
    from collections import Counter
    import re
    ra,dec=TARGET
    url='https://mast.stsci.edu/vo-tap/api/v0.1/caom/sync'
    q0="SELECT TOP 10000 * FROM ivoa.obscore WHERE "
    # First try direct footprint intersections. Fall back to a broad center
    # query and test the archived STC-S polygons in the tangent plane.
    attempts=[]
    out_rows=[]
    def inside(region):
        parts=re.split(r'\b(POLYGON|CIRCLE)\b',region.upper())
        if len(parts)<3:return 'unknown'
        for shape,part in zip(parts[1::2],parts[2::2]):
            v=[float(x) for x in re.findall(r'[-+]?\d+(?:\.\d+)?(?:[Ee][-+]?\d+)?',part)]
            if shape=='CIRCLE':
                if len(v)!=3:return 'unknown'
                if SkyCoord(*v[:2],unit='deg').separation(SkyCoord(*TARGET,unit='deg')).deg<=v[-1]:return 'yes'
            else:
                if len(v)<6 or len(v)%2:return 'unknown'
                vec=SkyCoord(*np.array(v).reshape(-1,2).T,unit='deg')
                xy=vec.transform_to(SkyCoord(*TARGET,unit='deg').skyoffset_frame()).cartesian.xyz.value
                if np.any(xy[0]<=0):continue
                x,y=xy[1:]/xy[0]
                x1,y1=np.roll(x,1),np.roll(y,1)
                sel=(y>0)!=(y1>0)
                if np.sum((x[sel]-y[sel]*(x1-x)[sel]/(y1-y)[sel])>0)%2:return 'yes'
        return 'no'
    for tag in ['HST','JWST']:
        queries=[
          f"1=INTERSECTS(s_region,CIRCLE('ICRS',{ra},{dec},0.00005556)) AND obs_collection='{tag}'",
          f"1=CONTAINS(POINT('ICRS',s_ra,s_dec),CIRCLE('ICRS',{ra},{dec},0.12)) AND obs_collection='{tag}'",
          f"s_ra BETWEEN {ra-.35} AND {ra+.35} AND s_dec BETWEEN {dec-.12} AND {dec+.12} AND obs_collection='{tag}'"]
        for i,where in enumerate(queries):
            query=q0+where
            req=dict(utc=datetime.now(timezone.utc).isoformat(),collection=tag,query=query,url=url)
            attempts.append(req)
            try:
                res=requests.get(url,params=dict(REQUEST='doQuery',LANG='ADQL',FORMAT='csv',QUERY=query),timeout=(10,65))
                req['http']=res.status_code
                res.raise_for_status()
                body=res.content
                reader=csv.DictReader(io.StringIO(body.decode('utf-8-sig')))
                assert 's_region' in reader.fieldnames
                data=list(reader)
                assert len(data)<10000 and all(x['obs_collection']==tag for x in data)
                path=O/('mast_'+tag+'.csv')
                save_bytes(path,body)
                req.update(count=len(data),sha256=sha(path))
                for row in data:
                    if row['dataproduct_type']!='image':continue
                    out_rows.append(dict(collection=tag,obs_id=row['obs_id'],camera=row['instrument_name'],
                        target_inside=inside(row['s_region']),level=row['calib_level'],start_mjd=row['t_min'],
                        exptime_s=row['t_exptime'],em_min_m=row['em_min'],em_max_m=row['em_max'],footprint=row['s_region']))
                print(tag,i,len(data),Counter((r['camera'],r['target_inside']) for r in out_rows if r['collection']==tag))
                break
            except Exception as e:
                req.update(error=type(e).__name__+': '+str(e)[:160])
                print(tag,i,req['error'])
            finally:
                out('mast_query',attempts)
        else:continue
        record('mast','succeeded',collection=tag,rows=len(data))
    csv_output(O/'overlap.csv',out_rows,fields='collection obs_id camera target_inside level start_mjd exptime_s em_min_m em_max_m footprint'.split())
    if len([r for r in attempts if 'count' in r])!=2:raise RuntimeError('Incomplete MAST queries')


def audit_catalogs():
    import roman_lmc_source_820_catalogs as cat
    from urllib.parse import unquote_plus
    data=read(A/'cones-WFI09.json')
    query=data['queries']
    source=SkyCoord(*TARGET,unit='deg')
    receipts=A/'receipts'/'WFI09'
    entries=[]
    def add(name,key,stars,radius,tag='position',identifier=None):
        file=archived(receipts/key,A/'SHA256SUMS')
        receipt=json.loads(file.read_text())
        assert receipt['status']==200
        candidates=sorted(stars,key=lambda s:s['separation_arcsec'])
        close=[s for s in candidates if s['separation_arcsec']<=2]
        def sid(v):
            return (v['columns'].get('SrcID','') if 'columns' in v else v.get('source_id',v.get('object_id','')))
        ps=[24*p for s in close for p in cat.periods(s,query['gaia_dr3']['metadata'] if 'gaia' in name else {})]
        sep=candidates[0]['separation_arcsec'] if candidates else None
        test=lambda mult:'no_position' if not close else ('no_period' if not ps else
             ('match' if any(abs(1/(mult*trial)-1/p)<.5/316.27 for trial in periods for p in ps) else 'different'))
        entries.append(dict(catalog=name,table=identifier or cat.VIZIER_TABLES.get(name,name),query_utc=data['utc'],
            radius_arcsec=radius,selection=tag,retained=len(candidates),within_2as=len(close),
            nearest_id=sid(candidates[0]) if candidates else None,nearest_arcsec=sep,nearest_px=sep/.11 if sep is not None else None,
            periods_h='|'.join(map(str,ps)),P=test(1),twice_P=test(2),receipt=key,sha256=sha(file)))
    for k,v in query.items():
        if k=='gaia_dr3':continue
        assert v['status']=='queried'
        key={'vsx':'WFI09-180283-aavso.json','ogle_ocvs':'ogle-ocvs-0.json'}.get(k,k+'-0.json')
        add(k,key,v['matches'],2 if k=='vsx' else 10,identifier='ogle.objects_all' if k=='ogle_ocvs' else None)
    gaia_rows=list(csv.DictReader(io.StringIO(json.loads(archived(receipts/'gaia_dr3-0.json',A/'SHA256SUMS').read_text())['body'])))
    for a in gaia_rows:
        ra,dec=float(a['ra']),float(a['dec'])
        motion=bool(a['pmra'] and a['pmdec'])
        if motion:
            ra+=float(a['pmra'])*10.9/3.6e6/np.cos(np.deg2rad(dec))
            dec+=float(a['pmdec'])*10.9/3.6e6
        a.update(separation_arcsec=float(source.separation(SkyCoord(ra,dec,unit='deg')).arcsec),pm_applied=motion)
    gaia_rows.sort(key=lambda a:a['separation_arcsec'])
    add('gaia_dr3','gaia_dr3-0.json',gaia_rows,30,'2026.9 where PM known','gaia_source')
    add('gaia_summary','gaia_dr3-0.json',[a for a in gaia_rows if a['vari_summary_id']],30,'2026.9 where PM known','vari_summary')
    for k,v in query['gaia_dr3']['metadata'].items():
        assert v['status']=='queried'
        ids={x['source_id'] for x in v['rows']}
        add('gaia_'+k,'gaia-'+k+'-0.json',[a for a in gaia_rows if a['source_id'] in ids],10,'IDs in prior 10 arcsec subset',k)
    table('catalogs',entries)
    print('receipts',len(entries),'Gaia',len(gaia_rows),sum(x['pm_applied'] for x in gaia_rows),[(a['catalog'],a['nearest_arcsec'],a['within_2as']) for a in entries if a['nearest_arcsec'] is not None])

def controls(d):
    if d=='WFI09':
        a=pack(A/'WFI09.npz')
        index={r['visit']:i for i,r in enumerate(data_rows(d))}
        times=relative(d)[[index[v] for v in a['visit']]]
        for j in range(1,len(a['source'])):
            yield int(a['source'][j]),times,a['data'][:,j,14:19,14:19],a['dq'][:,j,14:19,14:19],a['xy'][:,j]
    else:
        a=cached(d)
        for i,r in enumerate(read(Path('/prior/early.json'))['controls']):
            x,y=r['x']+10,r['y']+10
            yield i,relative(d),a['data'][:,y-2:y+3,x-2:x+3],a['dq'][:,y-2:y+3,x-2:x+3],a['xy']-48

def checks(record):
    audit_catalogs()
    summary={}
    for d in BANDS:
        a=cached(d)
        t,y,z=phot(d)
        flags=a['dq']
        n=len(flags)
        yy,xx=np.indices(flags.shape[1:])
        r=np.hypot(xx-a['xy'][:,0,None,None],yy-a['xy'][:,1,None,None])
        central=np.bitwise_or.reduce(np.where(r<3,flags,0).reshape(n,-1),axis=1)
        rates=accepted(d)
        info=dict(n=n,used=int(rates.sum()))
        for k,b in [('persistence',32),('saturation',2),('jumps',4),('any',4294967295)]:
            info[k]=[int(np.sum((subset&b)>0)) for subset in (central,central[rates])]
        # Check the identical physical target pixels in the immediately preceding
        # exposure on this detector. Do not extrapolate outside its stored cutout.
        prior=[]
        peak=np.nanmedian(np.nanmax(np.where(r<1.6,a['data'],np.nan),axis=(1,2)))
        for j in range(1,n):
            if (clock(d)[j]-clock(d)[j-1])*86400>300:continue
            cx,cy=a['xy'][j]+a['origin'][j]-a['origin'][j-1]
            x,y0=np.rint([cx,cy]).astype(int)
            if min(x,y0,len(xx)-1-x,len(xx)-1-y0)<2:continue
            sl=(j-1,slice(y0-2,y0+3),slice(x-2,x+3))
            prev=a['data'][sl]
            dq=flags[sl]
            ratio=np.nanmax(np.where(dq==0,prev,np.nan))/peak
            prior.append((j,int(np.any(dq&2)),int(np.any(dq!=0)),float(ratio)))
        info.update(prior_n=len(prior),prior_sat=sum(k[1] for k in prior),prior_incomplete=sum(k[2] for k in prior),
            prior_5x=sum(k[3]>5 for k in prior),prior_max=float(np.nanmax([k[3] for k in prior])))
        ph=wave(t,periods[0])
        def fit(y,z):
            X=np.c_[z,ph]
            b=np.linalg.lstsq(X,y,rcond=None)[0]
            return float(np.linalg.norm(b[-2:])),y-X@b
        x,y1=(a['xy'][rates]%1).T
        trig=np.c_[wave(x,1),wave(y1,1),wave(x+y1,1),wave(x-y1,1)]
        jitter=np.array([float(v['jitter_major']) for v in rows(O/'clock.csv') if v['detector']==d and v['used']=='1'])
        residual=fit(y,z)[1]
        info['semi_plain_cubic_fourier_jitter']=[fit(y,design)[0] for design in [z[:,:1],z,np.c_[z,trig],np.c_[z,trig,jitter]]]
        info['residual_corr_xy_jitter']=[float(np.corrcoef(residual,col)[0,1]) for col in [x,y1,jitter]]
        info['max_phase_trig_corr']=float(abs(np.corrcoef(np.c_[ph,trig].T)[:2,2:]).max())
        info['max_residual_trig_corr']=float(abs(np.corrcoef(np.c_[residual,trig].T)[0,1:]).max())
        controls_out=[]
        for star,t1,stamps,quality,pos in controls(d):
            valid_rows=(quality==0).all((1,2))&np.isfinite(stamps).all((1,2))&np.isfinite(pos).all(1)
            if valid_rows.sum()<45:continue
            v=stamps[valid_rows].sum((1,2))
            if np.median(v)<=0: continue
            t1=t1[valid_rows]
            Y=100*(v/np.median(v)-1)
            X=np.c_[np.ones(len(v)),nuisance(pos[valid_rows])]
            for h in (1,2,3):
                design=np.c_[X,wave(t1,periods[0]/h)]
                b=np.linalg.lstsq(design,Y,rcond=None)[0]
                controls_out.append(dict(star=star,n=len(v),harmonic=h,cos=b[-2],sin=b[-1],semi_pct=np.linalg.norm(b[-2:])))
        table('controls_'+d,controls_out)
        info['controls']=[]
        for h in (1,2,3):
            B=np.array([[r['cos'],r['sin']] for r in controls_out if r['harmonic']==h])
            info['controls'].append([len(B),float(np.linalg.norm(np.median(B,axis=0))),float(np.max(np.linalg.norm(B,axis=1)))])
        print(d,info)
        summary[d]=info
        record('checks','succeeded',field=d,n=len(controls_out))
    out('checks',summary)


def calibrate(record):
    # Estimate retrieval bias from native static target profiles. Signals are
    # added to each visit and differenced with the opposite sign at fixed kernel.
    def center(im):
        yy,xx=np.mgrid[-3:4,-3:4]
        m=(np.hypot(xx,yy)<3.2)&np.isfinite(im)
        x,y=xx[m],yy[m]
        v=im[m]
        def cost(p):
            a,b,dx,dy,sx,sy=p
            return v-a*np.exp(-.5*(((x-dx)/sx)**2+((y-dy)/sy)**2))-b
        return least_squares(cost,[v.max(),np.median(v),0,0,.8,.8],
            bounds=([0,-np.inf,-1.8,-1.8,.35,.35],[np.inf,np.inf,1.8,1.8,2.,2.])).x[2:4]
    results={}
    for d in BANDS:
        a=cached(d)
        use=accepted(d)
        diff=cached('difference_'+d)
        med=diff['median'][13:20,13:20]
        static=center(med)
        t=relative(d)[use]
        data,e,dq,xy=[a[k][use] for k in ('data','err','dq','xy')]
        c=np.rint(xy).astype(int)
        gy,gx=np.mgrid[-3:4,-3:4]
        take=np.arange(len(c))[:,None,None],gy+c[:,1,None,None],gx+c[:,0,None,None]
        im,good=data[take].astype(float),valid(data[take],e[take],dq[take])
        z=np.c_[np.ones(len(c)),nuisance(xy-c+16),diff['kernel']]
        u=diff['phase']
        phi=wave(t,periods[0])@np.array([u,[-u[1],u[0]]]).T
        X=np.c_[z,phi]
        design0=wave(t,periods[0])
        phases=wave(np.arange(12)/12,1)
        sims=np.zeros((12,7,7))
        clean=np.bitwise_or.reduce(np.where(np.hypot(gx+16-(xy[:,0]-c[:,0]+16)[:,None,None],
                      gy+16-(xy[:,1]-c[:,1]+16)[:,None,None])<3,dq[take],0).reshape(len(c),-1),axis=1)==0
        maps=np.full((3,7,7),np.nan)
        for i,j in np.ndindex(7,7):
            m=good[:,i,j]
            if m.sum()<len(t)*.45: continue
            proj=np.linalg.pinv(X[m])
            # Remove fitted harmonic before creating the modulated reference.
            base=z[m]@(proj@im[m,i,j])[:-2]
            inject=.022*(base[:,None]-np.median(med[np.hypot(gx,gy)>3]))*(design0[m]@phases.T)
            sims[:,i,j]=np.sum((proj[-2:]@inject).T*(phases@np.array([u,[-u[1],u[0]]]).T),axis=1)
            for k,(sel,Z) in enumerate([(m,X),(m&clean,X),(m,np.c_[z[:,:10],phi])]):
                maps[k,i,j]=(np.linalg.pinv(Z[sel])@im[sel,i,j])[-2]
        bias=np.array([center(im)-static for im in sims])
        offset=np.array([center(im)-static for im in maps])
        p=load('dia')[d]
        assert np.linalg.norm(offset[0]-p['delta_xy'])<.01
        t,y,z=phot(d)
        v=np.linalg.lstsq(np.c_[z,design0][clean],y[clean],rcond=None)[0]
        results[d]=dict(measured_xy=offset.tolist(),dist_px=np.linalg.norm(offset,axis=1).tolist(),n_clean=int(clean.sum()),
          clean_semi_pct=float(np.linalg.norm(v[-2:])),injected_offsets=bias.tolist(),bias_median=np.median(bias,axis=0).tolist(),
          bias_range=np.percentile(np.linalg.norm(bias,axis=1),[0,50,100]).tolist(),
          observed_minus_median_px=float(np.linalg.norm(offset[0]-np.median(bias,axis=0))))
        print(d,{k:v for k,v in results[d].items() if k!='injected_offsets'})
        record('centroid_response','succeeded',field=d,n=len(bias))
    out('bias',results)


def freeze(record):
    # Freeze against any new epoch before accessing any new photometry.
    # Each phase corresponds to the posterior mean sine coefficients at the
    # peak of a distinct frequency cell. No adjustment on future data.
    estimates=load('bayes')['primary_default']
    lockfile=O/'predictions.json'
    if lockfile.exists():
        assert load('predictions')['inputs']['bayes.json']==sha(O/'bayes.json')
        record('replay_existing','succeeded',sha256=sha(lockfile))
        return
    utc=datetime.now(timezone.utc)
    provenance={p:sha(O/p) for p in ['bayes.json','clock.csv','dia.json','checks.json','phase_transfer.json','colors.csv','catalogs.csv']}
    provenance['input_visits.csv']=sha(J/'visits.csv')
    lock=dict(target='WFI09-180283',icrs_deg=TARGET,utc_frozen=utc.isoformat(),
        version=1,inputs=provenance,scope='Prospective test on a new Roman F146 epoch. No third-epoch flux used.',
        sample='Use all time-ordered exposures from the first qualifying epoch after this commit. Report any skipped epoch with quality counts.',
        timing='BJD_TDB at exposure midpoint, Roman ICRS/BCRS spacecraft state. No UTC substitution.',
        reference_bjd_tdb=2461374.5,phase='(24 * (BJD_TDB - reference_bjd_tdb) / period_h - phase_max_cycles) modulo 1. Maximum is phase zero.',
        model='cosine of 2 pi times phase. Six equal prior cycle-count cells. Frozen BJD grid modes and phases from the primary Matérn 3/2 model.',
        controls='Use at least 10 local comparison stars with the same reduction. Each must be unsaturated with no known periodic match and no pixel overlap with the target.',
        quality='Use unflagged 2.5 px target aperture and exclude sky within 6 px of either Gaia neighbor. Fit an intercept and cubic fractional position terms. Retain every valid visit. Do not clip by flux.',
        coverage='Require >= 150 usable visits over >= 8 h, >= 4 cycles and >= 10 visits in each of 8 phase bins for every hypothesis.',
        phase_rule='Require a wrapped phase error <= 0.10 cycles at epoch mean. If elapsed-time period uncertainty alone exceeds 0.20 cycles or a competitor predicts phase within 0.20 cycles, that comparison is inconclusive.',
        coherence='Require positive signed semiamplitude >= 5 one-hour block jackknife standard errors at the frozen phase. Require the control median absolute projected amplitude < 0.30 pp.',
        localization='Require centroid separation <= 0.15 px, measurable cores and no target dipole or neighbor response at >= 3 block standard errors. Require consistent positive signed amplitudes in both time halves.',
        decision='Promote a unique clock only if one hypothesis passes all gates and all other phase-resolvable models fail, with no inconclusive competitors. Otherwise retain as unresolved. Report all outcomes before refitting. No subtype or novelty claim from these tests.',
        illustrative_epochs='Examples on the BJD grid, not an observation schedule. Phase uncertainty shown is from period alone and omits phase covariance and alias uncertainty.',
        hypotheses=[])
    for row in estimates:
        p=row['mode_period_h']
        phase=row['phase_max_cycles']
        samples=[]
        for date in [2461390.5,2461400.5,2461450.5]:
            dt=24*(date-lock['reference_bjd_tdb'])
            samples.append(dict(bjd_tdb=date,phase_cycles=(dt/p-phase)%1,
                linear_period_se_cycles=dt*row['within_sd_h']/p**2))
        hypo=dict(cycle_offset=row['cycle'],period_h=p,within_peak_sd_h=row['within_sd_h'],
                  phase_max_cycles=phase,semi_percent=row['semi'],predictions=samples)
        lock['hypotheses'].append(hypo)
        print(row['cycle'],p,row['within_sd_h'],phase,samples[0])
    out('predictions',lock)
    record('sealed_prediction','succeeded',utc=lock['utc_frozen'],sha256=sha(lockfile))

def report(record):
    lock=load('predictions')
    for k,digest in lock['inputs'].items():
        assert sha(J/'visits.csv' if k=='input_visits.csv' else O/k)==digest
    assert len(lock['hypotheses'])==6
    for key,grid in load('bayes').items():
        assert abs(sum(x['weight'] for x in grid)-1)<1.e-9
    # Cross-check shared sine integral with a direct Gaussian covariance for
    # each band jointly on a reduced sample using the identical nuisance prior.
    fg=np.array([1/periods[0]])
    sc=np.array([1.])
    ds=[gp_terms(d,fg,sc,[.5],[.3],'primary') for d in BANDS]
    ll,_,_=marginal(*ds,0,sc)
    def inputs(d):
        t,y,z=phot(d)
        a=np.abs(t[:,None]-t)*np.sqrt(3)/.3
        return y,z,wave(t,periods[0]),np.eye(len(t))+.25*(1+a)*np.exp(-a)
    p,q=map(inputs,BANDS)
    z=block_diag(p[1],q[1]); w=np.vstack((p[2],q[2])); y=np.r_[p[0],q[0]]
    L=cholesky(block_diag(p[3],q[3])+16*w@w.T,lower=True)
    Y=solve_triangular(L,y,lower=True)
    Q,R=np.linalg.qr(solve_triangular(L,z,lower=True))
    res=Y-Q@(Q.T@Y)
    expected=-np.log(np.diag(L)).sum()-np.log(abs(np.diag(R))).sum()-.5*(res@res)
    print('direct evidence error',abs(expected-ll))
    assert abs(expected-ll)<1e-6
    # Historical strict-mask peak offset measured in cycles over the retained times.
    p0=read(J/'joint.json')
    drift=(1/p0['exclude8']['best']['period_h']-1/p0['primary']['best']['period_h'])*p0['primary']['gap_mean_h']
    mag=next(r for r in rows(archived(Path('/prior/q_photometry.csv'))) if r['filter']=='F062' and r['status']=='measured')
    absolute=float(mag['ab_mag'])-18.477-np.array([.5,.2])
    out('verification',dict(alias_cycles=float(drift),gp_absolute_log_error=float(abs(expected-ll)),
         conditional_M_F062=absolute.tolist(),mu0=18.477,assumed_extinction=[.5,.2],
         calibration='Only a scenario using historical F062, not verified membership or a passband conversion'))
    record('numerics','succeeded',gp_delta=float(abs(expected-ll)))
    save_bytes(O/'analysis.py',Path(__file__).read_bytes())

def seal():
    from contextlib import closing
    with closing(sqlite3.connect('file:/output/progress.sqlite3?mode=ro&immutable=1',uri=True)) as db:
        assert db.execute('pragma integrity_check').fetchall()==[('ok',)]
        assert not db.execute('pragma foreign_key_check').fetchall()
        final=dict(db.execute('select job,status from runs order by id'))
        for stage in 'metadata timing pixels dia calibrate colors scene noise checks catalogs freeze report'.split():
            assert final['180283-review-'+stage]=='succeeded'
    listing=[]
    for f in sorted(O.rglob('*')):
        key=f.relative_to(O)
        if any(k.startswith('.') for k in key.parts) or not f.is_file() or f.name=='SHA256SUMS':continue
        assert f.suffix in {'.npz','.csv','.py','.json','.sqlite3','.asdf'}
        listing.append(sha(f)+'  '+key.as_posix()+'\n')
    save_bytes(O/'SHA256SUMS',''.join(listing).encode())
    print('sealed',len(listing))

