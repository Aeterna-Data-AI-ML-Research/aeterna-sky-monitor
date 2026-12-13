"""Offline astrometry, forced photometry and GP diagnostics for WFI09-180283."""
from contextlib import closing
import json, sqlite3, sys
from pathlib import Path
import asdf
from astropy.coordinates import SkyCoord
from astropy.stats import sigma_clipped_stats
import numpy as np
from scipy.ndimage import maximum_filter, map_coordinates, gaussian_filter, spline_filter
from scipy.optimize import least_squares
from scipy.special import logsumexp
from scipy.spatial import cKDTree
from roman_lmc_class_io import save_bytes,write_json,csv_output
from roman_lmc_discovery_pixels import save_npz
from roman_lmc_confirmation import archived
import roman_lmc_180283_review as old
from roman_lmc_180283_review import (TARGET, BANDS, sha, progress_run, resource_log,
    data_rows,accepted,nuisance,valid,rows,wave,periods,jack,records,cutout)
R=Path('/review')
O=Path('/output')
old.O=R
old.cached=lambda d: pack(archived(R/(d+'.npz')))
LOCK='22c650653b8b6ece5b4480f97041f5f74c7c80062308d4a104d77a0f24d6056b'
def pack(f):
    with np.load(f) as z: return {k:z[k] for k in z.files}
def previous(k):
    return json.loads(archived(R/(k+'.json')).read_text())
def load(k):
    return json.loads((O/(k+'.json')).read_text())
def put(k,obj):
    write_json(O/(k+'.json'),obj)
def table(k,obj):
    csv_output(O/(k+'.csv'),obj,fields=list(dict.fromkeys(key for r in obj for key in r)))
def main():
    stage=sys.argv[1]
    f,=Path('/lock').glob('WFI09-180283_*.json')
    assert sha(archived(f))==sha(archived(R/'predictions.json'))==LOCK
    archived(R/'clock.csv')
    with progress_run(O/'progress.sqlite3','180283-diagnostics-'+stage) as log:
        log('checksums','succeeded',lock=LOCK,script=sha(Path(__file__)),manifest=sha(R/'SHA256SUMS'))
        with resource_log(O/(stage+'_resources.csv'),working_set_guard=True) as res:
            globals()[stage](log)
        log('resources','succeeded',**res)
    if stage=='report': seal()

def local_axes(wcs):
    cx=np.asarray(wcs.invert(*TARGET,with_bounding_box=False))
    xv,yv=cx[:,None]+np.array([[0,1,0],[0,0,1]])
    sky=SkyCoord(*wcs(xv,yv),unit='deg')
    east,north=sky[0].spherical_offsets_to(sky[1:])
    return np.stack([east.arcsec,north.arcsec])

def field(log):
    # Use only already observed and previously accepted visits, verify the
    # central 33 pixels against the sealed target stamp after taking the cut.
    d='WFI09'
    data=old.cached(d)
    index={r['visit']:j for j,r in enumerate(data_rows(d)) if r['used']=='1'}
    images=[];receipt=[]
    for folder in ['lmc-sample','lmc-holdout']:
        for row in json.loads((Path('/data')/folder/'manifest.json').read_text()):
            v=row['visit']
            if v not in index or row['detector']!=d: continue
            j=index[v]
            path=Path('/data')/row['path']
            if not path.is_file():continue
            with asdf.open(path,lazy_load=True,memmap=True) as item:
                a=item['roman']
                m=a['meta']
                assert str(m['observation']['visit_id'])==v and m['instrument']['detector']==d
                assert m['instrument']['optical_element']=='F146'
                x,y=data['origin'][j].astype(int)+16
                p=np.array(m['wcs'].invert(*TARGET,with_bounding_box=False))-[x,y]
                assert np.max(abs(p-data['xy'][j]+16))<1.e-4
                chip=[np.array(a[k][y-80:y+81,x-80:x+81]) for k in ['data','err','dq']]
                for arr,k in zip(chip,['data','err','dq']):
                    assert np.allclose(arr[64:97,64:97],data[k][j],equal_nan=True,rtol=1.e-6,atol=1.e-7),(v,k)
                images.append(chip+[p,local_axes(m['wcs'])])
                receipt.append(dict(visit=v,product=path.name,header_sha_from_manifest=row['sha256'],
                     subx=p[0],suby=p[1],science_slice_sha256=__import__('hashlib').sha256(chip[0].tobytes()).hexdigest()))
            print(v,len(images))
    table('field_images',receipt)
    assert len(set(x['visit'] for x in receipt))==len(images)>=6
    save_npz(O/'field09.npz',**dict(zip(('data','err','dq','sub','axes'),map(np.stack,zip(*images)))))
    rec={x['visit']:x for x in records('m_products')}
    geom=[]
    for r in data_rows('WFI08'):
        if r['used']!='1':continue
        a=rec[r['visit']]
        fp=old.P/a['path']
        assert sha(fp)==a['sha256']
        with asdf.open(fp,lazy_load=True) as h:
            geom.append(local_axes(h['wcs']))
    save_npz(O/'axes08.npz',axes=geom)
    log('field','succeeded',n08=len(geom),n09=len(images))

def center(img,init=None):
    """Same Gaussian-core and background estimator as the 33 pixel DIA regression."""
    yy,xx=np.indices(img.shape)
    px,py=(np.array(img.shape[::-1])-1)/2 if init is None else init
    x,y=xx-px,yy-py
    m=(np.hypot(x,y)<3.2)&np.isfinite(img)
    if m.sum()<17:raise ValueError('Unusable core')
    vals=img[m]
    def residual(b):
        amp,sky,dx,dy,ax,ay=b
        return vals-amp*np.exp(-.5*(((x[m]-dx)/ax)**2+((y[m]-dy)/ay)**2))-sky
    b=least_squares(residual,[vals.max(),np.median(vals),0,0,.8,.8],
             bounds=([0,-np.inf,-1.8,-1.8,.35,.35],[np.inf,np.inf,1.8,1.8,2,2])).x
    return b[2:4]+[px,py]

def inputs(d):
    a=old.cached(d)
    ok=accepted(d)
    xy=a['xy'][ok]; sub=xy-np.rint(xy)
    dif=old.cached('difference_'+d)
    t=old.relative(d)[ok]
    phase=wave(t,periods[0])@dif['phase']
    orth=wave(t,periods[0])@[-dif['phase'][1],dif['phase'][0]]
    X=np.c_[np.ones(len(t)),nuisance(16+sub),dif['kernel'],phase,orth]
    # The linear phase estimator weights the response of a variable source
    # differently from the unweighted median. This first-moment correction
    # uses only the WCS and the locked design, never the target static center.
    weight=np.linalg.pinv(X)[-2]*phase
    assert abs(weight.sum()-1)<1.e-6
    return sub,weight@sub,dif

def refs(a,e,q,sub):
    from real_photometry import sources
    good=valid(a,e,q)
    n,h,w=a.shape
    mid=np.array([w//2,h//2])
    stack=np.nanmedian(np.where(good,a,np.nan),axis=0)
    _,bg,sig=sigma_clipped_stats(stack,mask=~np.isfinite(stack))
    mask=~np.isfinite(stack)
    cat,xy=sources(np.where(mask,0,stack-bg),mask,sig)
    fl=np.array(cat['flux'])
    tree=cKDTree(xy)
    pos=[];stats=[]
    for k in np.argsort(-fl):
        x,y=np.rint(xy[k]).astype(int)
        distance=np.linalg.norm(xy[k]-mid)
        if not 16<distance<56: continue
        near=[i for i in tree.query_ball_point(xy[k],5.5) if i!=k]
        if len(near) and fl[near].sum()>.08*fl[k]:continue
        if fl[k]<60*sig:continue
        use=good[:,y-2:y+3,x-2:x+3].all((1,2))
        if use.sum()<max(.55*n,6):continue
        cut=np.where(good[:,y-4:y+5,x-4:x+5],a[:,y-4:y+5,x-4:x+5],np.nan)
        # Estimate the mean coordinate of an isolated star relative to the
        # predicted WCS tangent point. Also retain the static stack estimate.
        points=[]
        for j in np.flatnonzero(use):
            try: pt=center(cut[j])-4
            except ValueError:continue
            if np.linalg.norm(pt)>1.3:continue
            points.append(pt+np.array([x,y])-mid-sub[j])
        if len(points)<max(.50*n,6):continue
        med=np.median(points,axis=0)
        scatter=np.median(np.linalg.norm(points-med,axis=1))
        if scatter>.16:continue
        pos.append(med)
        stats.append((len(points),scatter,np.mean(points,axis=0),center(stack,[x,y])-mid))
    return np.array(pos),stats

def affine(u,v):
    mat=np.c_[np.ones(len(u)),u]
    coeff,_,rank,_=np.linalg.lstsq(mat,v,rcond=None)
    assert rank==3 and np.linalg.cond(mat)<350
    return coeff

def astrometry(log):
    info=previous('dia')
    results={}; locations=[]; field=[]; guesses=[]; medians=[]
    for d in BANDS:
        sub,eff,di=inputs(d)
        if d=='WFI08':
            a=old.cached(d); ok=accepted(d)
            arrays=[a[k][ok] for k in ['data','err','dq']]
            ax=pack(O/'axes08.npz')['axes']
            subsel=sub
        else:
            a=pack(O/'field09.npz')
            arrays=[a[k] for k in ['data','err','dq']]
            subsel=a['sub']
            ax=a['axes']
        axes=np.median(ax,axis=0)
        guesses.append(axes)
        r,s=refs(*arrays,subsel)
        print(d,'references',len(r),'axes',axes)
        field.append((r,s))
        v=np.array(info[d]['variable_xy'])
        var=v-eff
        locations.append(var)
        medians.append(np.median(sub,axis=0))
        refxy=np.array(info[d]['ref_xy'])
        delta=v-refxy
        assert np.linalg.norm(center(di['maps'][0,0])-16-v)<1.e-5
        jk=np.array([center(m[0])-16 for m in di['maps'][1:]])
        cov=np.cov(jk.T,bias=True)*(len(jk)-1)
        def pa(x):
            e,n=axes@x
            return float(np.degrees(np.arctan2(e,n))%360)
        res=dict(dxdy_px=delta.tolist(),se_xy=np.sqrt(np.diag(cov)).tolist(),covariance=cov.tolist(),
          dia_xy=v.tolist(),eff_sub=eff.tolist(),median_sub=medians[-1].tolist(),field_median_sub=np.median(subsel,axis=0).tolist(),
          native_angle_deg=float(np.degrees(np.arctan2(delta[1],delta[0]))%360),sky_pa_deg=pa(delta),
          mas=float(1000*np.linalg.norm(axes@delta)),neighbors=[])
        draws=np.random.default_rng(180283).multivariate_normal(delta,cov,20000)
        angles=np.degrees(np.arctan2(*(axes@draws.T)))
        res['pa_delta_16_84_deg']=np.percentile((angles-pa(delta)+180)%360-180,[16,84]).tolist()
        for u in np.array(previous(d+'_geometry')['offsets'])[1:]:
            unit=u/np.linalg.norm(u)
            res['neighbors'].append(dict(xy=u.tolist(),distance_px=float(np.linalg.norm(u)),sky_pa_deg=pa(u),
                angle_deg=abs((pa(delta)-pa(u)+180)%360-180),toward_px=float(delta@unit),
                se_toward_px=float(np.sqrt(unit@cov@unit)),perp_px=float(delta@np.array([-unit[1],unit[0]]))))
        print('vector',d,res)
        results[d]=res
        put('vectors',results)
    r08,s08=field[0];r09,s09=field[1]
    approx=np.linalg.solve(guesses[1],guesses[0])
    dis,j=cKDTree(r09).query(r08@approx.T)
    inv=cKDTree(r08@approx.T).query(r09)[1]
    idx=np.flatnonzero((dis<.7)&(inv[j]==np.arange(len(r08))))
    if len(idx)<5: raise ValueError(f'Only {len(idx)} isolated matches')
    u,v=r08[idx],r09[j[idx]]
    X=affine(u,v)
    observed=np.r_[1.,locations[0]]@X-locations[1]
    n=len(idx); ixs=np.arange(n)
    loo=np.array([affine(u[ixs!=k],v[ixs!=k]) for k in ixs])
    hold=v-np.einsum('ij,ijk->ik',np.c_[np.ones(n),u],loo)
    rows1=[dict(x08=x[0],y08=x[1],x09=y[0],y09=y[1],visits08=s08[i][0],visits09=s09[j[i]][0],
          mad08=s08[i][1],mad09=s09[j[i]][1],dx_holdout=z[0],dy_holdout=z[1])
        for i,x,y,z in zip(idx,u,v,hold)]
    table('reference_stars',rows1)
    def compare(h,g,anchors=locations):
        return float(np.linalg.norm(np.r_[1.,anchors[0]]@affine(h,g)-anchors[1]))
    us,vs=[np.array([ss[k][2] for k in ii]) for ss,ii in [(s08,idx),(s09,j[idx])]]
    um,vm=[np.array([ss[k][3] for k in ii]) for ss,ii in [(s08,idx),(s09,j[idx])]]
    raw=[np.array(info[d]['variable_xy']) for d in BANDS]
    raw[1]=raw[1]-medians[1]+np.median(subsel,axis=0)
    alt=[np.array(info[d]['variable_xy'])-m for d,m in zip(BANDS,medians)]
    dr=np.r_[1.,locations[0]]@loo-locations[1]
    cov=X[1:].T@np.array(results['WFI08']['covariance'])@X[1:]+np.array(results['WFI09']['covariance'])+np.cov(dr.T,bias=True)*(n-1)
    radius=np.linalg.norm(observed)
    summary=dict(n=n,coeff=X.tolist(),variable_delta09_px=observed.tolist(),distance_px=float(radius),
        se_xy=np.sqrt(np.diag(cov)).tolist(),se_radial=float(np.sqrt(observed@cov@observed)/radius),
        reference_l1out_rms_px=float(np.sqrt(np.mean(np.sum(hold**2,axis=1)))),
        omit_one_reference_range_px=np.percentile(np.linalg.norm(dr,axis=1),[0,100]).tolist(),
        mean_reference_px=compare(us,vs),stack_estimate_px=compare(um,vm,raw),median_phase_px=compare(u,v,alt),
        pass_point=bool(radius<.10),static_relative_px=compare(u,v,[np.array(info[d]['ref_xy'])-m for d,m in zip(BANDS,medians)]))
    print('registration',summary)
    put('registration',summary)
    log('registration','succeeded',**summary)


def deletion(log):
    d='WFI08'
    raw=old.cached(d)
    keep=accepted(d)
    times=old.relative(d)[keep]
    sub,eff,di=inputs(d)
    visit=np.array([v['visit'] for v in data_rows(d) if v['used']=='1'])
    primary=np.array([float(v['primary']) for v in data_rows(d) if v['used']=='1'])
    a,e,q=[raw[k][keep,48:81,48:81] for k in ('data','err','dq')]
    good=valid(a,e,q)
    image=a.astype(float)-np.nanmedian(np.where(good,a,np.nan),axis=(1,2))[:,None,None]
    gy,gx=np.mgrid[-16:17,-16:17]
    radius=np.hypot(gx,gy)
    wave0=wave(times,periods[0])
    mat=np.c_[np.ones(len(sub)),nuisance(sub+16)]
    def estimate(index):
        im=image[index]; g=good[index]
        ref=np.nanmedian(np.where(g,im,np.nan),axis=0)
        sm=gaussian_filter(np.nan_to_num(ref),.6)
        k=np.stack([np.ones_like(sm),sm,*np.gradient(sm),gaussian_filter(sm,1)-sm],axis=-1)
        W=1/np.sqrt(np.maximum(abs(sm),np.median(abs(sm))))
        mask=g&np.isfinite(ref)&(radius>4.5)&(radius<15.5)
        # Normal equations of the five kernel columns, checked on the full run.
        mm=mask.reshape(len(im),-1)
        basis=k.reshape(-1,5)
        w2=W.ravel()**2
        xx=(mm@((basis[:,:,None]*basis[:,None,:]).reshape(-1,25)*w2[:,None])).reshape(len(im),5,5)
        xy=np.where(mask,im-ref,0).reshape(len(im),-1)@(basis*w2[:,None])
        coeff=np.linalg.solve(xx,xy[...,None])[...,0]
        z=np.c_[mat[index],coeff,wave0[index]]
        b=np.linalg.lstsq(z,primary[index],rcond=None)[0][-2:]
        phase=b/np.linalg.norm(b)
        core=radius<3.2
        z0=np.linalg.pinv(z)[-2:]
        diff=np.full_like(ref,np.nan)
        diff[core]=phase@z0@(im[:,core]-ref[core])
        for y,x in np.argwhere(core&(~g).any(0)):
            m=g[:,y,x]
            diff[y,x]=phase@np.linalg.lstsq(z[m],im[m,y,x]-ref[y,x],rcond=None)[0][-2:]
        c1=center(ref)-16
        c2=center(diff)-16
        return c2-c1,c1,c2
    n=len(times)
    allidx=np.arange(n)
    b,_,_=estimate(allidx)
    assert np.linalg.norm(b-previous('dia')[d]['delta_xy'])<1.e-5
    estimates=[]
    def run(tag,excluded):
        idx=np.setdiff1d(allidx,excluded)
        v,static,dynamic=estimate(idx)
        estimates.append(dict(test=tag,removed=len(excluded),excluded='|'.join(visit[excluded]),dx=v[0],dy=v[1],
            radial_px=np.linalg.norm(v),change_px=np.linalg.norm(v-b),static_x=static[0],static_y=static[1],
            variable_x=dynamic[0],variable_y=dynamic[1]))
    for j in allidx:run('single',[j])
    for j in np.array_split(allidx,10):run('time',j)
    rng=np.random.default_rng(180283)
    for i in range(150):run('random',rng.choice(n,13,replace=False))
    for k,v in [('subx',sub[:,0]),('suby',sub[:,1]),('roll',[float(r['pa_ap_deg']) for r in rows(R/'clock.csv') if r['detector']==d and r['used']=='1'])]:
        run(k+'_bottom',np.argsort(v)[:13])
        run(k+'_top',np.argsort(v)[-13:])
    for k,score in [('jitter',[float(r['jitter_major']) for r in rows(R/'clock.csv') if r['detector']==d and r['used']=='1']),
                    ('bad',np.sum((q!=0)&(radius<=6),axis=(1,2))),
                    ('jump',np.sum(((q&4)!=0)&(radius<=6),axis=(1,2)))]:
        j=np.flatnonzero(np.array(score)>0)
        if len(j):run(k,j[np.argsort(np.array(score)[j])[-13:]])
    # Check whether a single physical target pixel or dither location dominates.
    pos=np.rint(raw['xy'][keep]+raw['origin'][keep]).astype(int)
    for loc in np.unique(pos,axis=0):
        j=np.flatnonzero((pos==loc).all(1))
        if len(j)>=3 and n-len(j)>=60:run('detector_'+str(loc[0])+'_'+str(loc[1]),j)
    table('deletions',estimates)
    result={}
    for tag in ['single','time','random','stress']:
        rr=[r for r in estimates if (r['test']==tag if tag!='stress' else r['test'] not in ('single','time','random'))]
        v=np.array([[r['dx'],r['dy']] for r in rr])
        rad=np.linalg.norm(v,axis=1)
        high=max(rr,key=lambda r:r['change_px'])
        result[tag]=dict(n=len(rr),under015=int((rad<.15).sum()),radial_min_med_max=np.percentile(rad,[0,50,100]).tolist(),
           max_change=float(high['change_px']),worst=high['excluded'] if tag=='single' else high['test'])
        if tag=='time':result[tag]['jackknife_se']=jack(v).tolist()
    print(result)
    put('deletion',result)
    log('frame_influence','succeeded',n=len(estimates))


# Reference positions in a common tangent plane in nominal 110 mas pixels.
tangent=np.array([np.cos(np.deg2rad(TARGET[1])),1])*3600/.11
def rigid(v):
    x,y,theta=v
    return np.array([x,y]),np.array([[np.cos(theta),-np.sin(theta)],[np.sin(theta),np.cos(theta)]])
def qprepare(log):
    entries=records('q_products')+records('q_retries')
    assert len(entries)==len(set(r['visit'] for r in entries))==19
    world=np.array(previous('q_positions'))
    assert len(world)==17
    initial=(world-TARGET)*tangent
    anchors=[]; frames=[]
    for row in entries:
        (a,e,q),p=cutout(row)
        fr,xy,ids=old.stars(a,e,q)
        candidates=np.array([center(a[round(y)-4:round(y)+5,round(x)-4:round(x)+5])+
                     [round(x)-4,round(y)-4] for x,y in xy[ids]])
        with asdf.open(old.P/row['path']) as h:
            wcs=h['wcs']
            refstd=(np.array(wcs(*(candidates+row['bounds']).T)).T-TARGET)*tangent
            pos=np.array(wcs.invert(*world.T,with_bounding_box=False)).T-row['bounds']
            axes=local_axes(wcs)/.11
        # Merge reference stars in sky coordinates for disjoint PSF splits.
        groups=[]
        for c in refstd:
            if len(anchors) and np.min(np.linalg.norm(anchors-c,axis=1))<.85:
                j=int(np.argmin(np.linalg.norm(anchors-c,axis=1)))
            else:
                j=len(anchors);anchors.append(c)
            groups.append(j)
        # Instrumental rate to microJy.
        scale=row['conversion_megajanskys']*row['pixelarea_steradians']*1e12
        frames.append(dict(a=a.astype(float),e=e.astype(float),q=q,base=pos,axis=axes,ref=candidates,
                           group=np.array(groups),nominal=refstd,scale=scale))
    refs=np.array(anchors)
    for step in range(4):
        cloud=[[] for _ in refs]
        for r in frames:
            v=r['nominal']
            def err(co):
                s,m=rigid(co)
                return (v@m.T+s-refs[r['group']]).ravel()
            # Use only the external references to determine a global rigid shift.
            fit=least_squares(err,np.zeros(3),loss='soft_l1',f_scale=.05,bounds=([-.6,-.6,-.005],[.6,.6,.005]))
            shift,rot=rigid(fit.x)
            aligned=v@rot.T+shift
            for pt,j in zip(aligned,r['group']):cloud[j].append(pt)
            r.update(shift=shift,rot=rot,ref_rms=np.sqrt(np.mean(err(fit.x)**2)))
        refs=np.array([np.median(g,axis=0) for g in cloud])
    # High-S/N, significance-weighted reference. The sampling on this
    # auxiliary grid fixes positions only. Rates always use original pixels.
    yy,xx=np.mgrid[-20:20.1:.25,-20:20.1:.25]
    uv=np.stack([xx,yy],axis=-1)
    stamp=[]; weights=[]
    for r in frames:
        a,e,q=r['a'],r['e'],r['q']
        good=valid(a,e,q)
        xy=((uv-r['shift'])@r['rot'])@np.linalg.inv(r['axis']).T+r['base'][0]
        coords=xy.transpose(2,0,1)[::-1]
        mask=map_coordinates(good.astype(float),coords,order=1)
        bg=np.median(a[good])
        im=map_coordinates(np.where(good,a-bg,0.),coords,order=1)
        unc=map_coordinates(np.where(good,e,0.),coords,order=1)
        ok=(mask>.98)&(unc>0)
        stamp.append(im*r['scale'])
        weights.append(np.where(ok,1/np.maximum(unc*r['scale'],1.e-9)**2,0))
    stack=np.sum(np.array(stamp)*weights,axis=0)/np.maximum(np.sum(weights,axis=0),1.e-12)
    # Only refine a component if there is a local peak in its own small cell.
    # Do not shift unresolved blends onto a brighter star or release 17 free positions.
    fixed=initial.copy()
    changed=[]
    localmax=(stack==maximum_filter(stack,size=5))&(np.sum(np.array(weights)>0,axis=0)>=3)
    for i,(x,y) in enumerate(initial):
        sel=localmax&(np.hypot(xx-x,yy-y)<.45)
        if not sel.any():continue
        k,l=np.argwhere(sel)[np.argmax(stack[sel])]
        if stack[k,l]<=0:continue
        patch=stack[k-1:k+2,l-1:l+2]
        if patch.shape!=(3,3):continue
        h=np.indices((3,3))[::-1].reshape(2,-1).T-1
        design=np.c_[h,h[:,0]**2,h[:,1]**2,np.ones(9)]
        b=np.linalg.lstsq(design,patch.ravel(),rcond=None)[0]
        if max(b[2:4])>=0:continue
        delta=np.clip(-b[:2]/(2*b[2:4]),-.5,.5)/4
        fixed[i]=np.array([xx[k,l],yy[k,l]])+delta
        changed.append(i)
    assert cKDTree(fixed).query(fixed,2)[0][:,1].min()>1
    summary=[]
    for row,r in zip(entries,frames):
        displacement=(fixed-r['shift'])@r['rot']-initial
        r['xy']=r['base']+displacement@np.linalg.inv(r['axis']).T
        r['cal']=row['conversion_uncertainty']/row['conversion_megajanskys']
        save_npz(O/('q'+row['visit']+'.npz'),**r)
        summary.append(dict(visit=row['visit'],filter=row['filter'],detector=row['detector'],n_ref=len(r['ref']),
          dx=r['shift'][0],dy=r['shift'][1],angle_deg=np.degrees(np.arctan2(r['rot'][1,0],r['rot'][0,0])),
          residual_axis_rms_px=r['ref_rms'],cutout_sha=row['sha256']))
    table('q_frames',summary)
    put('positions',dict(initial_deg=world.tolist(),fixed_deg=(fixed/tangent+TARGET).tolist(),
                        refined_indices=changed,n_ref=len(refs)))
    save_npz(O/'stack.npz',stack=stack)
    print('q anchors',len(refs),'updated',changed,'target change',fixed[0]-initial[0])
    log('anchor','succeeded',n=len(refs),n_fixed=len(fixed),refined=changed)


def samples(r):
    oy,ox=np.mgrid[-8:9,-8:9]
    centers=np.rint(r['ref']).astype(int)
    idx=np.flatnonzero(((centers>=8)&(centers<np.array(r['a'].shape[::-1])-8)).all(1))
    centers=centers[idx]
    sy=oy+centers[:,1,None,None];sx=ox+centers[:,0,None,None]
    im=r['a'][sy,sx];e=r['e'][sy,sx];q=r['q'][sy,sx]
    g=valid(im,e,q)
    frac=r['ref'][idx]-centers
    rad=np.hypot(ox-frac[:,0,None,None],oy-frac[:,1,None,None])
    sky=np.nanmedian(np.where(g&(rad>6)&(rad<8),im,np.nan),axis=(1,2))
    data=im-sky[:,None,None]
    norm=np.sum(np.where(g&(rad<4.5),data,0.),axis=(1,2))
    ok=(norm>0)&np.isfinite(norm)
    return [dict(v=np.where(g[j],data[j]/norm[j],0.),g=g[j],group=r['group'][idx[j]],frac=frac[j]) for j in np.flatnonzero(ok)]

def evaluate(psf,x,y):
    return np.maximum(0.,map_coordinates(psf,[32+4*y,32+4*x],order=3,prefilter=False))

def epsf(samps,smooth=.8):
    """Fourfold oversampled robust gridding of empirical effective PSF samples."""
    from scipy.stats import binned_statistic_2d
    if len(samps)<10:raise ValueError('Too few reference stars for PSF')
    oy,ox=np.mgrid[-8:9,-8:9]
    fx,fy=np.array([v['frac'] for v in samps]).T
    vals=np.stack([v['v'] for v in samps])
    mask=np.stack([v['g'] for v in samps])
    # Refine reference-star centers only. The 17 target-scene positions stay locked.
    dx=fx.copy();dy=fy.copy()
    edges=(np.arange(-32,34)-.5)/4
    gy,gx=(np.indices((65,65))-32)/4
    for it in range(4):
        x,y=ox-dx[:,None,None],oy-dy[:,None,None]
        good=mask&(np.hypot(x,y)<7.9)
        plane=binned_statistic_2d(y[good],x[good],vals[good],statistic='median',bins=[edges,edges])[0]
        weight=gaussian_filter(np.isfinite(plane).astype(float),smooth)
        im=gaussian_filter(np.nan_to_num(plane),smooth)/np.maximum(weight,.001)
        im=np.maximum(im-np.median(im[(np.hypot(gx,gy)>6.5)&(np.hypot(gx,gy)<7.5)]),0.)
        # Subtract the background of the outer annulus and truncate at 7.5 px.
        im*=np.clip(7.5-np.hypot(gx,gy),0,1)
        assert np.isfinite(im).all() and im.sum()>0
        psf=spline_filter(im*16/im.sum(),order=3)
        if it==3:break
        h=.03
        a=evaluate(psf,x,y)
        ax=(evaluate(psf,x-h,y)-evaluate(psf,x+h,y))/(2*h)
        ay=(evaluate(psf,x,y-h)-evaluate(psf,x,y+h))/(2*h)
        sel=mask&(np.hypot(x,y)<3.)
        design=np.stack([a,ax,ay,np.ones_like(a)],axis=-1)*sel[...,None]
        design=design.reshape(len(dx),-1,4)
        H=design.transpose(0,2,1)
        sol=np.linalg.solve(H@design+np.eye(4)*1.e-8,H@vals.reshape(len(dx),-1,1))[...,0]
        changes=np.clip(sol[:,1:3]/np.maximum(sol[:,:1],.25),-.12,.12)
        changes-=np.median(changes,axis=0)
        dx+=changes[:,0];dy+=changes[:,1]
    return psf

def validate_model(psf,test):
    # Compare normalized core-fit flux with aperture flux on disjoint references.
    # Fit the centroid on each witness star to avoid counting centroid mismatch twice.
    oy,ox=np.mgrid[-8:9,-8:9]
    ratios=[]
    for s in test:
        m=s['g']&(np.hypot(ox,oy)<=3.5)
        def residual(b):
            dx,dy,flux,bg=b
            return flux*evaluate(psf,ox[m]-dx,oy[m]-dy)+bg-s['v'][m]
        b=least_squares(residual,[*s['frac'],1.,0.],max_nfev=15).x
        rr=np.hypot(ox-b[0],oy-b[1])
        sel=(rr<4.5)&s['g']
        den=s['v'][sel].sum()
        if den>0 and b[2]>0:
            ratios.append(float(b[2]*evaluate(psf,ox[sel]-b[0],oy[sel]-b[1]).sum()/den-1))
    return ratios

def matrix(r,psf,pos):
    """A dither has 17 source columns and its own sky plane."""
    gy,gx=np.mgrid[-16:17,-16:17]
    x,y=gx+120,gy+120
    a,e,q=[r[k][y,x] for k in ('a','e','q')]
    g=valid(a,e,q)
    center=pos[0]
    core=np.hypot(x-center[0],y-center[1])<2.4
    if (core&g).sum()<9:return None
    xx=x[g,None]-pos[:,0];yy=y[g,None]-pos[:,1]
    values=evaluate(psf,xx,yy)
    # Each source's total is normalized on its own complete, unmasked support.
    grid=np.mgrid[-8:9,-8:9]
    fx,fy=(pos-np.rint(pos)).T
    values/=evaluate(psf,grid[1,:,:,None]-fx,grid[0,:,:,None]-fy).sum((0,1))
    # Keep missing/flagged values out of every likelihood.
    sig=e[g].astype(float)*r['scale']
    return values/sig[:,None],np.c_[np.ones(len(sig)),gx[g]/16,gy[g]/16]/sig[:,None],a[g]*r['scale']/sig,core[g]

def combine(dataset,psfs,alternative=False):
    # Project out separate dither backgrounds, then solve one 17-flux vector jointly.
    projected=[]; individual=[]
    for r,p in zip(dataset,psfs):
        dat=matrix(r,p,r['base'] if alternative else r['xy'])
        if dat is None:continue
        V,B,b,core=dat
        Q=np.linalg.qr(B,mode='reduced')[0]
        X=V-Q@(Q.T@V); y=b-Q@(Q.T@b)
        projected.append((X,y,core,r))
    if not projected:return None
    X=np.vstack([a[0] for a in projected]);y=np.concatenate([a[1] for a in projected])
    coeff,_,rank,_=np.linalg.lstsq(X,y,rcond=1.e-9)
    if rank<17:raise ValueError('Scene rank deficiency')
    cov=np.linalg.inv(X.T@X)
    leverage=X@cov[:,0]
    base=1/np.linalg.norm(X[:,0])
    extra=np.sqrt(max(0,cov[0,0]-base**2))
    residual=y-X@coeff
    # Leverage-weighted residual variance inflates formal error when the
    # pixel model is inadequate. This is separate from changing PSF family.
    lack=np.sqrt(max(0,np.sum((leverage*residual)**2)-cov[0,0]))
    for V,b,core,r in projected:
        yy=b-V@coeff
        individual.append(dict(tag=str(r['tag']),core_chi2=float(np.mean(yy[core]**2)),n_core=int(core.sum()),
            rate_individual=float(np.linalg.lstsq(V,b,rcond=None)[0][0]),info=float(np.linalg.norm(V[:,0])**2)))
    return dict(n=len(projected),flux=float(coeff[0]),photon_sky=float(base),neighbor=float(extra),
      mismatch=float(lack),reduced_chi2=float(residual@residual/(len(y)-17-3*len(projected))),
      condition=float(np.linalg.cond(X)),individual=individual,all_ujy=coeff.tolist())

def photometry(log):
    result=[];summary={}
    catalog=rows(O/'q_frames.csv')
    clean={v['visit'] for v in rows(archived(R/'colors.csv')) if int(v['core_masked'])==0}
    for band in sorted(set(v['filter'] for v in catalog)):
        members=[v for v in catalog if v['filter']==band]
        dataset=[dict(pack(O/('q'+v['visit']+'.npz')),tag=v['visit']) for v in members]
        samp=[samples(r) for r in dataset]
        # Share the empirical sampling across all dithers in the band and
        # detector. Use separate PSFs when the filter lands on another SCA.
        families={};test=[];ntrain=[]
        for key in sorted(set(r['detector'] for r in members)):
            pool=[x for s,r in zip(samp,members) if r['detector']==key for x in s]
            parts=[[s for s in pool if s['group']%2==k] for k in (0,1)]
            pa,pb=map(epsf,parts)
            test.extend(validate_model(pa,parts[1])+validate_model(pb,parts[0]))
            families[key]=[epsf(pool),pa,pb,epsf(pool,.60),epsf(pool,1.1)]
            ntrain.append(dict(detector=key,stars=len(set(s['group'] for s in pool)),samples=len(pool),part=[len(g) for g in parts]))
        models=[[families[r['detector']][k] for r in members] for k in range(5)]
        fits=[combine(dataset,p) for p in models]
        base=fits[0]
        if base is None: raise ValueError('No supporting pixels '+band)
        rates=[f['flux'] for f in fits]
        original=combine(dataset,models[0],True)
        v=base['flux']
        spread=float(np.quantile(np.abs(test),.68))
        # Restore the previous all-good core requirement while retaining the
        # same field-star PSFs. This changes the target pixels alone.
        ii=[j for j,r in enumerate(members) if r['visit'] in clean]
        strict_data=[dataset[j] for j in ii]
        strict_psfs=[[p[j] for j in ii] for p in models]
        strict=[combine(strict_data,p) for p in strict_psfs]
        clean_rates=[s['flux'] for s in strict]
        cs=strict[0]
        cf=cs['flux']
        clean_err=np.linalg.norm([cs['photon_sky'],cs['neighbor'],cs['mismatch'],
          max(abs(clean_rates[1]-clean_rates[2])/2,abs(clean_rates[3]-cf),abs(clean_rates[4]-cf),abs(cf)*spread),
          abs(combine(strict_data,strict_psfs[0],True)['flux']-cf),
          np.std([r['rate_individual'] for r in cs['individual']],ddof=1) if cs['n']>1 else 0.,
          abs(cf)*max(float(r['cal']) for r in strict_data)])
        print(band,'clean cores',cs['n'],cf,clean_err)
        psf=max(abs(rates[1]-rates[2])/2,abs(rates[3]-v),abs(rates[4]-v),abs(v)*spread)
        registration=abs(original['flux']-v)
        # Repeatability diagnostic across usable dithers. Do not assume
        # PSF, astrometry, calibration, or dither errors average down.
        indiv=base['individual']
        repeat=np.std([r['rate_individual'] for r in indiv],ddof=1) if len(indiv)>1 else 0.
        calibration=abs(v)*max(float(r['cal']) for r in dataset)
        terms=dict(ERR_sky=base['photon_sky'],neighbor_cov=base['neighbor'],local_mismatch=base['mismatch'],
            psf=psf,astrometry=registration,dither_repeat=float(repeat),calibration=calibration)
        total=float(np.linalg.norm(list(terms.values())))
        snr=v/total
        row=dict(filter=band,available=len(members),usable=base['n'],flux_ujy=v,err_ujy=total,snr=snr,
            status='measured' if snr>=3 else 'weak',ab=23.9-2.5*np.log10(v) if snr>=3 else None,
            sigma_mag=2.5/np.log(10)/snr if snr>=3 else None,n_control=len(test),model_floor=spread,
            **{k+'_ujy':v for k,v in terms.items()},
            **{k+'_mag':2.5/np.log(10)*val/v if snr>=3 else None for k,val in terms.items()})
        result.append(row)
        print(band,'usable',len(indiv),'flux',round(v,3),'snr',round(snr,2),row['sigma_mag'],'terms',np.round(list(terms.values()),3))
        summary[band]=dict(base=base,psf_variants_ujy=rates,control_residual_q16_50_84=np.percentile(test,[16,50,84]).tolist(),
            strict_core=dict(n=cs['n'],flux_ujy=cf,err_ujy=float(clean_err),variants_ujy=clean_rates),
            reference_counts=ntrain,initial_astrometry_flux=original['flux'])
        log('q_band','succeeded',band=band,n=base['n'],snr=snr)
        put('q_details',summary)
        table('q_bands',result)
    x,y=[next(r for r in result if r['filter']==f) for f in ['F106','F213']]
    if x['ab'] is not None and y['ab'] is not None:
        delta=x['ab']-y['ab']
        err=np.hypot(x['sigma_mag'],y['sigma_mag'])
        vals=dict(color_ab=float(delta),error_mag=float(err),abs_z=float(abs(delta)/err),
            flux_z=float((x['flux_ujy']-y['flux_ujy'])/np.hypot(x['err_ujy'],y['err_ujy'])),
            both_single_dither=bool(x['available']==y['available']==1))
    else:vals=dict(status='insufficient detections')
    put('q_color',vals);print('color',vals)


def posterior_cell(ds,index,white,rho):
    """Recover full noise marginals while integrating the same shared sinusoid as review."""
    sets=[];bins=[]
    for seq in ds:
        terms=np.stack([x[1][index] for x in seq])
        c0=np.array([x[0] for x in seq])
        g,j,h,u,v=terms.T
        gain=(u*u*h+v*v*g-2*j*u*v)/(g*h-j*j)
        top=c0+gain[:,None]/2/white**2
        ii,jj=np.where(top>top.max()-27)
        sets.append(np.c_[c0[ii,jj]-np.log(top.size),terms[ii]/white[jj,None]**2])
        bins.append(ii*len(white)+jj)
    left,right=sets
    mass=np.zeros((2,len(rho)))
    # Block the detector cross product to cap memory on the finer rho grid.
    hi=-np.inf
    cuts=np.zeros(2)
    flags=np.c_[(rho<1)|(rho>2),rho<.8].astype(float)
    for start in range(0,len(left),192):
        block=slice(start,start+192)
        g,j,h,u,v=[left[block,k,None]+right[:,k] for k in range(1,6)]
        g+=4.**-2
        h+=4.**-2
        det=g*h-j*j
        s=left[block,0,None]+right[:,0]+.5*((h*u*u+g*v*v-2*j*u*v)/det-np.log(det))-2*np.log(4.)
        new=max(hi,s.max())
        if new>hi:
            mass*=np.exp(hi-new)
            cuts*=np.exp(hi-new)
            hi=new
        prob=np.exp(s-hi)
        mass[0,bins[0][block]]+=prob.sum(1)
        mass[1,bins[1]]+=prob.sum(0)
        cuts+=np.sum(flags[bins[0][block]]*(prob@flags[bins[1]]),axis=0)
    total=mass[0].sum()
    assert np.isclose(total,mass[1].sum())
    return hi+np.log(total),mass/total,cuts/total

def describe_noise(prob,values):
    prob=prob/prob.sum()
    out={}
    for k,x in values.items():
        i=np.argsort(x)
        out[k]=x[i[np.searchsorted(np.cumsum(prob[i]),[.16,.50,.84])]].tolist()
    out['mode_grid_cell']={k:float(x[np.argmax(prob)]) for k,x in values.items()}
    r=values['rho_h']
    out['p_rho_1_2']=float(prob[(r>=1)&(r<=2)].sum())
    out['rho_nodes_h']=np.unique(r).tolist()
    out['rho_probability']=[float(prob[r==x].sum()) for x in np.unique(r)]
    return out

def gp_grid(nt):
    gap=old.phot('WFI09')[0].mean()-old.phot('WFI08')[0].mean()
    grid=1/periods[0]+(np.arange(-2,4)[:,None]+np.linspace(-.5,.5,81))/gap
    scale=np.geomspace(.32,6.,49)
    tau=np.geomspace(.035,3.,nt)
    ratios=np.geomspace(.03,3.,7)
    ds=[old.gp_terms(d,grid.ravel(),scale,ratios,tau,'primary') for d in BANDS]
    rho=np.repeat([x[3] for x in ds[0]],len(scale))
    white=np.tile(scale,len(ds[0]))
    sigma=white*np.repeat([x[2] for x in ds[0]],len(scale))
    fields=dict(sigma_GP_pp=sigma,rho_h=rho,sigma_white_pp=white)
    logl=np.empty(grid.size)
    marginal=np.empty((grid.size,2,len(white)))
    cuts=np.empty((grid.size,2))
    for i in range(grid.size):
        logl[i],marginal[i],cuts[i]=posterior_cell(ds,i,scale,rho)
        if i%81==80:print('rho nodes',nt,'cell',i//81-2)
    wt=np.tile(np.r_[.5,np.ones(79),.5],6)
    w=np.exp(logl+np.log(wt)-logsumexp(logl+np.log(wt)))
    def comparison(q):
        ww=w*q
        res=ww.reshape(6,81).sum(1)
        return dict(mass=float(ww.sum()),weights=(res/ww.sum()).tolist(),
                    ln_B0_over_1=float(np.log(res[2]/res[3])))
    obj=dict(all=comparison(1.),exclude_both_1_to_2h=comparison(cuts[:,0]),
             both_shorter_than_0p8h=comparison(cuts[:,1]))
    for i,d in enumerate(BANDS):
        obj[d]=dict(marginal=describe_noise(w@marginal[:,i],fields))
        for n in [0,1]:
            idx=slice((2+n)*81,(3+n)*81)
            obj[d]['cycle_'+str(n)]=describe_noise(w[idx]@marginal[idx,i],fields)
        p=obj[d]['marginal']
        print(nt,d,p['sigma_GP_pp'],p['rho_h'],p['sigma_white_pp'],p['p_rho_1_2'])
    print(nt,obj['all'],obj['exclude_both_1_to_2h'],obj['both_shorter_than_0p8h'])
    return obj

def gp(log):
    data=previous('bayes')
    data['hyperparameters']=dict(arm='primary_default',noise='Matern 3/2 + white',
        quantiles=[.16,.50,.84],cycles=list(range(-2,4)),unit='pp of median flux and hours',
        description='Marginal over common wave, frequency and other detector. Cuts restrict each detector.')
    for n in [7,19]:
        results=gp_grid(n)
        if n==7:
            original=[r['weight'] for r in data['primary_default']]
            diff=float(np.max(abs(np.array(original)-results['all']['weights'])))
            assert diff<1.e-7,diff
            results['max_abs_difference_from_review']=diff
        data['hyperparameters']['rho_nodes_'+str(n)]=results
        put('bayes',data)
        log('gp_grid','succeeded',rho_nodes=n,ln_B=results['all']['ln_B0_over_1'])


def report(log):
    pred=previous('predictions')
    for name,digest in pred['inputs'].items():
        path=old.J/'visits.csv' if name=='input_visits.csv' else R/name
        assert sha(archived(path))==digest
    assert len(pred['hypotheses'])==6
    reg=load('registration')
    assert reg['n']==len(rows(O/'reference_stars.csv'))
    assert np.isclose(np.linalg.norm(reg['variable_delta09_px']),reg['distance_px'])
    n={d:int(accepted(d).sum()) for d in BANDS}
    assert n==dict(WFI08=129,WFI09=569)
    tests=load('deletion')
    deletions=rows(O/'deletions.csv')
    assert sum(t['n'] for t in tests.values())==len(deletions)
    singles=[r['excluded'] for r in deletions if r['test']=='single']
    assert len(set(singles))==len(singles)==129
    assert sorted(singles)==sorted(v for r in deletions if r['test']=='time' for v in r['excluded'].split('|'))
    assert len(load('positions')['fixed_deg'])==17
    hist=rows(archived(R/'colors.csv'))
    current=rows(O/'q_bands.csv')
    assert len(current)==len(set(r['filter'] for r in current))==8
    assert sum(int(r['available']) for r in current)==len(hist)==19
    details=load('q_details')
    for row in current:
        b=row['filter']
        assert len(details[b]['base']['all_ujy'])==17
        terms=[float(v) for k,v in row.items() if k.endswith('_ujy') and k not in ('flux_ujy','err_ujy')]
        assert len(terms)==7 and np.isclose(np.linalg.norm(terms),float(row['err_ujy']))
        assert details[b]['strict_core']['n']==sum(1 for r in hist if r['band']==b and r['core_masked']=='0')
        assert np.isclose(float(row['flux_ujy'])/float(row['err_ujy']),float(row['snr']))
    color=load('q_color')
    orig=[r for r in hist if r['band'] in ('F106','F213')]
    assert [r['band'] for r in orig]==['F106','F213']
    old_error=np.linalg.norm([float(r['err_mag']) for r in orig])
    blue=details['F062']['strict_core']
    f062=next(float(v['snr']) for v in current if v['filter']=='F062')
    bayes=load('bayes')
    for key,val in previous('bayes').items():assert bayes[key]==val
    for k in (7,19):
        grid=bayes['hyperparameters']['rho_nodes_'+str(k)]
        for d in BANDS:
            for key in ('marginal','cycle_0','cycle_1'):
                s=grid[d][key]
                assert len(s['rho_nodes_h'])==k and np.isclose(sum(s['rho_probability']),1.)
        for condition in ('all','exclude_both_1_to_2h','both_shorter_than_0p8h'):
            assert np.isclose(sum(grid[condition]['weights']),1.)
    rules=dict(direct_DIA_lt_0p10_px=reg['distance_px']<.10,
               color_sigma_le_half_review=color.get('error_mag',np.inf)<=old_error/2,
               abs_color_over_error_gt_3=color.get('abs_z',0)>3,
               F062_snr_ge_3_both_masks=min(f062,blue['flux_ujy']/blue['err_ujy'])>=3)
    decision=dict(target=pred['target'],visits=n,checks={k:bool(v) for k,v in rules.items()},
       direct_DIA_px=reg['distance_px'],direct_DIA_radial_se_px=reg['se_radial'],
       previous_color_error_mag=float(old_error),half_error_mag=float(old_error/2),new_color=color,
       F062_snr=f062,F062_all_good_core_snr=blue['flux_ujy']/blue['err_ujy'],
       status='retain candidate' if not all(rules.values()) else 'refer for independent review',
       scope='Retrospective two-epoch diagnostics only. No automatic confirmation, publication or novelty claim.',
       future_epoch=dict(commit='941be4a',sha256=LOCK,verified_input_hashes=len(pred['inputs']),
                         hypotheses=6,applied=False))
    put('gate',decision)
    print(decision)
    draw(current,bayes['hyperparameters']['rho_nodes_19'])
    save_bytes(O/'analysis.py',Path(__file__).read_bytes())
    log('verified','succeeded',decision=decision)


def seal():
    with closing(sqlite3.connect('file:/output/progress.sqlite3?mode=ro&immutable=1',uri=True)) as db:
        assert db.execute('pragma integrity_check').fetchall()==[('ok',)]
        assert not db.execute('pragma foreign_key_check').fetchall()
        final=dict(db.execute('select job,status from runs order by id'))
        for stage in 'field astrometry deletion qprepare photometry gp report'.split():
            assert final['180283-diagnostics-'+stage]=='succeeded'
    listing=[]
    for f in sorted(O.iterdir()):
        if not f.is_file() or f.name=='SHA256SUMS' or f.name.startswith('.'):continue
        assert f.suffix in {'.npz','.csv','.py','.json','.sqlite3','.svg'}
        listing.append(sha(f)+'  '+f.name+'\n')
    save_bytes(O/'SHA256SUMS',''.join(listing).encode())
    print('sealed',len(listing))


def draw(bands,grid):
    """Diagnostic plot from stored measurements. Native axes, magnitude SE and rho mass."""
    a=['<svg xmlns="http://www.w3.org/2000/svg" viewBox="0 0 1180 438" role="img" aria-labelledby="t d">',
       '<title id="t">WFI09-180283 • Two-epoch evidence</title>',
       '<desc id="d">WFI08 offset compared with the two neighbor directions, uncertainty in each band and GP timescale probabilities.</desc>',
       '<rect width="1180" height="438" fill="#ffffff"/>',
       '<g font-family="DejaVu Sans, Arial, sans-serif" fill="#172f49">']
    navy='#172f49';teal='#00786d';rust='#ac4528';soft='#dae3ed'
    def label(x,y,s,size=13,col=navy,anchor='start',weight=400):
        a.append(f'<text x="{x}" y="{y}" text-anchor="{anchor}" font-size="{size}" font-weight="{weight}" fill="{col}">{s}</text>')
    def line(x,y,u,v,col=soft,w=1,dash='none'):
        a.append(f'<path d="M{x},{y} L{u},{v}" fill="none" stroke="{col}" stroke-width="{w}" stroke-dasharray="{dash}"/>')
    label(26,36,'WFI09-180283   /   Two-epoch diagnostics',23,weight=700)
    for x,s in zip([26,398,795],['WFI08 centroid offset','Dataset Q uncertainty','GP correlation time']):
        label(x,81,s,17,weight=700)
    label(26,105,'Variable minus static • native pixels')
    label(398,105,'Approximate standard error • AB mag')
    label(795,105,'Posterior mass per log-spaced grid point')
    for x in (375,771):line(x,62,x,410)
    v=load('vectors')['WFI08']
    X=194;Y=250;f=350
    for tick in (-.3,0,.3):
        line(X+tick*f,132,X+tick*f,368)
        line(X-120,Y-tick*f,X+120,Y-tick*f)
        label(X+tick*f,386,str(tick),12,anchor='middle')
        label(59,Y-tick*f+4,str(tick),12,anchor='end')
    label(324,Y+5,'x');label(X+8,132,'y')
    for item,tag in zip(sorted(v['neighbors'],key=lambda z:z['distance_px']),['near','far']):
        dx,dy=np.array(item['xy'])/item['distance_px']
        line(X,Y,X+97*dx,Y-97*dy,rust,2,'4 3')
        label(X+114*dx,Y-114*dy+4,tag,13,rust,'middle')
    x,y=v['dxdy_px'];sx,sy=v['se_xy']
    x=X+x*f;y=Y-y*f
    line(X,Y,x,y,teal,3)
    line(x-f*sx,y,x+f*sx,y,teal,2)
    line(x,y-f*sy,x,y+f*sy,teal,2)
    a.append(f'<circle cx="{x}" cy="{y}" r="5" fill="{teal}"/>')
    label(26,417,'Crossbars show ±1 SE. Dashes show directions.',12)
    for i,b in enumerate(bands):
        y=144+i*29
        label(398,y+4,b['filter'])
        if not b['sigma_mag']:continue
        for key,col,h in [('sigma_mag',navy,10),('psf_mag','#4ac2ac',6)]:
            line(456,y,456+float(b[key])*625,y,col,h)
        label(747,y+4,format(float(b['sigma_mag']),'.3f'),13,navy,'end')
    line(399,382,420,382,navy,9);label(428,387,'Total')
    line(498,382,519,382,'#4ac2ac',7);label(527,387,'PSF term alone')
    label(398,417,'Total uncertainty includes the PSF term.',12)
    def xval(t):return 833+302*np.log(t/.035)/np.log(3/.035)
    a.append(f'<rect x="{xval(1)}" y="159" width="{xval(2)-xval(1)}" height="187" fill="#f6e6c8"/>')
    for k in (0,.1,.2,.3,.4,.5):
        y=346-370*k
        label(824,y+4,f'{k:.0%}',12,navy,'end')
        line(833,y,1135,y)
    for tick in (.04,.1,.3,1,3): label(xval(tick),368,str(tick),12,navy,'middle')
    for i,col in enumerate([rust,teal]):
        s=grid[BANDS[i]]['marginal']
        line(810+i*128,133,830+i*128,133,col,3)
        label(838+i*128,138,BANDS[i],13,col)
        pts=' '.join(f'{xval(t)},{346-370*p}' for t,p in zip(s['rho_nodes_h'],s['rho_probability']))
        a.append(f'<polyline points="{pts}" stroke="{col}" stroke-width="2.5" fill="none"/>')
    label(984,390,'Correlation time (hours)',13,anchor='middle')
    label(795,417,'Shading marks 1–2 h. The signal is near 1.68 h.',12)
    save_bytes(O/'diagnostics.svg',('\n'.join(a)+'</g></svg>\n').encode())

