"""Offline audit. Trial period and reference phase are fixed by discovery data alone."""
from pathlib import Path
import csv,json,sqlite3
import numpy as np
from roman_lmc_pair_audit import O,S,leads,clock,write_json,sha,csv_output,archived,save_npz,save_bytes
from roman_lmc_class_long import test
from astropy.timeseries import LombScargle

def basis(t,p):
    a=2*np.pi*t/p
    return np.column_stack([np.cos(a),np.sin(a)])

def unit(r,d):
    t,y=d['t'],d['y'][:,r['i']]
    m=(np.arange(len(t))<219)&np.isfinite(y)
    X=np.c_[np.ones(m.sum()),basis(t[m],r['period'])]
    b=np.linalg.lstsq(X,np.clip(y[m],-6*r['noise'],6*r['noise']),rcond=None)[0][1:]
    return b/np.linalg.norm(b)

def project_out(x,y):
    return y-x@np.linalg.lstsq(x,y,rcond=None)[0]

def blocked(t,scores,width):
    _,ix=np.unique(np.floor((t-t.min())/width).astype(int),return_inverse=True)
    z=np.bincount(ix,weights=scores)
    observed=z.sum()
    if len(z)<=16:
        signs=1.-2*((np.arange(2**len(z))[:,None]>>np.arange(len(z)))&1)
        p=np.mean(signs@z>=observed-1e-12)
    else:
        rng=np.random.default_rng(1018)
        exceed=0
        for i in range(32):
            sign=rng.choice([-1.,1.],size=(2048,len(z)))
            exceed+=np.sum(sign@z>=observed-1e-12)
        p=(1+exceed)/65537
    return [int(len(z)),float(p)]

def metric(t,y,p,u,extra=None,null=True):
    ok=np.isfinite(y)
    if extra is not None: ok &= np.isfinite(extra).all(1)
    t,y=t[ok],y[ok]
    if len(t)<12: return dict(n=len(t))
    z=np.ones((len(t),1)) if extra is None else np.c_[np.ones(len(t)),extra[ok]]
    a=project_out(z,basis(t,p))
    resp=project_out(z,y)
    b=np.linalg.lstsq(a,resp,rcond=None)[0]
    pred=a@u
    scale=pred@pred
    scores=pred*resp/scale
    out=dict(n=len(t),span_h=float(np.ptp(t)),semi_pct=float(100*np.linalg.norm(b)),
             lag_cycles=float(np.arctan2(u[0]*b[1]-u[1]*b[0],u@b)/(2*np.pi)),
             fixed_pct=float(100*scores.sum()))
    if null:
        out['null']={str(w):blocked(t,scores,w) for w in (.5,1,2)}
        ix=np.floor(t-t.min())
        omit=[100*(scores[ix!=i].sum()*scale/(pred[ix!=i]@pred[ix!=i])) for i in np.unique(ix)]
        out['omit_hour_pct']=[float(min(omit)),float(max(omit))]
    return out

def timing(record):
    with archived(Path('/phase/lead_independent_lightcurves.csv')).open() as f:
        more=list(csv.DictReader(f))
    result={}
    for field,s,r,d in leads():
        i,p=r['i'],r['period']
        t,y,raw=d['t'],d['y'][:,i],d['raw'][:,i]
        train=np.arange(len(t))<219
        replay=test(t,y,d['noise'][i],train,1018+s)
        for key in ('period','amp','amp2','phase_delta'):
            assert abs(r[key]-replay[key])<1e-7,(key,r[key],replay[key])
        u=unit(r,d)
        out=dict(ra=r['ra'],dec=r['dec'],period=p,double=2*p,reference=u.tolist(),
                 origin=clock[d['visit'][0]]['start_utc'],replay=replay,
                 train=metric(t[train],y[train],p,u,null=False),
                 late=metric(t[~train],y[~train],p,u),
                 raw_late=metric(t[~train],raw[~train],p,u),
                 late_drift=metric(t[~train],y[~train],p,u,t[~train,None]))
        ctrl=[]
        for j in range(d['y'].shape[1]):
            if j==i: continue
            v=d['y'][~train,j]
            if np.isfinite(v).sum()<.7*out['late']['n'] or not np.isfinite(d['noise'][j]): continue
            m=metric(t[~train],v,p,u,null=False)
            ctrl.append(m['fixed_pct']/d['noise'][j])
        out['controls']=dict(n=len(ctrl),as_large=int(np.sum(np.array(ctrl)>=out['late']['fixed_pct']/r['noise'])))
        if field=='WFI09':
            for det in ('WFI08','WFI09'):
                rr=[x for x in more if int(x['source'])==s and x['detector']==det and x['flux']]
                rr.sort(key=lambda x:clock[x['visit']]['epoch'])
                assert len({x['visit'] for x in rr})==len(rr) and not set(d['visit'])&{x['visit'] for x in rr}
                if det=='WFI09':
                    with np.load(O/'extra.npz') as a: assert {x['visit'] for x in rr} <= set(a['visit'])
                tt=np.array([(clock[x['visit']]['epoch']-clock[d['visit'][0]]['epoch'])/3600 for x in rr])
                yy=np.array([float(x['flux']) for x in rr])
                out['other_'+det]=metric(tt,yy/np.median(yy)-1,p,u)
        print(field,json.dumps(out))
        record('time_replay','succeeded',field=field,period=p,n=out['late']['n'])
        result[field]=out
    write_json(O/'time.json',result)

def catalog_pixels(field,r,d):
    import asdf
    from roman_lmc_studentized_holdout import HEADERS
    cones=json.loads((O/f'cones-{field}.json').read_text())['queries']
    coords=[[r['ra'],r['dec']]]
    names=['target']
    for x in cones['gaia_dr3']['matches']:
        if .25<x['separation_arcsec']<1.8:
            names.append('Gaia-'+x['source_id'])
            coords.append(x['roman_epoch_radec_deg'])
    for x in cones['eros2']['matches']:
        if x['separation_arcsec']<1.8:
            names.append('EROS-'+x['columns']['EROS-ID'])
            coords.append([float(x['columns'][k]) for k in ('_RAJ2000','_DEJ2000')])
    base=HEADERS if field=='WFI09' else Path('/vet/detectors/WFI05/headers')
    v=d['visit'][0]
    row=next(csv.DictReader((O/f'{field}_receipts.csv').open()))
    path=base/f'{v}.asdf'
    assert sha(path)==row['header_sha256'] and v==row['visit']
    with asdf.open(path,lazy_load=True) as h:
        xy=np.asarray(h['roman']['meta']['wcs'].invert(*np.asarray(coords).T,with_bounding_box=False)).T
    return dict(zip(names,(xy-xy[0]).tolist()))

def loadpack(field):
    with np.load(O/(field+'.npz')) as a: return {k:a[k] for k in a.files}

def train_psf(pack,field,record):
    from roman_dense_photometry import psf_samples,median_epsf
    from roman_lmc_microstamps_science import frame_for
    samples=[]; stars=set()
    for i in range(1,len(pack['source'])):
        for j in range(0,219,3):
            c=pack['xy'][j,i]
            if not np.isfinite(c).all(): continue
            frame=frame_for({k:pack[k][j] for k in ('data','err','dq')},i)
            a=psf_samples(frame,c)
            if a is not None:
                samples.append(a)
                stars.add(int(pack['source'][i]))
    print(field,'ePSF',len(stars),len(samples))
    return median_epsf(samples,stars,record,field)


def scene_offsets(field,r,d,pack):
    # A static scene from discovery-only medians plus forced Gaia/EROS positions
    # and the Roman qualification list. No neighbors chosen from the variability map.
    import asdf
    from scipy.ndimage import maximum_filter
    offsets=catalog_pixels(field,r,d)
    if field=='WFI05':
        path=Path('/vet/detectors/WFI05/cohort_freeze.json')
        lock=json.loads(archived(path,Path('/vet/SHA256SUMS')).read_text())
        stars=next(x for x in lock['targets'] if x['source']==r['source'])
        with asdf.open(path.parent/'headers'/(d['visit'][0]+'.asdf'),lazy_load=True) as h:
            xy=np.asarray(h['roman']['meta']['wcs'].invert(*np.array(stars['sky_deg']).T,with_bounding_box=False)).T
        for j,q in enumerate(xy[1:]-xy[0]): offsets['Roman-'+str(j+1)]=q.tolist()
    im=np.nanmedian(np.where(pack['dq'][:219,0]==0,pack['data'][:219,0],np.nan),axis=0)
    med=np.nanmedian(im)
    peaks=(im==maximum_filter(im,3))&(im>med+.02*(im[16,16]-med))
    for i,j in np.argwhere(peaks):
        dr=np.array([j-16,i-16])
        if 2.5<=np.linalg.norm(dr)<=13.5 and np.linalg.norm(dr-np.array(list(offsets.values())),axis=1).min()>1.6:
            offsets[f'peak_{j}_{i}']=dr.tolist()
    return offsets

def nuisance(xy):
    x,y=(xy-16).T
    return np.c_[x,y,x*x,y*y,x*y,x**3,x*x*y,x*y*y,y**3]

def maps(data,mask,xy,t,p,u):
    # Regress each native pixel on the fixed wave, conditional on subpixel sampling.
    # Keep incomplete pixels missing. The estimator never shifts/interpolates images.
    q=basis(t,p)@u
    z=np.c_[np.ones(len(t)),nuisance(xy)]
    out=np.full((3,33,33),np.nan)
    for i,j in np.ndindex(33,33):
        good=~mask[:,i,j]
        if good.sum()<max(35,len(t)*.6): continue
        a=np.c_[z,q]
        vals=data[:,i,j]
        for rep in range(2):
            b=np.linalg.lstsq(a[good],vals[good],rcond=None)[0]
            resid=vals-a@b
            if rep==0:
                mad=1.4826*np.median(abs(resid[good]-np.median(resid[good])))
                good &= abs(resid)<=max(5*mad,1e-6)
        if good.sum()<30: continue
        v=project_out(z[good],q[good])
        err=np.linalg.norm(resid[good])/np.sqrt(good.sum()-a.shape[1])/np.linalg.norm(v)
        out[:,i,j]=b[-1],err,np.median(vals[good])
    return out

def mapstats(a):
    v,e,scene=a
    y,x=np.indices(v.shape)
    center=np.hypot(x-16,y-16)<=2.5
    sn=v/e
    peak=np.unravel_index(np.nanargmax(sn),sn.shape)
    w=np.maximum(np.where(center,np.nan_to_num(v),0),0)
    ref=np.maximum(np.where(center,np.nan_to_num(scene),0),0)
    return dict(peak_xy=[int(peak[1]),int(peak[0])],center_snr=float(sn[16,16]),max_snr=float(sn[peak]),
                positive_centroid_relative_px=[float(((w/w.sum()-ref/ref.sum())*i).sum()) for i in (x,y)],
                cosine=float((w*ref).sum()/(np.linalg.norm(w)*np.linalg.norm(ref))))

def fit_pixels(im,err,mask,center,offsets,model):
    # Simultaneous PSF amplitudes + local tilted background. Include source
    # position derivatives to absorb first-order alignment errors.
    y,x=np.mgrid[:33,:33]
    dist=np.hypot(x-center[0],y-center[1])
    use=(dist<15.6)&~mask
    x,y=x[use],y[use]
    if len(x)<300: return None
    weight=1/err[use].astype(float)
    sky=[np.ones_like(x),(x-16)/16,(y-16)/16]
    n=len(offsets)
    ps=[]; grad=[]
    for i,c in enumerate(center+offsets):
        def profile(loc):
            return np.maximum(model.evaluate(x,y,1.,*loc),0.)
        h=profile(c)
        ps.append(h)
        if i==0 or np.linalg.norm(c-center)<13:
            grad.extend([(profile(c+z)-profile(c-z))/.16 for z in np.eye(2)*.08])
    a=np.array(ps+sky+grad).T
    aw=a*weight[:,None]
    b,_,rank,_=np.linalg.lstsq(aw,im[use]*weight,rcond=1e-8)
    if rank!=len(b) or b[0]<=0: return None
    errfit=np.sqrt(np.linalg.inv(aw.T@aw)[0,0])
    footprint=dist[use]<=3.
    leak=(np.asarray(ps)[1:,footprint].sum(1)*b[1:n])/ps[0][footprint].sum()
    return b[:n],leak,errfit,b[n+3:n+5]/b[0]

def spatial(record):
    from roman_lmc_discovery_pixels import pixel
    from roman_lmc_microstamps_science import frame_for
    from roman_lmc_detector_replay import measure_aperture
    out={}
    for field,s,r,d in leads():
        a=loadpack(field)
        assert np.array_equal(a['visit'],d['visit'])
        model=train_psf(a,field,record)
        scene=scene_offsets(field,r,d,a)
        print(field,scene)
        delta=np.array(list(scene.values()))
        p,u=r['period'],unit(r,d)
        for name in ([field,'extra'] if field=='WFI09' else [field]):
            if name=='extra': a=loadpack(name)
            assert int(a['source'][0])==s
            t=np.array([(clock[v]['epoch']-clock[d['visit'][0]]['epoch'])/3600 for v in a['visit']])
            n=len(t)
            val,err,dq,xy,origin=[a[k][:,0] for k in ('data','err','dq','xy','origin')]
            assert np.max(abs(xy-16))<.55
            y,x=np.indices((33,33))
            dist=np.hypot(x-xy[:,0,None,None],y-xy[:,1,None,None])
            bad=(dq!=0)|~np.isfinite(val)|~np.isfinite(err)|(err<=0)
            edge=np.minimum(xy+origin,4087-(xy+origin))
            core=~np.any(bad&(dist<=1.75),axis=(1,2))
            clean=~np.any(bad&(dist<=3.),axis=(1,2))
            audit=dict(n=n,min_edge_px=float(np.min(edge)),clean_core=int(core.sum()),clean3=int(clean.sum()),
                       core_dq={str(int(k)):int(np.sum((dq==k)&(dist<=1.75))) for k in np.unique(dq[dist<=1.75])},
                       saturated_frames=int(np.any((dq&int(pixel.SATURATED))!=0,axis=(1,2)).sum()),
                       persistence_frames=int(np.any((dq&int(pixel.PERSISTENCE))!=0,axis=(1,2)).sum()))
            print(name,audit)
            flux=np.full((n,len(delta)),np.nan)
            wings=np.full((n,len(delta)-1),np.nan)
            formal=np.full(n,np.nan)
            shifts=np.full((n,2),np.nan)
            ap=np.full(n,np.nan)
            for j in np.flatnonzero(core):
                frame=frame_for({k:a[k][j] for k in ('data','err','dq')},0)
                ap[j]=measure_aperture(frame,xy[j],3.)[0]
                res=fit_pixels(val[j],err[j],bad[j],xy[j],delta,model)
                if res is not None: flux[j],wings[j],formal[j],shifts[j]=res
            good=core&np.isfinite(flux[:,0])
            if good.sum()<100: raise RuntimeError('Insufficient valid fits '+name)
            save_npz(O/f'fit-{name}.npz',flux=flux,formal=formal,shift=shifts,leak=wings,ap=ap,
                     core=core,clean=clean,visit=a['visit'],t=t,xy=xy,scene=list(scene.keys()),offsets=delta)
            tests={'all':good} if name=='extra' else {'first':good&(np.arange(n)<219),'second':good&(np.arange(n)>=219)}
            checks={}
            for split,m in tests.items():
                base=np.median(flux[m,0])
                z=nuisance(xy[m])
                def score(v,adjust=True):
                    return metric(t[m],v,p,u,z if adjust else None,null=False)
                norm=flux[m,0]/base-1
                apt=ap[m]/np.nanmedian(ap[m])-1
                difference=maps(val[m],bad[m],xy[m],t[m],p,u)
                save_npz(O/f'difference-{name}-{split}.npz',amplitude=difference[0],se=difference[1],median=difference[2])
                neighbors={}
                for i,label in enumerate(list(scene)[1:],1):
                    neighbors[label]=dict(offset_px=scene[label],ratio=float(np.median(flux[m,i])/base),
                        signed_pct_target=score(flux[m,i]/base)['fixed_pct'],
                        wing_pct_target=score(wings[m,i-1]/base)['fixed_pct'])
                info=dict(ap=score(apt,False),ap_phase=score(apt),psf=score(norm,False),psf_phase=score(norm),
                          clean3=score(np.where(clean[m],apt,np.nan)),map=mapstats(difference),
                          wings=score(wings[m].sum(1)/base),neighbors=neighbors,
                          dx=score(shifts[m,0]/100)['fixed_pct'],dy=score(shifts[m,1]/100)['fixed_pct'])
                checks[split]=info
                print(name,split,{k:round(v['fixed_pct'],5) for k,v in info.items() if isinstance(v,dict) and 'fixed_pct' in v},info['map'])
            out[name]=dict(quality=audit,checks=checks)
            record('spatial','succeeded',field=name,quality=audit,fits=int(good.sum()))
            write_json(O/'spatial.json',out)


def joint_fit(t,y,z,p,u,alt=None):
    # Contrast of the fixed wave with the competing frequencies, on identical visits.
    def fit(design):
        b=np.linalg.lstsq(design,y,rcond=None)[0]
        v=y-design@b
        return len(y)*np.log(v@v/len(y))+design.shape[1]*np.log(len(y)),b
    z=np.c_[np.ones(len(t)),z]
    a=basis(t,p)
    full=np.c_[z,a]
    bic,b=fit(full)
    out={'n':len(t),'amp_pct':float(np.linalg.norm(b[-2:])*100),
         'delta_bic_add_2P':float(fit(np.c_[full,basis(t,2*p)])[0]-bic)}
    if alt is not None:
        e=basis(t,alt)
        be,bb=fit(np.c_[full,e])
        out.update(eros_h=alt,conditional_eros_pct=float(100*np.linalg.norm(bb[-2:])),
                   conditional_p_pct=float(100*np.linalg.norm(bb[-4:-2])),
                   bic_eros_minus_p=float(fit(np.c_[z,e])[0]-bic),
                   delta_bic_add_eros=float(be-bic),
                   delta_bic_add_twice_eros=float(fit(np.c_[full,basis(t,2*alt)])[0]-bic))
        full=np.c_[full,e]
    # Leave-one-contiguous-hour out, refitting all nuisance coefficients.
    design=np.c_[z,a@u]
    if alt is not None: design=np.c_[design,e]
    j=z.shape[1]
    out['fixed_joint_pct']=float(100*fit(design)[1][j])
    blocks=np.floor(t-t.min())
    samples=np.array([100*np.linalg.lstsq(design[blocks!=k],y[blocks!=k],rcond=None)[0][j] for k in np.unique(blocks)])
    out['omit_minmax']=[float(samples.min()),float(samples.max())]
    return out

def assess(record):
    from astropy.coordinates import SkyCoord
    from catalog_match import parse_catalog
    from roman_lmc_stellar_search import parameters
    control=json.loads((O/'cones-control.json').read_text())['queries']
    assert any(x['object_id']=='OGLE-LMC-RRLYR-12442' for x in control['ogle_ocvs']['matches'])
    assert any(x['vari_summary_id']=='4658273288212142592' for x in control['gaia_dr3']['matches'])
    assert any(abs(float(x['Period'])-.49256)<.001 for x in control['vsx']['matches'])
    eros=json.loads((O/'eros_full.json').read_text())
    tabs=[]
    results={}
    for f,s,r,d in leads():
        p,u=r['period'],unit(r,d)
        star=SkyCoord(r['ra'],r['dec'],unit='deg')
        cones=json.loads((O/f'cones-{f}.json').read_text())
        assert cones['row']['source']==s and cones['row']['ra_deg']==r['ra'] and cones['row']['dec_deg']==r['dec']
        qs=cones['queries']
        for k,v in qs.items():
            if v['status']!='queried': raise ValueError((k,v))
            a=[x for x in v['matches'] if x.get('separation_arcsec',0)<=2.0001]
            tabs.append(dict(field=f,query=k,n_2arcsec=len(a),n_context=len(v['matches']),radius_arcsec=2 if k=='vsx' else 10))
            if k not in ('gaia_dr3','vista_vmc','eros2') and v['matches']: raise ValueError((k,v))
        gaia=qs['gaia_dr3']
        assert not any(x['vari_summary_id'] or x['phot_variable_flag']=='VARIABLE' for x in gaia['matches'])
        assert all(x['status']=='queried' and not x['rows'] for x in gaia['metadata'].values())
        alt=None
        if qs['eros2']['matches']:
            hit,=qs['eros2']['matches']
            row=hit['columns']
            nearest=eros[f][0]
            assert (row['EROS-ID']==nearest['row']['EROS-ID'] and abs(hit['separation_arcsec']-nearest['separation'])<.001
                    and float(row['Per'])*24==nearest['period_h'])
            alt=nearest['period_h']
        else: assert eros[f][0]['separation']>10
        ogle={}
        for path in sorted(Path('/data/ogle-lmc').glob('*-ident.dat')):
            if path.name.startswith('.'): continue
            k=path.name.split('-')[0]
            names,sky=parse_catalog(path.read_bytes())
            dist=star.separation(sky).arcsec
            i=np.argmin(dist)
            ogle[k]=dict(sha256=sha(path),rows=len(names),nearest=names[i],offset=float(dist[i]))
            if k in ('dsct','ecl'):
                cat=Path('/evidence/catalogs/dsct_dsct.dat') if k=='dsct' else Path('/stellar/ogle_lmc_ecl.dat')
                if k=='ecl': assert sha(cat)==json.loads((cat.parent/'catalog_receipt.json').read_text())['sha256']
                data=parameters(cat,k)
                ogle[k].update(nearest_primary_period_h=data.get(names[i]),period_table=sha(cat))
            if dist.min()<=2: raise ValueError(ogle[k])
        assert len(ogle)==7
        summary=dict(ogle=ogle,p_h=p,double_h=2*p,eros_h=alt,
            cat_2arcsec=[dict(name=x['columns']['EROS-ID'],sep=x['separation_arcsec'],h=float(x['columns']['Per'])*24,
                relative_offsets=[float(x['columns']['Per'])*24/q-1 for q in [p,2*p]]) for x in qs['eros2']['matches'] if x['separation_arcsec']<=2],
            tests={})
        print(f,{k:(v['nearest'],round(v['offset'],3)) for k,v in ogle.items()},summary['cat_2arcsec'])
        for name in ([f,'extra'] if f=='WFI09' else [f]):
            a=loadpack('fit-'+name)
            t=a['t']
            good=a['core']&np.isfinite(a['ap'])&np.isfinite(a['flux']).all(axis=1)
            # Sensitivity to nearby light, centroid motion, sky and pixel phase.
            # Use ratios of the 2 brightest fitted neighbors and the closest catalog position.
            vals=a['flux'][:,1:]
            others=np.argsort(-np.nanmedian(vals,axis=0))[:2].tolist()
            if alt: others.append(list(a['scene']).index('EROS-'+eros[f][0]['row']['EROS-ID'])-1)
            for subset,mask in [('full',good),('late',good&(np.arange(len(t))>=219)),('strict',good&a['clean'])]:
                if mask.sum()<60: continue
                ap=a['ap'][mask]
                flux=a['flux'][mask,0]
                b=vals[mask][:,sorted(set(others))]
                tm=t[mask]
                z=nuisance(a['xy'][mask])
                zplus=np.c_[z,a['shift'][mask],(b-np.mean(b,axis=0))/np.std(b,axis=0)]
                detail={}
                for key,x,q in [('aperture',ap,z),('joint',flux,z),('conditioned',ap,zplus)]:
                    detail[key]=joint_fit(tm,x/np.median(x)-1,q,p,u,alt)
                if alt:
                    tag=list(a['scene']).index('EROS-'+eros[f][0]['row']['EROS-ID'])
                    off=a['flux'][mask,tag]/np.median(flux)
                    detail['forced_eros_on_target_scale']=joint_fit(tm,off,z,p,u,alt)
                summary['tests'][name+'_'+subset]=detail
                print(name,subset,[(k,round(x['fixed_joint_pct'],4),tuple(round(a,4) for a in x['omit_minmax'])) for k,x in detail.items()])
                if subset=='full':print(detail['aperture'])
        results[f]=summary
        record('checked','succeeded',field=f,target=s,variable_hits=len(summary['cat_2arcsec']),summaries=len(summary['tests']))
    csv_output(O/'catalog_tally.csv',tabs,fields=list(tabs[0]))
    write_json(O/'assess.json',results)


def alias_test(a,p,alt):
    # Check daily aliases of EROS fundamental and a possible double wave.
    f=24/alt
    choices={'P':p,'2P':2*p,'EROS':alt,'2EROS':2*alt}
    for i in (-1,1):
        choices[f'eros{i:+d}']=24/(f+i)
        choices[f'2eros{i:+d}']=48/(f+i)
    results={}
    for sample in ['core','clean']:
        ok=a[sample]&np.isfinite(a['ap'])
        t=a['t'][ok]
        x=np.c_[np.ones(len(t)),nuisance(a['xy'][ok])]
        y=a['ap'][ok]/np.median(a['ap'][ok])-1
        z={}
        for key,w in choices.items():
            design=np.c_[x,basis(t,w)]
            rss=np.sum(project_out(design,y)**2)
            z[key]=dict(period_h=w,rss=float(rss))
            z[key]['delta_bic']=float(len(y)*np.log(rss/z['P']['rss']))
        results[sample]=z
    return results

def diagnostics(record):
    from xml.etree import ElementTree
    from roman_lmc_microstamps_science import frame_for
    from roman_lmc_detector_replay import measure_aperture
    summary={}
    svg=['<svg xmlns="http://www.w3.org/2000/svg" viewBox="0 0 1070 880" width="1070" height="880" role="img" aria-labelledby="title desc">',
         '<title id="title">Roman LMC fixed-phase checks</title><desc id="desc">Folded aperture data and pixel-level wave fits for two Roman sources. The additional WFI09 series has no visits in common with its discovery set.</desc>',
         '<rect width="1070" height="880" fill="#0e1828"/>']
    def text(x,y,v,size=14,color='#c5d2e4',align='start'):
        svg.append(f'<text x="{x}" y="{y}" fill="{color}" font-family="system-ui,sans-serif" font-size="{size}" text-anchor="{align}">{v}</text>')
    text(34,45,'Where does the repeating signal come from?',29,'#ffffff')
    text(34,75,'Roman F146  /  Phase zero follows the first-half fit. Each row uses different exposures within that detector.',16)
    text(34,118,'Source and sample',16)
    text(325,118,'Aperture flux relative to median (%)',16)
    text(770,118,'Native-pixel wave fit',16)
    rows=[('WFI09','second','WFI09-180283','Later half',4.5),('extra','all','WFI09-180283','Extra visits',4.5),
          ('WFI05','second','WFI05-83636','Later half',1.6)]
    time=json.loads((O/'time.json').read_text())
    for k,(key,split,title,subtitle,ylim) in enumerate(rows):
        a=loadpack('fit-'+key)
        original='WFI09' if key=='extra' else key
        r=time[original]; p=r['period']; u=np.array(r['reference'])
        if key=='WFI05':
            alt=json.loads((O/'eros_full.json').read_text())[key][0]['period_h']
            summary['daily']=alias_test(a,p,alt)
            print('alias',summary['daily'])
        use=a['core']&np.isfinite(a['ap'])
        if split=='second': use[:219]=False
        t=a['t'][use]
        yy=a['ap'][use]
        yy=100*(yy/np.median(yy)-1)
        phase=(t/p-np.arctan2(u[1],u[0])/(2*np.pi))%1
        # Force local offsets and measure the other stars on their own fixed apertures.
        pack=loadpack(key)
        diag={}
        for idx,offset in enumerate(a['offsets']):
            label=str(a['scene'][idx])
            if not (label.startswith(('Gaia','EROS')) and np.max(abs(offset))<12): continue
            rates=[]
            for j in np.flatnonzero(use):
                frame=frame_for({name:pack[name][j] for name in ('data','dq','err')},0)
                c=a['xy'][j]+offset
                rad=np.hypot(*[i-v for i,v in zip(np.indices((33,33))[::-1],c)])
                core=rad<=2
                if frame[3][core].any(): rates.append(np.nan); continue
                bg=np.nanmedian(np.where((rad>=3.5)&(rad<=5.5)&~frame[3],frame[0],np.nan))
                rates.append(np.sum(frame[0][core]-bg))
            rates=np.array(rates)
            diag[label]=metric(t,rates/np.median(a['ap'][use]),p,u,nuisance(a['xy'][use]),null=False)
        summary[key]=diag
        top=154+209*k
        text(34,top+40,title,21,'#ffffff')
        text(34,top+72,f'{subtitle}  ·  {len(t)} visits',16)
        text(34,top+98,f'P = {p:.5f} h',16)
        text(34,top+128,f'{np.sum(abs(yy)>ylim)} points outside plot',13)
        for frac,label in [(0,ylim),(.5,0),(1,-ylim)]:
            y=top+frac*144
            svg.append(f'<path d="M325 {y}h384" stroke="#425575"/>')
            text(308,y+5,label,13,align='end')
        for frac in (0,.25,.5,.75,1): text(325+384*frac,top+167,frac,13,align='middle')
        for ph,v in zip(phase,yy):
            if abs(v)<=ylim: svg.append(f'<circle cx="{325+384*ph:.2f}" cy="{top+72-72*v/ylim:.2f}" r="2.1" fill="#88c9ff" opacity=".5"/>')
        for i in range(12):
            m=np.floor(phase*12)==i
            if m.sum()>=3:
                svg.append(f'<circle cx="{325+32*i+16}" cy="{top+72-72*np.median(yy[m])/ylim:.2f}" r="4" fill="#ffd376"/>')
        im=loadpack(f'difference-{key}-{split}')
        sn=im['amplitude']/im['se']
        i,j=np.unravel_index(np.nanargmax(sn),sn.shape)
        for y in range(33):
            for x in range(33):
                v=sn[y,x]
                rgb=np.array([25,40,61])
                if np.isfinite(v):
                    rgb=np.rint(rgb+min(abs(v)/6,1)*(np.array([255,196,86] if v>0 else [85,163,236])-rgb)).astype(int)
                else: rgb[:]=5
                svg.append(f'<rect x="{770+5*x}" y="{top+5*(32-y)}" width="5" height="5" fill="rgb({rgb[0]},{rgb[1]},{rgb[2]})"/>')
        svg.append(f'<circle cx="852.5" cy="{top+82.5}" r="13" fill="none" stroke="#fff"/>')
        text(951,top+62,'Peak offset',14)
        text(951,top+87,f'({j-16}, {i-16}) px',15,'#fff')
    text(325,769,'Phase (cycles)',14)
    text(34,806,'Blue dots show individual visits. Gold dots show phase-bin medians. The white circle marks the target.',15)
    text(34,833,'Maps show signed amplitude / nominal error on 33 × 33 pixels. Blue is negative, gold is positive, black is missing.',15)
    text(34,857,'Color saturates at ±6. The maps check location. Their pixel scores are not discovery probabilities.',15)
    svg.append('</svg>')
    payload='\n'.join(svg).encode()
    ElementTree.fromstring(payload)
    save_bytes(O/'pair.svg',payload)
    write_json(O/'diagnostics.json',summary)
    record('diagnostics','succeeded',plots=len(rows),sha=sha(O/'pair.svg'))

def seal():
    from contextlib import closing
    with closing(sqlite3.connect('file:/output/progress.sqlite3?mode=ro&immutable=1',uri=True)) as db:
        assert db.execute('pragma integrity_check').fetchall()==[('ok',)]
        assert not db.execute('pragma foreign_key_check').fetchall()
        states=dict(db.execute('select job,status from runs order by id'))
        for job in ('extract','timing','catalogs','crosscheck','spatial','assess','diagnostics'):
            assert states['pair-'+job]=='succeeded',job
        print(db.execute('select status,count(*) from runs group by status').fetchall())
    lines=[]
    for path in sorted(O.rglob('*')):
        if not path.is_file() or path.is_symlink() or path.name=='SHA256SUMS': continue
        key=path.relative_to(O)
        if any(i.startswith('.') for i in key.parts): continue
        if path.suffix not in ('.csv','.npz','.json','.sqlite3','.svg'): raise ValueError(key)
        if path.suffix=='.json': json.loads(path.read_text())
        lines.append(sha(path)+'  '+key.as_posix()+'\n')
    save_bytes(O/'SHA256SUMS',''.join(lines).encode())
    print('sealed',len(lines))

