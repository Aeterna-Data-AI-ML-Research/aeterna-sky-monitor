"""Diagnostics conditional on the archived discovery clock and source ID."""
import csv
import json
import sqlite3
from contextlib import closing
from datetime import datetime,timezone
from pathlib import Path
import numpy as np
from scipy.stats import t as student
from roman_lmc_180283 import (A,S,O,M,F,SOURCE,TARGET,REF,U,P,read,pack,write_json,sha,
    save_bytes,archived,csv_output,basis,nuisance,metric,project_out,companions,dataset_clock)
from roman_lmc_class_shape import compare_shape
from roman_lmc_discovery_pixels import save_npz
from roman_lmc_detector_replay import measure_aperture

def samples():
    clock=dataset_clock(M)
    seen=set()
    for tag in ('WFI09','extra'):
        a=pack(A/f'fit-{tag}.npz')
        t=np.array([(clock[v]['epoch']-datetime.fromisoformat(REF['origin']).timestamp())/3600 for v in a['visit']])
        assert np.allclose(t,a['t'],atol=1e-7,rtol=0)
        assert len(set(a['visit']))==len(t) and not seen.intersection(a['visit'])
        seen.update(a['visit'])
        yield tag,a
    assert len(seen)==579

def design(t,period=P):
    # At 2P the original two harmonics are numbers 2 and 4.
    return np.c_[basis(t,period),basis(t,period/2)],np.c_[basis(t,2*period),basis(t,period/1.5)]

def compare(t,y,z,epoch,period=P):
    # Nuisance columns are identical in both fits. Times in hours, flux in percent.
    aa,bb=design(t,period)
    common=np.c_[np.ones(len(t)),z,aa]
    extended=np.c_[common,bb]
    def fit(x):
        coeff,_,rank,_=np.linalg.lstsq(x,y,rcond=None)
        if rank!=x.shape[1]: raise ValueError('rank-deficient design')
        residual=y-x@coeff
        return len(t)*np.log(np.mean(residual**2))+rank*np.log(len(t)),residual,coeff
    bic,res,b=fit(common)
    double,_,d=fit(extended)
    cycles=(t-epoch)/period
    ix=np.rint(cycles).astype(int)
    out=dict(n=len(y),amplitude_pct=float(np.linalg.norm(b[-4:-2])),delta_bic=float(double-bic),
             bic_p=float(bic),bic_2p=float(double),alternating_harmonic_pct=float(np.linalg.norm(d[-4:-2])))
    for width in (.08,.12,.16):
        near=abs(cycles-ix)<width
        vals=[]
        counts=[]
        for parity in (0,1):
            use=near&(ix%2==parity)
            counts.append(int(use.sum()))
            vals.append(np.array([res[ix==j][abs(cycles[ix==j]-j)<width].mean() for j in np.unique(ix[use])
                                 if (use&(ix==j)).sum()>=2]))
        even,odd=vals
        delta=dict(points_even_odd=counts,cycles_even_odd=list(map(len,vals)))
        if min(map(len,vals))>=2:
            diff=odd.mean()-even.mean()
            var=np.array([v.var(ddof=1)/len(v) for v in vals])
            df=var.sum()**2/(var**2/(np.array(list(map(len,vals)))-1)).sum()
            half=student.ppf(.975,df)*np.sqrt(var.sum())
            delta.update(delta_pp=float(diff),approx95_pp=[float(diff-half),float(diff+half)])
        out[f'window{width:.2f}']=delta
    return out

def symmetry(record):
    d=pack(S/'long-WFI09.npz')
    i,=np.flatnonzero(d['source']==SOURCE)
    assert np.allclose(d['sky'][i],TARGET,atol=1e-9,rtol=0)
    y,t=d['y'][:,i],d['t']
    previous,=[x for x in read(S/'shapes.json') if x['source']==SOURCE and x['field']=='WFI09']
    replay=compare_shape(t,y,P)
    for key in ('double_bic_gain','odd_even_delta'):
        assert abs(replay[key]-previous['combined'][key])<1e-8
    # Freeze minimum with discovery points only and keep the parity convention.
    tr=np.isfinite(y)&(np.arange(len(t))<219)
    coef=np.linalg.lstsq(np.c_[np.ones(tr.sum()),design(t[tr])[0]],y[tr],rcond=None)[0]
    grid=np.linspace(0,P,10001,endpoint=False)
    epoch=float(grid[np.argmin(design(grid)[0]@coef[1:])])
    results=dict(epoch_h=epoch,original=replay,checks={})
    combined=[]
    for tag,a in samples():
        if tag=='WFI09': assert np.array_equal(a['visit'],d['visit'])
        avail=a['core']&np.isfinite(a['ap'])&np.isfinite(a['flux'][:,0])
        combined.append(np.c_[a['t'][avail],a['ap'][avail],a['xy'][avail]])
        groups={'all':avail}
        if tag=='WFI09':
            groups.update(training=avail&(np.arange(len(avail))<219),later=avail&(np.arange(len(avail))>=219))
        for group,valid in groups.items():
            for arm,flux in [('ap',a['ap']),('joint',a['flux'][:,0]),('clean3',a['ap'])]:
                mask=valid&a['clean'] if arm=='clean3' else valid
                f=flux[mask]
                c=compare(a['t'][mask],100*(f/np.median(f)-1),nuisance(a['xy'][mask]),epoch)
                results['checks'][f'{tag}_{group}_{arm}']=c
                print(tag,group,arm,c['n'],round(c['delta_bic'],3),c['window0.12'])
    allrows=np.vstack(combined)
    t,ap,x,y=allrows.T
    results['checks']['pooled']=compare(t,100*(ap/np.median(ap)-1),nuisance(allrows[:,2:]),epoch)
    print('combined',results['checks']['pooled'])
    record('waveform','succeeded',n=len(t),period=P,epoch=epoch)
    write_json(O/'symmetry.json',results)


def masks(record):
    from roman_lmc_microstamps_science import frame_for
    from roman_lmc_pair_checks import train_psf
    from roman_visit_precision import aperture_weights,aperture_geometry
    from roman_lmc_two_leads import normalized_psf
    report={}
    for tag,a in samples():
        pixels=pack(A/(tag+'.npz'))
        assert pixels['source'][0]==SOURCE and np.array_equal(pixels['visit'],a['visit'])
        assert np.allclose(pixels['xy'][:,0],a['xy'])
        if tag=='WFI09':
            psf=train_psf(pixels,tag,record)
            scale=np.nanmedian(a['flux'][:219,:3],axis=0)
        # Stress-test isolated neighbors at a deliberately large 10% modulation.
        t,xy=a['t'],a['xy']
        wave=basis(t,P)@U
        n=len(t)
        values=np.full((n,13),np.nan)
        for j in range(n):
            frame=frame_for({k:pixels[k][j] for k in ('data','err','dq')},0)
            img,err,dq,bad,_=frame
            center=xy[j]
            region,xx,yy,dist,area=aperture_geometry(img.shape,center,2.5)
            stars=center+a['offsets'][:3]
            grid_y,grid_x=np.indices(img.shape)
            sep=np.array([np.hypot(grid_x-x,grid_y-y) for x,y in stars])
            close=np.min(sep[1:],axis=0)
            skycut=close[region]<6
            for k,rad in enumerate([2.,2.5,3.]):
                op=aperture_weights(frame,center,rad,sky_exclude=skycut)
                if op is None: continue
                weights=op[4]
                values[j,k]=np.sum(weights*img[region])
            # Fixed three right-column pixels are disjoint from both neighbors' cores.
            # More stringent alternative masks every pixel within 8 pixels of either.
            op=aperture_weights(frame,center,2.5,sky_exclude=(close[region]<8))
            if op is not None:
                far=(close[region]>=8)&(area>0)
                ann=op[5]
                design=np.stack([np.ones_like(xx),xx-center[0],yy-center[1]],axis=-1)
                ee=err[region][ann]
                beta=np.linalg.lstsq(design[ann]/ee[:,None],img[region][ann]/ee,rcond=None)[0]
                values[j,3]=np.sum(area[far]*(img[region][far]-design[far]@beta))
            if not np.isfinite(values[j,1]): continue
            templates=np.array([normalized_psf(psf,grid_x,grid_y,c) for c in stars])
            for k in (1,2):
                values[j,3+k]=int((bad&(sep[k]<=2.)).sum())
                wing=(sep[k]>2.)&(sep[k]<=4.5)&~bad
                ann=(sep[k]>5.)&(sep[k]<7.)&~bad&(sep[0]>4.)
                if wing.sum()>=24 and ann.sum()>=15:
                    values[j,5+k]=(img[wing]-np.median(img[ann])).sum()/templates[k,wing].sum()
            for k,amp in enumerate([.02,.1,.1]):
                injected=img+amp*scale[k]*wave[j]*templates[k]
                op=aperture_weights((injected,err,dq,bad,frame[4]),center,2.5,sky_exclude=skycut)
                if op is not None:
                    values[j,8+k]=np.sum(op[4]*injected[region])-values[j,1]
            values[j,11]=np.median(img[~bad])
            values[j,12]=int(bad[region][(area>0)].sum())
        # Same epoch set for changes in sky, aperture and nuisance terms.
        many=np.sum(values[:,4:6],axis=1)
        if tag=='WFI09': cut=float(np.nanmedian(many[:219]))
        good=np.isfinite(values).all(1)&(values[:,12]==0)&np.isfinite(a['ap'])
        samples_to_test={'later':good&(np.arange(n)>=219),'training':good&(np.arange(n)<219)} if tag=='WFI09' else {'extra':good}
        save_npz(O/f'stress-{tag}.npz',samples=values,good=good,visits=a['visit'],t=t,xy=xy,wave=wave,scale=scale)
        for label,m in samples_to_test.items():
            if m.sum()<50: raise ValueError((tag,label,m.sum()))
            z=nuisance(xy[m])
            vals=values[m]
            med=np.median(vals[:,1])
            resp=vals[:,1]/med-1
            score=lambda v,zz=z:metric(t[m],v,P,U,zz)
            more=vals[:,[4,5,6,7,11]]
            more=(more-more.mean(0))/np.maximum(more.std(0),1.e-8)
            stats={key:score(v/np.median(v)-1) for key,v in zip(('original_r3','r2','r25','r3','exclude8'),[a['ap'][m],*vals[:,:4].T])}
            stats['with_wings']=score(resp,np.c_[z,more])
            for k in range(3):
                stats['injected_'+str(k)]=score(vals[:,8+k]/med)
            for key,sl in [('low',many[m]<=cut),('high',many[m]>cut)]:
                stats[key]=metric(t[m][sl],resp[sl],P,U,z[sl]) if sl.sum()>=25 else dict(n=int(sl.sum()))
            stats['threshold']=cut
            report[label]=stats
            print(label,cut,{k:(x['n'],round(x.get('fixed_pct',np.nan),5)) for k,x in stats.items() if isinstance(x,dict)})
            record('mask_response','succeeded',sample=label,n=int(m.sum()),amplitude=stats['with_wings']['fixed_pct'])
    write_json(O/'masks.json',report)


def ephemeris(a,ref_time):
    # Fit once on WFI09. Bound the refinement to half a frequency-resolution element.
    from scipy.optimize import minimize_scalar
    t,f,x,y=a.T
    z=np.c_[np.ones(len(t)),nuisance(a[:,2:])]
    def one(keep):
        def fit(freq):
            X=np.c_[z[keep],design(t[keep],1/freq)[0]]
            b=np.linalg.lstsq(X,f[keep],rcond=None)[0]
            return float(np.sum((X@b-f[keep])**2)),b[-4:-2]
        radius=.5/np.ptp(t)
        res=minimize_scalar(lambda freq:fit(freq)[0],bounds=(1/P-radius,1/P+radius),method='bounded',
                            options={'xatol':1e-11})
        if not res.success: raise ValueError('frequency optimization')
        b=fit(res.x)[1]
        return res.x,b/np.linalg.norm(b)
    freq,u=one(np.ones(len(t),bool))
    diagnostic={}
    for width in (.5,1.,2.):
        blocks=np.floor((t-t.min())/width)
        omit=[one(blocks!=j) for j in np.unique(blocks)]
        periods=np.array([1/f for f,v in omit])
        # Unwrapped changes at the middle of WFI08. This is a sensitivity estimate,
        # not an absolute phase confidence interval across a multiple-cycle ambiguity.
        shifts=np.array([(f-freq)*ref_time-np.arctan2(u[0]*v[1]-u[1]*v[0],u@v)/(2*np.pi) for f,v in omit])
        diagnostic[str(width)]=dict(n=len(omit),period_omit_h=[float(periods.min()),float(periods.max())],
                                  jackknife_s=float(periods.std()*np.sqrt(len(omit)-1)*3600),
                                  extrapolated_cycles=float(shifts.std()*np.sqrt(len(omit)-1)))
    return 1/freq,u,diagnostic

def phase_free(t,y,z,period,width):
    # Block sign null for both quadratures after projecting off phase nuisance terms.
    x=np.c_[np.ones(len(t)),z]
    Q=np.linalg.qr(project_out(x,basis(t,period)))[0]
    residual=project_out(x,y)
    grp=np.floor((t-t.min())/width).astype(int)
    contributions=np.array([Q[grp==j].T@residual[grp==j] for j in np.unique(grp)])
    n=len(contributions)
    if n>16: raise ValueError(n)
    signs=1.-2*((np.arange(2**n)[:,None]>>np.arange(n))&1)
    return float(np.mean(np.linalg.norm(signs@contributions,axis=1)>=np.linalg.norm(contributions.sum(0))-1e-12))

def transfer(record):
    from roman_visit_precision import aperture_weights,aperture_geometry
    import roman_lmc_phase_lead_data as q
    q.STAMPS=Path('/lead-pixels')
    coords=[TARGET]+[x['deg'] for x in companions() if x['catalog']=='gaia_dr3']
    clock=dataset_clock(M)
    origin=datetime.fromisoformat(REF['origin']).timestamp()
    rows=[r for a in read(F/'lead_m_products.json') for r in a['results']
          if int(r['source'])==SOURCE and r['detector']=='WFI08']
    rows.sort(key=lambda r:clock[r['visit']]['epoch'])
    ids=[r['visit'] for r in rows]
    assert len(set(ids))==len(rows)==216
    t=np.array([(clock[v]['epoch']-origin)/3600 for v in ids])
    main=[]
    for tag,a in samples():
        assert not set(ids)&set(a['visit'])
        keep=a['core']&np.isfinite(a['ap'])
        main.append(np.c_[a['t'][keep],a['ap'][keep],a['xy'][keep]])
    best,u,unc=ephemeris(np.vstack(main),float(np.median(t)))
    print('WFI09 only',best,u,unc)
    report=dict(wfi09_h=best,wfi09_unit=u.tolist(),diagnostic=unc,early_middle_h=float(np.median(t)),results={})
    vals=np.full((len(t),6),np.nan)
    for j,r in enumerate(rows):
        assert r['filter']=='F146' and r['product']==f'r{ids[j]}_0001_wfi08_f146_cal.asdf'
        assert abs(datetime.fromisoformat(r['utc']).timestamp()-clock[ids[j]]['epoch'])<1
        assert np.allclose(r['scene_positions_deg'][0],TARGET,rtol=0,atol=1.e-8)
        frame,xy=q.native(dict(r,scene_positions_deg=coords))
        c=xy[0]
        region,xx,yy,_,_=aperture_geometry(frame[0].shape,c,2.5)
        vals[j,:2]=c-np.rint(c)+16
        skycut=np.min([np.hypot(xx-x,yy-y) for x,y in xy[1:]],axis=0)<6.
        vals[j,2]=measure_aperture(frame,c,3.)[0]
        for k,rad in enumerate((2.,2.5,3.)):
            op=aperture_weights(frame,c,rad,sky_exclude=skycut)
            if op is not None: vals[j,3+k]=(op[4]*frame[0][region]).sum()
        if (j+1)%72==0:
            record('early_pixels','succeeded',verified=j+1)
    save_npz(O/'WFI08.npz',visit=ids,t=t,xy=vals[:,:2],rates=vals[:,2:],sha256=[r['sha256'] for r in rows])
    for k,name in enumerate(['ordinary','r2','r25','r3']):
        rate=vals[:,k+2]
        m=np.isfinite(rate)
        if m.sum()<40:
            report['results'][name]=dict(n=int(m.sum()))
            continue
        z=nuisance(vals[m,:2])
        y=rate[m]/np.median(rate[m])-1
        info={}
        for mode,trial,unit in [('original',P,U),('refined',best,u)]:
            v=metric(t[m],y,trial,unit,z)
            v['free_block_p']={str(w):phase_free(t[m],y,z,trial,w) for w in (.5,1.)}
            info[mode]=v
            print(name,mode,v['n'],round(v['fixed_pct'],4),round(v['semi_pct'],4),round(v['lag_cycles'],4),
                  v['null']['1'],v['free_block_p'])
        report['results'][name]=info
    write_json(O/'transfer.json',report)
    record('transfer','succeeded',verified=len(t),prediction_h=best)


def early(record):
    """Predict the second half of the early epoch using its first half's phase only."""
    import roman_lmc_phase_lead_data as q
    from roman_lmc_pair_checks import maps,mapstats
    from scipy.ndimage import maximum_filter
    q.STAMPS=Path('/lead-pixels')
    coords=[TARGET]+[x['deg'] for x in companions() if x['catalog']=='gaia_dr3']
    rows={r['visit']:r for a in read(F/'lead_m_products.json') for r in a['results']
          if int(r['source'])==SOURCE and r['detector']=='WFI08'}
    with np.load(O/'WFI08.npz') as saved: a={k:saved[k] for k in saved.files}
    t,xy,ap=a['t'],a['xy'],a['rates'][:,2]
    ok=np.isfinite(ap)
    train=(np.arange(len(t))<108)&ok
    late=(np.arange(len(t))>=108)&ok
    info={}
    for name,m in [('early_train',train),('early_test',late),('all',ok)]:
        if m.sum()<35: raise ValueError('Not enough measurements')
        z=np.c_[np.ones(m.sum()),nuisance(xy[m])]
        y=ap[m]/np.median(ap[m])-1
        b=np.linalg.lstsq(project_out(z,basis(t[m],P)),project_out(z,y),rcond=None)[0]
        if name=='early_train': u=b/np.linalg.norm(b)
        info[name]=metric(t[m],y,P,u,nuisance(xy[m]))
        info[name]['raw']=metric(t[m],y,P,u)
        print(name,'fit',info[name]['fixed_pct'],'raw',info[name]['raw']['fixed_pct'],info[name]['lag_cycles'],info[name]['null'])
    # Only WFI08 first-half phase is supplied to the pixel and nearby-star checks.
    good=np.flatnonzero(ok)
    native=[]; masks=[]; cent=[]; offsets=[]
    for j in good:
        r=rows[a['visit'][j]]
        assert r['sha256']==a['sha256'][j]
        frame,stars=q.native(dict(r,scene_positions_deg=coords))
        ix,iy=np.rint(stars[0]).astype(int)
        assert np.allclose(stars[0]-[ix,iy]+16,xy[j],atol=1e-6)
        region=np.s_[iy-54:iy+55,ix-54:ix+55]
        assert frame[0][region].shape==(109,109)
        native.append(frame[0][region])
        masks.append(frame[3][region])
        offsets.append(stars[1:]-stars[0])
    native,bad=np.array(native),np.array(masks)
    med=np.nanmedian(np.where(bad,np.nan,native)[train[good]],axis=0)
    y0,x0=np.mgrid[:109,:109]
    rad=np.hypot(x0-54,y0-54)
    peaks=(maximum_filter(med,size=5)==med)&(med>np.nanmedian(med)+.25*(med[54,54]-np.nanmedian(med)))&(rad>=15)&(rad<=49)
    control=[]
    for iy,ix in np.argwhere(peaks):
        box=np.s_[:,iy-1:iy+2,ix-1:ix+2]
        m=late[good]&~bad[box].any((1,2))
        if m.sum()<35: continue
        flux=native[box][m].sum((1,2))-9*np.nanmedian(med)
        if np.median(flux)<=0: continue
        v=metric(t[good][m],flux/np.median(flux)-1,P,u,nuisance(xy[good][m]),null=False)
        control.append(dict(x=int(ix),y=int(iy),**v))
    out={}
    for name,m in [('train',train[good]),('test',late[good]),('combined',np.ones(len(good),bool))]:
        sub=np.s_[m,38:71,38:71]
        im=maps(native[sub],bad[sub],xy[good][m],t[good][m],P,u)
        info[name+'_map']=mapstats(im)
        print(name,info[name+'_map'])
        out[name]=im
    save_npz(O/'WFI08_maps.npz',**out)
    info.update(companion_offsets=np.median(offsets,axis=0).tolist(),controls=control,unit=u.tolist())
    print('controls',len(control),[round(x['fixed_pct'],3) for x in control][:18])
    write_json(O/'early.json',info)
    record('spatial_transfer','succeeded',n=len(good),witness=int(late.sum()),controls=len(control))


def throughput(record):
    """Audit the original WFI08 correction without changing the archived curve."""
    import roman_lmc_phase_lead_data as q
    q.STAMPS=Path('/lead-pixels')
    allrows=[r for a in read(F/'lead_m_products.json') for r in a['results'] if r['detector']=='WFI08']
    model=q.early_model(allrows,record)[SOURCE]
    rows={r['visit']:r for r in allrows if int(r['source'])==SOURCE}
    with archived(F/'lead_independent_lightcurves.csv').open() as stream:
        old={x['visit']:float(x['flux']) for x in csv.DictReader(stream)
             if int(x['source'])==SOURCE and x['detector']=='WFI08' and x['flux']}
    with np.load(O/'WFI08.npz') as saved: a={k:saved[k] for k in saved.files}
    pairs=[]
    for j,v in enumerate(a['visit']):
        if v not in old: continue
        f,c=q.native(rows[v])
        if len(c)!=1: raise ValueError('original scene has more than one source')
        m=q.corrected_aperture(f,c,model,refit_center=False)
        ordinary=a['rates'][j,0]
        if not np.isfinite(ordinary): raise ValueError(v)
        pairs.append(dict(visit=str(v),archived_rate=old[v],replay_rate=m['rate'],aperture=ordinary,
                        throughput=m['throughput'],restored=m['throughput']*old[v]))
    def col(k): return np.array([r[k] for r in pairs])
    def rms(k):
        r=col(k)
        return float(100*np.std(r)/np.median(r))
    result=dict(n=len(pairs),max_fractional_difference=float(np.max(abs(col('replay_rate')/col('archived_rate')-1))),
                restored_max_fractional_difference=float(np.max(abs(col('restored')/col('aperture')-1))),
                throughput_range=np.percentile(col('throughput'),[0,50,100]).tolist(),
                scatter_pct={k:rms(k) for k in ('archived_rate','replay_rate','aperture','restored','throughput')})
    print('throughput',result)
    write_json(O/'throughput.json',result)
    csv_output(O/'throughput.csv',pairs,fields=list(pairs[0]))
    record('throughput_replay','succeeded',**result)


def scan_grid(t,flux,x):
    """Free period and phase, using the duration limits of the original search."""
    f=np.arange(1/min(6.,np.ptp(t)/1.7),1/.45,1/(30*np.ptp(t)))
    res=project_out(x,flux)
    q=np.array([np.linalg.qr(project_out(x,basis(t,1/w)))[0] for w in f])
    power=np.sum((q.transpose(0,2,1)@res)**2,axis=1)
    i=int(np.argmax(power))
    p=1/f[i]
    b=np.linalg.lstsq(project_out(x,basis(t,p)),res,rcond=None)[0]
    out=dict(low_h=float(1/f[-1]),high_h=float(1/f[0]),ngrid=len(f),span_h=float(np.ptp(t)),
             period_h=float(p),amp_pct=float(np.linalg.norm(b)*100),n=len(t),null={})
    # All signs for block perturbations of the restricted-model residuals.
    # Use the maximum power over the same grid for each perturbation.
    for width in (.5,1.):
        groups=np.floor((t-t.min())/width).astype(int)
        block=np.array([q[:,groups==v,:].transpose(0,2,1)@res[groups==v] for v in np.unique(groups)])
        n=len(block)
        if n>16: raise ValueError('too many blocks')
        exceed=0
        for j in range(0,2**n,512):
            sign=1.-2*((np.arange(j,min(j+512,2**n))[:,None]>>np.arange(n))&1)
            amps=(sign@block.reshape(n,-1)).reshape(len(sign),len(f),2)
            exceed+=int(np.sum(np.max((amps**2).sum(2),axis=1)>=power[i]-1.e-12))
        out['null'][str(width)]=dict(n=n,exceed=exceed,p=exceed/2**n)
    return out,b/np.linalg.norm(b),np.c_[f,power/(res@res)]

def scan(record):
    with np.load(O/'WFI08.npz') as saved: a={k:saved[k] for k in saved.files}
    t,xy=a['t'],a['xy']
    results={}
    for k,name in enumerate(('ordinary','r2','r25','r3')):
        v=a['rates'][:,k]
        valid=np.isfinite(v)
        x=np.c_[np.ones(len(t)),nuisance(xy)]
        cases={'phase':(valid,x)}
        if name=='r25':
            cases.update(plain=(valid,x[:,:1]),train=(valid&(np.arange(len(t))<108),x))
        for style,(m,z) in cases.items():
            info,u,grid=scan_grid(t[m],v[m]/np.median(v[m])-1,z[m])
            if name=='r25' and style=='phase':
                save_npz(O/'early_grid.npz',frequency_per_hour=grid[:,0],fractional_power=grid[:,1])
            if style=='train':
                select=valid&~m
                info['witness']=metric(t[select],v[select]/np.median(v[select])-1,info['period_h'],u,z[select,1:])
            print(name,style,info)
            results[name+'_'+style]=info
    write_json(O/'scan.json',results)
    record('early_free_frequency','succeeded',best=results['r25_phase'])


def sensitivity(data,epoch):
    t,ap,x,y=data.T
    v=100*(ap/np.median(ap)-1)
    aa,bb=design(t)
    base=np.c_[np.ones(len(t)),nuisance(data[:,2:]),aa]
    q=np.linalg.qr(base)[0]
    extra=np.linalg.qr(project_out(base,bb))[0]
    res=project_out(base,v)
    rel=(t-epoch)/P
    cyc=np.rint(rel).astype(int)
    _,ix=np.unique(cyc,return_inverse=True)
    rng=np.random.default_rng(180283)
    signs=rng.choice([-1,1],size=(4096,len(set(ix))))
    # Conditional waveform sensitivity. Flip whole trough-to-trough residual
    # groups together. The shared fit lies in both designs and cancels.
    responses={}
    for width in (.06,.12):
        profile=.5*(-1.)**cyc*np.exp(-.5*((rel-cyc)/width)**2)
        rp=project_out(base,profile)
        probes=[]
        for depth in (0.,.25,.5,1.,1.5,2.):
            bics=[]
            for part in np.array_split(signs,16):
                y0=part[:,ix]*res
                y0-=y0@q@q.T
                for sign in (1.,-1.):
                    inject=y0+sign*depth*rp
                    rss=np.sum(inject**2,axis=1)
                    gain=np.sum((inject@extra)**2,axis=1)
                    bics.extend(len(t)*np.log1p(-gain/rss)+4*np.log(len(t)))
            probes.append(dict(difference_pp=depth,delta_bic_below_minus10_fraction=float(np.mean(np.array(bics)<-10))))
        responses[str(width)]=probes
    return dict(n_blocks=len(np.unique(cyc)),trials=4096,by_sigma=responses)

def report(record):
    import xml.etree.ElementTree as ET
    def saved(name): return json.loads((O/(name+'.json')).read_text())
    sym=saved('symmetry')
    info=saved('colors')
    rates=[]
    for tag,a in samples():
        select=a['core']&np.isfinite(a['ap'])
        rates.append(np.c_[a['t'][select],a['ap'][select],a['xy'][select]])
    rows=np.vstack(rates)
    rows=rows[np.argsort(rows[:,0])]
    t,ap,x,y=rows.T
    epoch=sym['epoch_h']
    delta=(t-epoch)/P
    cycle=np.rint(delta).astype(int)
    phi=delta-cycle
    y=100*(ap/np.median(ap)-1)
    z=np.c_[np.ones(len(t)),nuisance(rows[:,2:])]
    common,extended=design(t)
    b=np.linalg.lstsq(np.c_[z,common,extended],y,rcond=None)[0]
    clean=y-z@b[:z.shape[1]]
    assert len(t)==sym['checks']['pooled']['n']
    test=sensitivity(rows,epoch)
    ref=saved('transfer')['wfi09_h']
    test['refined_period_h']=ref
    test['refined_delta_bic']=compare(t,y,z[:,1:],epoch,period=ref)['delta_bic']
    print(test)
    write_json(O/'sensitivity.json',test)
    # A single table of all Q attempts, including masked measurements and upper limits.
    table=[]
    for r in sorted(info['forced'],key=lambda r:(r['filter'],r['utc'])):
        d={k:r.get(k) for k in ('filter','visit','product','utc','status','flux_microjy','error_microjy',
                                  'ab_mag','ab_mag_error','upper_3sigma_microjy','full_scene_chi2','sha256')}
        if d['status']=='measured' and d['ab_mag_error'] is None:
            d['ab_mag_error']=2.5/np.log(10)*d['error_microjy']/d['flux_microjy']
        table.append(d)
    csv_output(O/'q_photometry.csv',table,fields=list(table[0]))
    cs=[]
    for arm,v in sym['checks'].items():
        trough=v['window0.12']
        lo,hi=trough.get('approx95_pp',[None,None])
        cs.append(dict(series=arm,n=v['n'],delta_bic_2p_minus_p=v['delta_bic'],semi_pct=v['amplitude_pct'],
                       even_cycles=trough['cycles_even_odd'][0],odd_cycles=trough['cycles_even_odd'][1],
                       odd_minus_even_flux_pp=trough.get('delta_pp'),lo95_pp=lo,hi95_pp=hi))
    csv_output(O/'waveform.csv',cs,fields=list(cs[0]))
    svg=['<svg xmlns="http://www.w3.org/2000/svg" width="990" height="645" viewBox="0 0 990 645" role="img" aria-labelledby="title desc">',
         '<title id="title">WFI09-180283 alternating cycles</title><desc id="desc">Odd and even WFI09 cycles at the discovery period, and the period search on WFI08 alone.</desc>',
         '<rect width="990" height="645" fill="#0d1929"/>']
    def txt(x,y,s,size=15,color='#d6e1f0',anchor='start'):
        svg.append(f'<text x="{x}" y="{y}" font-family="system-ui,sans-serif" font-size="{size}" text-anchor="{anchor}" fill="{color}">{s}</text>')
    def line(x,y,a,b,color='#354963'):
        svg.append(f'<path d="M{x} {y} L{a} {b}" stroke="{color}"/>')
    txt(42,45,'WFI09-180283  /  Are alternating minima different?',26,'#fff')
    txt(42,78,'WFI09   ·   569 measurements   ·   P = 1.677636 h   ·   Median flux by phase bin after pixel-phase correction')
    for k in (-3,-1.5,0,1.5,3):
        line(105,216-k*34,932,216-k*34)
        txt(92,221-k*34,f'{k:g}%',13,anchor='end')
    for v in (-.5,-.25,0,.25,.5): txt(518.5+827*v,347,f'{v:g}',14,anchor='middle')
    line(518.5,102,518.5,328,'#8193ad')
    txt(518.5,374,'Cycles from the predicted minimum',15,anchor='middle')
    for parity,color,name in [(0,'#79ccff','Even'),(1,'#ffbf66','Odd')]:
        txt(728+110*parity,106,name,15,color)
        for j in range(25):
            m=(cycle%2==parity)&(np.floor((phi+.5)*25)==j)
            if m.sum()<3: continue
            x=105+827*(j+.5)/25+(-3 if parity==0 else 3)
            y=216-np.median(clean[m])*34
            if parity==0: svg.append(f'<circle cx="{x}" cy="{y}" r="4.4" fill="{color}"/>')
            else: svg.append(f'<rect x="{x-4}" y="{y-4}" width="8" height="8" fill="{color}"/>')
    with np.load(O/'early_grid.npz') as grid:
        f,h=grid['frequency_per_hour'],grid['fractional_power']
    txt(42,425,'WFI08 only   ·   Fraction of residual variance explained by each trial sinusoid',17,'#fff')
    for v in (0,.25,.5,.75,1.):
        line(105,578-v*130,932,578-v*130)
        txt(92,583-v*130,f'{v:g}',13,anchor='end')
    def xx(v):return 105+827*(v-.2)/2.1
    for v in (.25,.5,1.,1.5,2.): txt(xx(v),602,f'{v:g}',14,anchor='middle')
    for w,label in [(P,'P'),(2*P,'2P')]:
        line(xx(1/w),448,xx(1/w),578,'#ffbf66')
        txt(xx(1/w)+7,466,label,14,'#ffbf66')
    points=' '.join(f'{xx(v):.2f},{578-value*130:.2f}' for v,value in zip(f,h))
    svg.append(f'<polyline points="{points}" stroke="#79ccff" fill="none" stroke-width="2.4"/>')
    txt(518,630,'Trial frequency (cycles per hour)',15,anchor='middle')
    svg.append('</svg>')
    body='\n'.join(svg).encode()
    ET.fromstring(body)
    save_bytes(O/'waveform.svg',body)
    record('outputs','succeeded',visits=len(t),colors=len(table),replay=sha(O/'waveform.csv'))

def seal():
    with closing(sqlite3.connect('file:/output/progress.sqlite3?mode=ro&immutable=1',uri=True)) as db:
        assert db.execute('PRAGMA integrity_check').fetchall()==[('ok',)]
        assert not db.execute('PRAGMA foreign_key_check').fetchall()
        jobs=dict(db.execute('SELECT job,status FROM runs ORDER BY id'))
        for k in ('colors','symmetry','masks','transfer','early','throughput','scan','report'):
            assert jobs['180283-'+k]=='succeeded',k
    lines=[]
    for p in sorted(O.iterdir()):
        if not p.is_file() or p.name.startswith('.') or p.name=='SHA256SUMS': continue
        assert p.suffix in ('.svg','.csv','.json','.sqlite3','.npz')
        if p.suffix=='.json': json.loads(p.read_bytes())
        lines.append(sha(p)+'  '+p.name+'\n')
    save_bytes(O/'SHA256SUMS',''.join(lines).encode())
    print('sealed',len(lines))

