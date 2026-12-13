"""Offline two-epoch coherence, alias and systematic-error audit for 180283."""
from pathlib import Path
from datetime import datetime
from contextlib import closing
import csv
import json
import sqlite3
import sys

import numpy as np
from scipy.optimize import minimize_scalar, minimize
from scipy.signal import find_peaks
from scipy.linalg import block_diag
from roman_lmc_180283 import (A,F,M,O,P,REF,S,SOURCE,TARGET,archived,pack,read,sha,
    progress_run,resource_log,write_json,save_bytes,csv_output,nuisance,companions,dataset_clock)
from roman_lmc_discovery_pixels import save_npz

R=Path('/prior')
FMIN,FMAX=1/6,1/.45
BANDS=('WFI08','WFI09')

def local(name):
    return json.loads((O/(name+'.json')).read_text())

def csv_table(name,rows):
    csv_output(O/(name+'.csv'),rows,fields=list(rows[0]))

def mask_early(a,record):
    import roman_lmc_phase_lead_data as q
    from roman_visit_precision import aperture_geometry,aperture_weights
    q.STAMPS=Path('/lead-pixels')
    records={r['visit']:r for x in read(F/'lead_m_products.json') for r in x['results']
             if r['source']==SOURCE and r['detector']=='WFI08'}
    coords=[TARGET]+[x['deg'] for x in companions() if x['catalog']=='gaia_dr3']
    alt=np.full(len(a['t']),np.nan)
    for j in np.flatnonzero(np.isfinite(a['rates'][:,2])):
        r=records[a['visit'][j]]
        assert r['sha256']==a['sha256'][j]
        frame,pos=q.native(dict(r,scene_positions_deg=coords))
        img,err=frame[:2]
        c=pos[0]
        region,xx,yy,_,area=aperture_geometry(img.shape,c,2.5)
        distance=np.min([np.hypot(xx-x,yy-y) for x,y in pos[1:]],axis=0)
        op=aperture_weights(frame,c,2.5,sky_exclude=distance<6)
        assert op is not None and np.isclose((op[4]*img[region]).sum(),a['rates'][j,2],rtol=1e-6)
        op=aperture_weights(frame,c,2.5,sky_exclude=distance<8)
        if op is None: continue
        ann=op[5]
        keep=(distance>=8)&(area>0)
        plane=np.stack([np.ones_like(xx),xx-c[0],yy-c[1]],axis=-1)
        ee=err[region][ann]
        b=np.linalg.lstsq(plane[ann]/ee[:,None],img[region][ann]/ee,rcond=None)[0]
        alt[j]=np.sum(area[keep]*(img[region][keep]-plane[keep]@b))
    record('early_mask','succeeded',n=int(np.isfinite(alt).sum()))
    return alt

def prepare(record):
    schedule=dataset_clock(M)
    epochs=[]
    prior=pack(R/'WFI08.npz')
    alt=mask_early(prior,record)
    epochs.append(('WFI08','early',prior,prior['rates'][:,2],prior['rates'][:,2],alt))
    for name in ('WFI09','extra'):
        a=pack(A/f'fit-{name}.npz')
        b=pack(R/f'stress-{name}.npz')
        assert np.array_equal(a['visit'],b['visits']) and np.allclose(a['xy'],b['xy'])
        assert np.allclose(a['t'],b['t'])
        fit=np.where(a['core'],a['ap'],np.nan)
        mask=np.where(b['good'],b['samples'][:,3],np.nan)
        epochs.append(('WFI09',name,a,fit,b['samples'][:,1],mask))
    seen=set()
    rows=[]
    counts={}
    origin=datetime.fromisoformat(REF['origin']).timestamp()
    for field,cohort,a,primary,small,masked in epochs:
        m=np.isfinite(primary)&np.isfinite(masked)&np.isfinite(small)
        if cohort=='WFI09':
            b=pack(S/'long-WFI09.npz')
            col,=np.flatnonzero(b['source']==SOURCE)
            assert np.array_equal(a['visit'],b['visit'])
            assert np.array_equal(np.isfinite(primary),np.isfinite(b['y'][:,col]))
        counts[cohort]=[len(primary),int(np.isfinite(primary).sum()),int(m.sum())]
        for j,v in enumerate(a['visit']):
            assert v not in seen and v in schedule
            seen.add(v)
            expected=(schedule[v]['epoch']-origin)/3600
            assert abs(expected-a['t'][j])<1e-6
            part=cohort if cohort!='WFI09' else ('first' if j<219 else 'second')
            rows.append(dict(visit=str(v),detector=field,cohort=part,utc=schedule[v]['start_utc'],
                             time_hr=float(a['t'][j]),x=float(a['xy'][j,0]),y=float(a['xy'][j,1]),
                             used=int(np.isfinite(primary[j])),matched=int(m[j]),
                             primary=float(primary[j]) if np.isfinite(primary[j]) else None,
                             r25=float(small[j]) if m[j] else None,exclude8=float(masked[j]) if m[j] else None))
    assert seen==set(schedule) and len(seen)==795
    rows.sort(key=lambda x:x['time_hr'])
    csv_table('visits',rows)
    info=dict(counts=counts,scheduled=len(rows),used=sum(r['used'] for r in rows),clock=REF['origin'])
    print(info)
    write_json(O/'provenance.json',info)
    record('inventory','succeeded',**info,ledger_sha=sha(O/'visits.csv'))

def main():
    stage=sys.argv[1]
    with progress_run(O/'progress.sqlite3','180283-joint-'+stage) as record:
        record('inputs','started',code=sha(Path(__file__)),archives={str(x):sha(x/'SHA256SUMS') for x in (A,R,S,F)},
               clock=sha(M/'visits_M.csv'))
        with resource_log(O/(stage+'_resources.csv'),working_set_guard=True) as resources:
            globals()[stage](record)
        record('resources','succeeded',**resources)
    if stage=='report': seal()


def get(field,arm='primary',plain=False):
    with (O/'visits.csv').open() as f:
        rows=[r for r in csv.DictReader(f) if r['detector']==field and int(r['used' if arm=='primary' else 'matched'])]
    t,x,y,v=np.array([[float(r[k]) for k in ('time_hr','x','y','primary' if arm=='paired' else arm)] for r in rows]).T
    z=np.ones((len(t),1))
    if not plain: z=np.c_[z,nuisance(np.c_[x,y])]
    return t,100*(v/np.median(v)-1),z

def wave(t,f):
    return np.c_[np.cos(2*np.pi*t*f),np.sin(2*np.pi*t*f)]

def basisfit(t,y,z,f,harmonics=1):
    X=np.column_stack([z]+[wave(t,f*i) for i in range(1,harmonics+1)])
    b=np.linalg.lstsq(X,y,rcond=None)[0]
    res=y-X@b
    return res@res,b[z.shape[1]:],res

def refine(fn,center,half):
    fit=minimize_scalar(fn,bounds=(center-half,center+half),method='bounded',options={'xatol':1e-11})
    if not fit.success: raise ValueError('frequency fit')
    return float(fit.x)

def search(t,y,z,grid,wt=None):
    # Weighted generalized Lomb-Scargle with separate nuisance parameters per epoch.
    if wt is None: wt=np.ones(len(t))
    q=np.linalg.qr(z*wt[:,None],mode='reduced')[0]
    res=wt*y-q@(q.T@(wt*y))
    power=[]
    for h in range(0,len(grid),640):
        theta=2*np.pi*t[:,None]*grid[None,h:h+640]
        c,s=wt[:,None]*np.cos(theta),wt[:,None]*np.sin(theta)
        c-=q@(q.T@c)
        s-=q@(q.T@s)
        cc,ss,cs=(np.sum(v,axis=0) for v in (c*c,s*s,c*s))
        a,b=res@c,res@s
        power.extend((ss*a*a+cc*b*b-2*cs*a*b)/(cc*ss-cs*cs))
    return np.array(power)

def guess(t,y,z):
    step=1/(np.ptp(t)*50)
    grid=np.arange(FMIN,FMAX,step)
    chi=search(t,y,z,grid)
    return refine(lambda f:basisfit(t,y,z,f)[0],grid[np.argmax(chi)],step)

def uncertainty(arr,f,width,harmonics=1,lock=False):
    # Leave one wall-clock block out at a time. Refine in the same epoch's main lobe.
    t,y,z=arr
    bins=np.floor((t-t.min())/width)
    fits=[]
    for k in np.unique(bins):
        m=bins!=k
        if m.sum()<=z.shape[1]+6: continue
        sub=t[m],y[m],z[m]
        g=f if lock else refine(lambda v:basisfit(*sub,v,harmonics)[0],f,min(.5/np.ptp(t),.4*f))
        _,beta,_=basisfit(*sub,g,harmonics)
        fits.append([1/g,np.linalg.norm(beta[:2])])
    errs=np.std(fits,axis=0)*np.sqrt(len(fits)-1)
    return dict(n=len(fits),period_se_h=float(errs[0]),semi_se_pp=float(errs[1]),
                range_h=np.ptp(np.asarray(fits)[:,0]).item())

def epochs(record):
    data={}
    for field in BANDS:
        data[field]={}
        for arm in ('primary','paired','r25','exclude8','plain'):
            arr=get(field,'primary' if arm=='plain' else arm,arm=='plain')
            t,y,z=arr
            f=guess(*arr)
            sse,beta,r=basisfit(*arr,f)
            errs={str(w):uncertainty(arr,f,w) for w in (.5,1,2)}
            amp=float(np.linalg.norm(beta))
            noise=np.sqrt(sse/(len(t)-z.shape[1]-3))
            row=dict(n=len(y),period_h=1/f,semi_pct=amp,noise_pct=float(noise),
                     semi_snr=amp/errs['1']['semi_se_pp'],single_point_ratio=float(amp/noise),blocks=errs,
                     mean_t=float(np.mean(t)),span_h=float(np.ptp(t)))
            if arm=='primary':
                prior=read(R/'scan.json')['r25_phase']['period_h'] if field=='WFI08' else P
                nh=1 if field=='WFI08' else 2
                prior_amp=float(np.linalg.norm(basisfit(*arr,1/prior,nh)[1][:2]))
                row['previous']=dict(period_h=prior,semi_pct=prior_amp,
                       conditional=uncertainty(arr,1/prior,1.,nh,True))
                if field=='WFI09':
                    expected=read(R/'symmetry.json')['checks']['pooled']['amplitude_pct']
                else: expected=read(R/'scan.json')['r25_phase']['amp_pct']
                if not np.isclose(expected,prior_amp,atol=1e-6): raise ValueError((expected,prior_amp))
                print('archived',field,row['previous'])
            data[field][arm]=row
            print(field,arm,len(y),[round(v,6) for v in (1/f,errs['1']['period_se_h'],amp,errs['1']['semi_se_pp'],
                  row['semi_snr'],noise,errs['0.5']['period_se_h'],errs['2']['period_se_h'])])
            record('period','succeeded',field=field,arm=arm,n=len(y),period=1/f)
    write_json(O/'epochs.json',data)


def combined(arm):
    ep=local('epochs')
    pieces=[get(field,'primary' if arm=='plain' else arm,arm=='plain') for field in BANDS]
    t,y=[np.concatenate([p[i] for p in pieces]) for i in (0,1)]
    z=block_diag(*(p[2] for p in pieces))
    w=np.concatenate([np.full(len(p[0]),1/ep[f][arm]['noise_pct']) for f,p in zip(BANDS,pieces)])
    return t,y,z,w,pieces

def profile(t,y,z,w,frequencies):
    X=np.column_stack([z]+[wave(t,f) for f in frequencies])
    b=np.linalg.lstsq(w[:,None]*X,w*y,rcond=None)[0]
    r=w*(y-X@b)
    return float(r@r),b,r

def window(t,w,offset):
    return float(abs(np.average(np.exp(2j*np.pi*t*offset),weights=w*w)))

def peaks(t,y,z,w):
    span=np.ptp(t)
    step=1/(40*span)
    grid=np.arange(FMIN,FMAX,step)
    p=search(t,y,z,grid,w)
    ids=find_peaks(p)[0]
    selected=ids[np.argsort(-p[ids])[:40]]
    tab=[]
    for j in selected:
        f=refine(lambda v:profile(t,y,z,w,[v])[0],grid[j],step)
        chi,b,res=profile(t,y,z,w,[f])
        tab.append(dict(freq_per_h=f,period_h=1/f,amplitude_pct=float(np.linalg.norm(b[-2:])),chi2=chi))
    tab.sort(key=lambda x:x['chi2'])
    best=tab[0]
    for row in tab:
        offset=row['freq_per_h']-best['freq_per_h']
        row['offset_per_day']=24*offset
        row['delta_bic']=row['chi2']-best['chi2']
        row['window']=window(t,w,offset)
    zero=float(np.linalg.norm(w*y-w[:,None]*z@np.linalg.lstsq(w[:,None]*z,w*y,rcond=None)[0])**2)
    assert abs(zero-p.max()-best['chi2'])<max(4.,.003*zero)
    return tab,grid,zero-p

def block_index(pieces,width):
    k=0
    indices=[]
    for t,y,z in pieces:
        _,idx=np.unique(np.floor((t-t.min())/width),return_inverse=True)
        indices.append(idx+k)
        k+=idx.max()+1
    return np.concatenate(indices)

def alias_replay(data,tab,width,reps=2048):
    # Fixed time and design, sign-reversed blocks of observed residuals added
    # to the selected coherent model. Project the mean and each block only once.
    t,y,z,w,pieces=data
    f=tab[0]['freq_per_h']
    _,b,r=profile(t,y,z,w,[f])
    wt=w[:,None]
    q=np.linalg.qr(z*wt)[0]
    groups=block_index(pieces,width)
    noise=np.eye(groups.max()+1)[groups]*r[:,None]
    vectors=np.c_[w*y-r,noise]
    vectors-=q@(q.T@vectors)
    # Search ±0.04 cycles/hour around the selected peak, covering >20 cycle counts.
    step=1/(60*np.ptp(t))
    grid=f+step*np.arange(-int(.04/step),1+int(.04/step))
    projections=[]
    for start in range(0,len(grid),250):
        a=2*np.pi*t[:,None]*grid[None,start:start+250]
        c,s=wt*np.cos(a),wt*np.sin(a)
        c-=q@(q.T@c)
        s-=q@(q.T@s)
        c/=np.linalg.norm(c,axis=0)
        s-=c*(c*s).sum(0)
        s/=np.linalg.norm(s,axis=0)
        projections.append(np.stack([c.T@vectors,s.T@vectors],axis=1))
    h=np.concatenate(projections,axis=0)
    rng=np.random.default_rng(180283+int(width*100))
    chosen=[]
    for i in range(0,reps,128):
        v=np.vstack((np.ones(128),rng.choice([-1.,1.],size=(vectors.shape[1]-1,128))))
        scores=np.sum((h@v)**2,axis=1)
        j=scores.argmax(axis=0)
        if not i:
            baseline=(h@np.ones(len(vectors.T)))**2
            assert grid[baseline.sum(1).argmax()]==f
        l=np.arange(len(j))
        k=np.clip(j,1,len(grid)-2)
        left,mid,right=scores[k-1,l],scores[k,l],scores[k+1,l]
        shift=np.clip(.5*(left-right)/(left+right-2*mid),-.5,.5)
        chosen.extend(grid[j]+step*shift)
    chosen=np.array(chosen)
    gap=pieces[1][0].mean()-pieces[0][0].mean()
    labels=np.rint((chosen-f)*gap).astype(int)
    local_periods=1/chosen[labels==0]
    return dict(blocks=int(groups.max()+1),draws=len(chosen),
                winners={str(k):int((labels==k).sum()) for k in np.unique(labels)},
                same_peak_sd_h=float(np.std(local_periods)),period_quantiles_h=np.percentile(1/chosen,[2.5,50,97.5]).tolist())

def joint(record):
    out={}
    for arm in ('primary','paired','r25','exclude8','plain'):
        data=combined(arm)
        t,y,z,w,pieces=data
        tab,grid,chi=peaks(t,y,z,w)
        gap=pieces[1][0].mean()-pieces[0][0].mean()
        best=tab[0]['freq_per_h']
        for row in tab:
            row['relative_cycles']=float((row['freq_per_h']-best)*gap)
        csv_table('aliases_'+arm,tab)
        info=dict(gap_mean_h=float(gap),span_h=float(np.ptp(t)),gap_empty_h=float(pieces[1][0].min()-pieces[0][0].max()),
                  best=tab[0],alternatives=tab[1:5])
        print(arm,'span/gap',np.ptp(t),gap,[(round(x['period_h'],7),round(x['delta_bic'],3),round(x['relative_cycles'],2)) for x in tab[:5]])
        if arm=='primary':
            beside=[]
            for name,f in [('historical',1/P),('twice_period',best/2),('twice_frequency',best*2),
                           ('minus_day',best-1/24),('plus_day',best+1/24)]:
                chi0=profile(t,y,z,w,[f])[0]
                g=refine(lambda v:profile(t,y,z,w,[v])[0],f,.5/gap)
                beside.append(dict(hypothesis=name,period_h=1/f,window=window(t,w,f-best),
                                    delta_fixed=chi0-tab[0]['chi2'],local_h=1/g,
                                    delta_local=profile(t,y,z,w,[g])[0]-tab[0]['chi2']))
            print('alternatives',beside)
            info['other']=beside
            save_npz(O/'joint_grid.npz',frequency=grid,chi2=chi)
            info['bootstrap']={str(h):alias_replay(data,tab,h) for h in (.5,1,2)}
            print('resampled',info['bootstrap'])
            ep=local('epochs')
            p08=ep['WFI08']['primary']['previous']['period_h']
            info['historical_drift_cycles']=dict(at_288h=288*(1/P-1/p08),at_mean_gap=gap*(1/P-1/p08))
            print(info['historical_drift_cycles'])
        out[arm]=info
        record('joint_search','succeeded',arm=arm,n=len(t),trial_grid=len(grid),peak=tab[0])
        write_json(O/'joint.json',out)


def doubles(t,y,z,w,center):
    """Variable projection on a pair of nearby frequencies, with a full two-frequency grid."""
    span=np.ptp(t)
    size=int(.05*span*20)
    grid=center+np.arange(-size,size+1)/(20*span)
    q=np.linalg.qr(z*w[:,None])[0]
    v=np.column_stack([wave(t,f) for f in grid])*w[:,None]
    v-=q@(q.T@v)
    gram=v.T@v
    a=v.T@(w*y)
    i,j=np.triu_indices(len(grid),k=21)
    score=[]
    for chunk in range(0,len(i),16000):
        u,v=2*i[chunk:chunk+16000],2*j[chunk:chunk+16000]
        pos=np.c_[u,u+1,v,v+1]
        g=gram[pos[:,:,None],pos[:,None,:]]
        at=a[pos]
        sol=np.linalg.solve(g,at[...,None])[...,0]
        score.extend((at*sol).sum(1))
    score=np.asarray(score)
    fits=[]
    for seed in np.argsort(-score)[:8]:
        start=grid[[i[seed],j[seed]]]
        lim=.45/span
        def fn(fs):
            if fs[1]-fs[0]<1/span or max(abs(fs-center))>.05: return 1.e8
            return profile(t,y,z,w,list(fs))[0]
        result=minimize(fn,start,method='Nelder-Mead',bounds=[(f-lim,f+lim) for f in start],
                        options={'xatol':1e-10,'fatol':1e-8})
        if result.success: fits.append((result.fun,result.x))
    _,fs=min(fits,key=lambda r:r[0])
    chi,b,_=profile(t,y,z,w,list(fs))
    design=np.c_[wave(t,fs[0]),wave(t,fs[1])]*w[:,None]
    return dict(periods_h=(1/fs).tolist(),amps_pct=np.linalg.norm(b[-4:].reshape(2,2),axis=1).tolist(),
                chi2=chi,step_per_h=float(1/(span*20)),separation_per_h=float(np.diff(fs)[0]),
                condition=float(np.linalg.cond(design-q@(q.T@design))),tested_pairs=len(i))

def secondary(data,best):
    # Conditional max test. Keep the primary fixed, repeat the full residual scan.
    t,y,z,w,pieces=data
    q=np.linalg.qr(np.c_[z,wave(t,best)]*w[:,None])[0]
    r=w*y-q@(q.T@(w*y))
    grid=best+np.arange(-.05,.05,1/(40*np.ptp(t)))
    grid=grid[np.abs(grid-best)>=1/np.ptp(t)]
    a=np.column_stack([wave(t,f) for f in grid])*w[:,None]
    a-=q@(q.T@a)
    g=np.linalg.qr(a.T.reshape(len(grid),2,len(t)).transpose(0,2,1),mode='reduced')[0]
    score=np.sum((g.transpose(0,2,1)@r)**2,axis=1)
    j=int(score.argmax())
    info=dict(best_h=float(1/grid[j]),gain=float(score[j]),n=len(grid),p={})
    for width in [.5,1.,2.]:
        groups=block_index(pieces,width)
        blocks=np.eye(groups.max()+1)[groups]*r[:,None]
        h=g.transpose(0,2,1)@blocks
        rng=np.random.default_rng(283+int(width*100))
        exceed=0
        for _ in range(32):
            u=rng.choice([-1.,1.],size=(h.shape[-1],128))
            p=np.sum((h@u)**2,axis=1)
            exceed+=int(np.sum(p.max(0)>=score[j]-1.e-8))
        info['p'][str(width)]=(exceed+1)/4097
    return info

def modes(record):
    results={}
    ep=local('epochs')
    for arm in ('primary','r25','exclude8'):
        data=combined(arm)
        t,y,z,w,pieces=data
        table=local('joint')[arm]
        best=table['best']['freq_per_h']
        chi,b,res=profile(t,y,z,w,[best])
        assert abs(chi-table['best']['chi2'])<1e-5
        n=len(t)
        def alternative(cost,k):
            return dict(chi2=float(cost),delta_bic=float(cost-chi+(k-3)*np.log(n)))
        def free(f):
            return sum(basisfit(*piece,f)[0]/ep[field][arm]['noise_pct']**2 for field,piece in zip(BANDS,pieces))
        g=refine(free,best,.4/max(np.ptp(d[0]) for d in pieces))
        separate=sum(basisfit(*v,1/ep[field][arm]['period_h'])[0]/ep[field][arm]['noise_pct']**2 for field,v in zip(BANDS,pieces))
        ans=dict(relax_phase=dict(period_h=1/g,**alternative(free(g),5)),distinct_periods=alternative(separate,6))
        ans['phases']=[]
        for tt,yy,zz in pieces:
            _,coef,_=basisfit(tt,yy,zz,best)
            ans['phases'].append(dict(semi_pct=float(np.linalg.norm(coef)),phase=float(np.arctan2(coef[1],coef[0])/(2*np.pi))))
        ans['phase_delta']=float((ans['phases'][1]['phase']-ans['phases'][0]['phase']+.5)%1-.5)
        # Profile one positive amplitude per detector with a single shared phase.
        def amp_only(param):
            freq,theta=param
            val=0.
            for (tt,yy,zz),field in zip(pieces,BANDS):
                v=np.cos(2*np.pi*freq*tt-theta)
                X=np.c_[zz,v]
                sol=np.linalg.lstsq(X,yy,rcond=None)[0]
                if sol[-1]<0: sol[-1]=0
                val+=np.sum(((X@sol-yy)/ep[field][arm]['noise_pct'])**2)
            return val
        solutions=[]
        for row in [table['best']]+table['alternatives']:
            f=row['freq_per_h']
            _,c,_=profile(t,y,z,w,[f])
            theta=np.arctan2(c[-1],c[-2])
            r=minimize(amp_only,[f,theta],method='Nelder-Mead',
                       bounds=[(f-.45/table['gap_mean_h'],f+.45/table['gap_mean_h']),(theta-1.,theta+1.)],
                       options={'initial_simplex':np.array([[f,theta],[f+.00005,theta],[f,theta+.05]]),
                                'xatol':1e-10,'fatol':1e-7})
            if r.success: solutions.append((r.fun,r.x))
        val,param=min(solutions,key=lambda pair:pair[0])
        ans['relax_amplitude']=dict(period_h=float(1/param[0]),**alternative(val,4))
        double=doubles(t,y,z,w,best)
        double.update(alternative(double['chi2'],6))
        ans['two_frequency']=double
        ans['conditional_residual']=secondary(data,best)
        c1=profile(t,y,z,w,[best,2*best])[0]
        c2=profile(t,y,z,w,[best,2*best,best*.5,best*1.5])[0]
        ans['alternating_delta_bic']=float(c2-c1+4*np.log(n))
        print(arm,ans)
        results[arm]=ans
        record('models','succeeded',arm=arm,delta_two=double['delta_bic'],separate=ans['distinct_periods']['delta_bic'])
        write_json(O/'models.json',results)


def pair_null(arm,record):
    # Repeat BOTH grid searches at the original sampling, rather than fixing
    # either observed component. QR + Schur complement evaluates every pair.
    t,y,z,w,pieces=combined(arm)
    span=np.ptp(t)
    f=local('joint')[arm]['best']['freq_per_h']
    chi,b,res=profile(t,y,z,w,[f])
    size=int(.05*span*20)
    grid=f+np.arange(-size,size+1)/(20*span)
    q=np.linalg.qr(z*w[:,None])[0]
    v=np.column_stack([wave(t,g) for g in grid])*w[:,None]
    v-=q@(q.T@v)
    u=np.linalg.qr(v.T.reshape(len(grid),2,len(t)).transpose(0,2,1),mode='reduced')[0]
    gram=u.transpose(0,2,1).reshape(-1,len(t))
    gram=gram@gram.T
    i,j=np.triu_indices(len(grid),k=21)
    # C = Q_j^T Q_i. Residualized j quadratures have Gram I - C C^T.
    c=gram.reshape(len(grid),2,len(grid),2).transpose(0,2,1,3)[j,i]
    inverse=np.linalg.inv(np.eye(2)-c@c.transpose(0,2,1))
    ans={}
    for width in (.5,1.,2.):
        idx=block_index(pieces,width)
        rng=np.random.default_rng(1018+int(10*width))
        signs=rng.choice([-1.,1.],size=(idx.max()+1,512))
        obs=np.column_stack([y*w,(w*y-res)[:,None]+res[:,None]*signs[idx]])
        h=u.transpose(0,2,1)@obs
        single=np.sum(h*h,axis=1)
        best=np.full(obs.shape[1],-np.inf)
        winner=None
        for k in range(0,len(i),768):
            sl=slice(k,k+768)
            rest=h[j[sl]]-c[sl]@h[i[sl]]
            scores=single[i[sl]]+np.sum(rest*(inverse[sl]@rest),axis=1)
            if scores[:,0].max()>best[0]: winner=k+scores[:,0].argmax()
            best=np.maximum(best,scores.max(axis=0))
        gain=best-single.max(axis=0)
        check=profile(t,y,z,w,[grid[i[winner]],grid[j[winner]]])[0]
        assert abs(chi-check-gain[0])<1e-6
        exceed=int(np.sum(gain[1:]>=gain[0]-1e-9))
        result=dict(grid_pairs=len(i),observed_gain=float(gain[0]),periods_h=[float(1/grid[ii[winner]]) for ii in (i,j)],
                    blocks=int(idx.max()+1),draws=512,exceed=exceed,p=(exceed+1)/513,
                    null95=float(np.percentile(gain[1:],95)))
        print(arm,width,result)
        record('block_pair_null','succeeded',arm=arm,width=width,**result)
        ans[str(width)]=result
    return ans

def nulls(record):
    results={}
    for arm in ('primary','r25'):
        results[arm]=pair_null(arm,record)
        write_json(O/'nulls.json',results)


def envelope(t):
    late=t>-50
    return np.where(late,(t-10.)/10.,0.)

def waveform_model(t,z,fs,drift=False):
    terms=[wave(t,f) for f in fs]
    if drift: terms.append(envelope(t)[:,None]*terms[0])
    return np.column_stack([z]+terms)

def drifting(t,y,z,w,tab):
    """Linear evolution of the two quadratures in the longer WFI09 epoch."""
    def loss(f):
        X=waveform_model(t,z,[f],True)*w[:,None]
        v=y*w
        b=np.linalg.lstsq(X,v,rcond=None)[0]
        return float(np.linalg.norm(v-X@b)**2)
    options=[]
    for r in tab[:20]:
        f=refine(loss,r['freq_per_h'],.45/np.ptp(t))
        options.append((loss(f),f))
    chi,f=min(options)
    return dict(period_h=1/f,chi2=chi,delta_bic=chi-tab[0]['chi2']+2*np.log(len(t)))

def predict(record):
    results={}
    for arm in ('primary','r25','exclude8'):
        with (O/'visits.csv').open() as stream:
            rows=[r for r in csv.DictReader(stream) if int(r['used' if arm=='primary' else 'matched'])]
        times=np.array([float(r['time_hr']) for r in rows])
        test=np.array([r['cohort']=='extra' for r in rows])
        assert test.sum()==135
        t,y,z,w,pieces=combined(arm)
        assert np.max(abs(t-times))<1e-7
        with (O/('aliases_'+arm+'.csv')).open() as stream:
            full=[{k:float(v) for k,v in r.items()} for r in csv.DictReader(stream)]
        drift_all=drifting(t,y,z,w,full)
        # Redo normalization, scatter weights, frequency search, fitting without any
        # extra visits. All 135 predictions use the training nuisance coefficients.
        for field in BANDS:
            idx=np.array([r['detector']==field for r in rows])
            primary='primary' if arm=='primary' else arm
            yy=np.array([float(r[primary]) for r in rows])
            y[idx]=100*(yy[idx]/np.median(yy[idx&~test])-1)
            sel=idx&~test
            sub=t[sel],y[sel],z[sel][:,np.any(z[sel]!=0,axis=0)]
            f=guess(*sub)
            w[idx]=np.sqrt((sel.sum()-sub[2].shape[1]-3)/basisfit(*sub,f)[0])
        learn=t[~test],y[~test],z[~test],w[~test]
        tab,_,_=peaks(*learn)
        one=tab[0]['freq_per_h']
        two=doubles(*learn,one)
        drift=drifting(*learn,tab)
        compare={}
        errors={}
        for key,fs in [('single',[one]),('pair',[1/x for x in two['periods_h']]),('drift',[1/drift['period_h']])]:
            X=waveform_model(t,z,fs,key=='drift')
            coeff=np.linalg.lstsq(X[~test]*w[~test,None],y[~test]*w[~test],rcond=None)[0]
            err=y[test]-X[test]@coeff
            errors[key]=err
            info=dict(periods_h=[1/f for f in fs],rms_pp=float(np.sqrt(np.mean(err**2))),
                      mae_pp=float(np.mean(abs(err))))
            if key!='single':
                groups=np.floor(t[test]-t[test].min())
                delta=errors['single']**2-err**2
                sums=np.array([delta[groups==i].sum() for i in np.unique(groups)])
                rng=np.random.default_rng(180283)
                null=rng.choice([-1.,1.],size=(16384,len(sums)))@sums
                info.update(blocks=len(sums),wins=int((sums>0).sum()),
                            sign_p=float((1+np.sum(null>=sums.sum()-1.e-9))/16385))
            compare[key]=info
        csv_table('witness_'+arm,[dict(visit=r['visit'],t_hr=float(t[test][i]),
                  **{name+'_error_pp':float(v[i]) for name,v in errors.items()}) for i,r in enumerate(np.array(rows)[test])])
        info=dict(all_drift=drift_all,test=compare,n_train=int((~test).sum()),n_extra=int(test.sum()))
        print(arm,info)
        record('witness','succeeded',arm=arm,**info)
        results[arm]=info
        write_json(O/'prediction.json',results)


def tested_series():
    out=[]
    for detector,arms in local('epochs').items():
        for name,r in arms.items():
            se=r['blocks']['1']
            out.append(dict(detector=detector,arm=name,n=r['n'],period_h=r['period_h'],
                            period_se_h=se['period_se_h'],semi_pct=r['semi_pct'],
                            semi_se_pp=se['semi_se_pp'],semi_snr=r['semi_snr'],
                            residual_noise_pp=r['noise_pct'],blocks=se['n']))
    return out

def fold(data,best):
    t,y,z,w,pieces=data
    f=best['freq_per_h']
    chi,b,r=profile(t,y,z,w,[f])
    assert abs(chi-best['chi2'])<1e-5
    u=(t*f-np.arctan2(b[-1],b[-2])/(2*np.pi))%1
    a=y-z@b[:-2]
    pred=best['amplitude_pct']*np.cos(2*np.pi*u)
    np.testing.assert_allclose(a-pred,r/w,rtol=1e-6,atol=1e-8)
    with (O/'visits.csv').open() as stream:
        used=[x for x in csv.DictReader(stream) if x['used']=='1']
    assert len(used)==len(t)
    rows=[]
    for i,v in enumerate(used):
        assert abs(float(v['time_hr'])-t[i])<1.e-7
        rows.append(dict(visit=v['visit'],detector=v['detector'],subset=v['cohort'],start_utc=v['utc'],
                         phase_cycles=u[i],detrended_pct=a[i],wave_pct=pred[i],residual_pp=a[i]-pred[i]))
    csv_table('phase',rows)
    return u,a,len(pieces[0][0])

def figure(record):
    from xml.etree import ElementTree as ET
    summary=local('joint')
    blue,gold,white,muted,ink='#74c5ff','#ffbc6a','#f6f8ff','#b6cbdc','#102035'
    svg=['<svg xmlns="http://www.w3.org/2000/svg" width="1050" height="856" viewBox="0 0 1050 856" role="img" aria-labelledby="title desc">',
         '<title id="title">WFI09-180283 cycle ambiguity and joint fold</title>',
         '<desc id="desc">Several narrow period solutions fit two short Roman observing windows. The strongest solution shifts after masking. Both detectors are folded at the same reference phase.</desc>',
         f'<rect width="1050" height="856" fill="{ink}"/>']
    def label(x,y,v,size=15,color=muted,align='start',bold=400):
        svg.append(f'<text x="{x}" y="{y}" fill="{color}" text-anchor="{align}" font-family="system-ui,sans-serif" font-size="{size}" font-weight="{bold}">{v}</text>')
    def path(x,y,color,width=1.5):
        points=' '.join(f'{a:.2f},{b:.2f}' for a,b in zip(x,y))
        svg.append(f'<polyline fill="none" stroke="{color}" stroke-width="{width}" points="{points}"/>')
    def line(x,y,x1,y1): path([x,x1],[y,y1],'#385067',1)
    def dot(x,y,col,r=3,opacity=1):
        svg.append(f'<circle cx="{x:.2f}" cy="{y:.2f}" r="{r}" fill="{col}" opacity="{opacity}"/>')
    label(44,45,'WFI09-180283   /   Which cycle count fits?',29,white,bold=650)
    label(44,75,'The gap between epochs produces a series of narrow period solutions. Lower values fit better within each extraction.',16)
    lo,hi=1.651,1.708
    xp=lambda x:100+(x-lo)*910/(hi-lo)
    label(45,116,'ΔBIC',16,white)
    for y in [0,10,20,30,40]:
        line(100,330-5*y,1010,330-5*y)
        label(85,336-5*y,y,13,muted,'end')
    for p in np.arange(1.655,1.706,.005):
        label(xp(p),354,f'{p:.3f}',14,muted,'middle')
    label(550,383,'Trial period (hours)',16,white,'middle')
    xx=np.linspace(lo,hi,3600)
    # Clip individual troughs at the plot border without drawing a false flat plateau.
    for name,col,tx,legend in [('primary',blue,235,'Primary'),('exclude8',gold,604,'8 px exclusion')]:
        t,y,z,w,_=combined(name)
        best=summary[name]['best']
        zero=profile(t,y,z,w,[])[0]
        vals=zero-search(t,y,z,1/xx,w)-best['chi2']
        assert abs(vals.min())<.1
        for section in np.split(np.flatnonzero(vals<=40),np.flatnonzero(np.diff(np.flatnonzero(vals<=40))>1)+1):
            if len(section)>1: path(xp(xx[section]),330-5*vals[section],col,2.3)
        dot(xp(best['period_h']),330,col,5)
        label(tx,115,f"{legend}    {best['period_h']:.5f} h",17,col,bold=600)
    data=combined('primary')
    best=summary['primary']['best']
    phase,values,n=fold(data,best)
    label(44,435,f"Both epochs at {best['period_h']:.5f} h",23,white,bold=600)
    label(44,461,'Same phase and semiamplitude in both panels. Small points are individual visits. Large points are phase-bin medians.',15)
    for k,(sub,title,col) in enumerate([(slice(0,n),'WFI08',gold),(slice(n,None),'WFI09',blue)]):
        left=89+483*k
        u,v=phase[sub],values[sub]
        label(left,498,f'{title}    /    {len(u)} visits',17,col,bold=620)
        for m in [-4,-2,0,2,4]:
            line(left,620-23*m,left+430,620-23*m)
            label(left-10,624-23*m,f'{m}%',13,muted,'end')
        for a,b in zip(u,v):
            if abs(b)<=4.75: dot(left+430*a,620-23*b,col,2.3,.46)
        p=np.linspace(0,1,201)
        path(left+430*p,620-23*best['amplitude_pct']*np.cos(2*np.pi*p),white,2.)
        for j in range(20):
            m=np.floor(20*u)==j
            if m.sum()>=3:
                dot(left+430*np.median(u[m]),620-23*np.median(v[m]),col,4.5)
        for x in [0,.25,.5,.75,1]:
            label(left+430*x,754,f'{x:g}',14,muted,'middle')
        label(left+215,780,'Phase (cycles)',15,white,'middle')
    label(44,826,f"Top panel truncated at ΔBIC = 40. Fold shows relative flux within ±4.75% ({int((abs(values)>4.75).sum())} points outside). Phase zero is the fitted maximum.",14)
    svg.append('</svg>')
    payload='\n'.join(svg).encode()
    ET.fromstring(payload)
    save_bytes(O/'joint.svg',payload)
    record('joint_fold','succeeded',sha=sha(O/'joint.svg'),n=len(values))

def report(record):
    csv_table('epochs',tested_series())
    provenance=local('provenance')
    assert provenance['used']==698
    ep=local('epochs')
    assert sum(ep[f]['primary']['n'] for f in BANDS)==698
    assert all(ep[f]['paired']['n']==ep[f]['exclude8']['n'] for f in BANDS)
    colors=read(R/'colors.json')
    derived=[]
    for r in colors['forced_colors_same_products']:
        derived.append(dict(**r,abs_z=abs(r['ab']/r['sigma_independent'])))
    csv_table('colors',derived)
    # Numerical regression checks include direct weighted solves away from the peak
    # and recovery of an artificial sinusoid on the actual irregular sampling.
    t,y,z,w,_=combined('primary')
    freqs=np.array([1/1.675,1/P,.347,.694,1.22])
    zero=profile(t,y,z,w,[])[0]
    direct=[zero-profile(t,y,z,w,[h])[0] for h in freqs]
    np.testing.assert_allclose(search(t,y,z,freqs,w),direct,atol=1.e-6)
    synthetic=wave(t,.647)@np.array([2.,-1.])+z@np.linspace(.05,.2,z.shape[1])
    result=peaks(t,synthetic,z,w)[0][0]
    assert abs(result['freq_per_h']-.647)<1e-6 and abs(result['amplitude_pct']-np.sqrt(5))<1e-4
    record('synthetic_and_direct_checks','succeeded',peak=result)
    print('regression',result)
    figure(record)
    summary=[]
    for arm,models in local('models').items():
        m=local('prediction')[arm]
        for key,label in [('single','Common sine'),('pair','Two nearby frequencies'),('drift','Evolving WFI09 quadratures')]:
            entry=m['test'][key]
            delta={'single':0.,'pair':models['two_frequency']['delta_bic'],'drift':m['all_drift']['delta_bic']}[key]
            summary.append(dict(arm=arm,model=label,full_delta_bic=delta,n_training=m['n_train'],
                                n_test=m['n_extra'],test_rms_pp=entry['rms_pp'],test_mae_pp=entry['mae_pp']))
    csv_table('comparison',summary)
    save_bytes(O/'analysis.py',Path(__file__).read_bytes())

def seal():
    with closing(sqlite3.connect('file:/output/progress.sqlite3?mode=ro&immutable=1',uri=True)) as db:
        assert db.execute('PRAGMA integrity_check').fetchall()==[('ok',)]
        assert not db.execute('PRAGMA foreign_key_check').fetchall()
        jobs=dict(db.execute('SELECT job,status FROM runs ORDER BY id'))
        for k in ('prepare','epochs','joint','modes','nulls','predict','report'):
            assert jobs['180283-joint-'+k]=='succeeded',k
    lines=[]
    for p in sorted(O.iterdir()):
        if not p.is_file() or p.name.startswith('.') or p.name=='SHA256SUMS': continue
        assert p.suffix in ('.svg','.csv','.json','.sqlite3','.npz','.py')
        if p.suffix=='.json': json.loads(p.read_bytes())
        lines.append(sha(p)+'  '+p.name+'\n')
    save_bytes(O/'SHA256SUMS',''.join(lines).encode())
    print('sealed',len(lines))

