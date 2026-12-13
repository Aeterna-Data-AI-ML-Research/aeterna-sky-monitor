"""Propagate conditional phase and frequency uncertainty for every cycle-count family."""
import numpy as np
from scipy.linalg import cholesky, solve_triangular
from scipy.special import logsumexp

from roman_verification_timing import gp_profile

SEED=8202026


def covariance(t,e,sig,rho,white):
    dt=np.sqrt(3)*np.abs(t[:,None]-t)/rho
    return sig**2*(1+dt)*np.exp(-dt)+np.diag((white*e/np.median(e))**2)


def gls_grid(t,y,e,group,freq,scales,anchor):
    L=cholesky(covariance(t,e,*scales),lower=True,check_finite=False)
    cats=np.unique(group,return_inverse=True)[1]
    cols=np.eye(cats.max()+1)[cats]
    W=2*np.pi*(t-anchor)[:,None]*freq
    waves=solve_triangular(L,np.column_stack([np.cos(W),np.sin(W)]),lower=True)
    white=solve_triangular(L,np.c_[cols,y],lower=True)
    q=np.linalg.qr(white[:,:-1],mode='reduced')[0]
    z=white[:,-1]-q@(q.T@white[:,-1])
    waves-=q@(q.T@waves)
    C,S=np.split(waves,2,axis=1)
    # Independent 8 pp Gaussian priors on the Cartesian amplitudes.
    G=np.empty((len(freq),2,2))
    G[:,0,0]=(C*C).sum(0)+1/64
    G[:,1,1]=(S*S).sum(0)+1/64
    G[:,0,1]=G[:,1,0]=(C*S).sum(0)
    h=np.stack([z@C,z@S],axis=1)
    cov=np.linalg.inv(G)
    coef=np.einsum('ijk,ik->ij',cov,h)
    likelihood=.5*(np.sum(h*coef,axis=1)-np.linalg.slogdet(G)[1])
    return likelihood,coef,cov


def circular(x):
    avg=float(np.angle(np.mean(np.exp(2j*np.pi*x)))/(2*np.pi))
    resid=(x-avg+.5)%1-.5
    low,med,high=np.quantile(resid,[.16,.5,.84])
    return dict(center_cycles=float((avg+med+.5)%1-.5),
                delta_interval_68_cycles=[float(low-med),float(high-med)],
                resultant=float(abs(np.mean(np.exp(2j*np.pi*x)))))


def draw_phase(coeff,cov,use,rng):
    L=np.linalg.cholesky(cov[use])
    v=coeff[use]+np.einsum('ijk,ik->ij',L,rng.standard_normal((len(use),2)))
    return np.arctan2(v[:,1],v[:,0])/(2*np.pi)


def aliases(t,y,e,group,p,strict):
    result=gp_profile(t,y,e,[p],group,strict)
    scales=np.array([result[k] for k in ('sigma_gp_pp','rho_gp_h','sigma_white_pp')])
    # Keep the original two-epoch discovery archive as training. The two
    # test sets are disjoint visit cohorts within the same later epoch.
    old=group==0
    early=old & (t<np.min(t)+48)
    t_early=float(np.mean(t[early]))
    t_late=float(np.mean(t[old&~early]))
    gap=t_late-t_early
    centers=np.arange(-4,5)
    frequency=1/p+(centers[:,None]+np.linspace(-.5,.5,257))/gap
    freq=frequency.flatten()
    rng=np.random.default_rng(SEED)
    out=[]
    for variant,filtering in [('primary',np.ones(len(t),bool)),('clean_history',strict)]:
        def calc(mask,anchor):
            return gls_grid(t[mask],y[mask],e[mask],np.where(t[mask]<np.min(t)+48,0,group[mask]+1),freq,scales,anchor)
        comb=calc(filtering,t_early)
        train=calc(old&filtering,t_early)
        first=calc(early&filtering,t_early)
        logweights={}
        for key,obj in [('all',comb),('training',train),('early_only',first)]:
            L=obj[0].reshape(frequency.shape)
            wt=np.ones(257);wt[[0,-1]]=.5
            LL=logsumexp(L+np.log(wt),axis=1)
            logweights[key]=np.exp(LL-logsumexp(LL))
        targets=[]
        for g in (1,2):
            use=(group==g)&filtering
            anchor=float(np.mean(t[use]))
            targets.append((g,anchor,calc(use,anchor)))
        rows=[]
        for j,k in enumerate(centers):
            idx=slice(j*257,(j+1)*257)
            top=int(np.argmax(comb[0][idx]))
            record=dict(cycle=int(k),joint_peak_h=float(1/frequency[j,top]),
                        weights={name:float(v[j]) for name,v in logweights.items()})
            for src, obj in [('training',train),('early_only',first)]:
                lik,coef,cov=obj
                block=lik[idx]
                q=np.exp(block-logsumexp(block))
                q[[0,-1]]*=.5
                q/=q.sum()
                pick=rng.choice(np.arange(j*257,(j+1)*257),size=16000,p=q)
                phase=draw_phase(coef,cov,pick,rng)
                preds=[]
                for g,anchor,(_,c,v) in targets:
                    propagated=phase-freq[pick]*(anchor-t_early)
                    obs=draw_phase(c,v,pick,rng)
                    d=(obs-propagated+.5)%1-.5
                    preds.append(dict(group=g,bjd_hours_anchor=anchor,prediction=circular(propagated),
                          observed_minus_predicted=circular(d),
                          within_0p10_cycles=float((abs(d)<=.1).mean()),
                          within_0p20_cycles=float((abs(d)<=.2).mean())))
                record[src]=dict(period_sd_h=float(np.std(1/freq[pick])),predictions=preds)
            rows.append(record)
        out.append(dict(variant=variant,aliases=rows,selected_counts=[int((filtering&(group==j)).sum()) for j in range(3)]))
    return dict(profile=result, reference_hours=t_early, gap_h=gap, variants=out,
                scope='Within-family joint frequency and amplitude propagation at profiled full-sample GP noise. '
                      'The early-only fit forecasts timing without using later fluxes. Shared noise scales come from the complete archive.',
                grid_points_per_alias=257,samples_per_alias=16000)

