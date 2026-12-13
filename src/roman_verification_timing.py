"""Profiled Matérn-3/2 timing diagnostics for archived Roman light curves."""
import numpy as np
from scipy.linalg import cholesky, solve_triangular
from scipy.optimize import minimize, minimize_scalar
from scipy.special import logsumexp
from astropy.timeseries import LombScargle

from roman_block_null import block_sign_test


def waves(t, periods):
    tau = 2*np.pi*t[:, None]/np.asarray(periods)
    return np.stack((np.cos(tau), np.sin(tau)),axis=-1).reshape(len(t),-1)


def fit_linear(t, y, e, periods):
    x=np.c_[np.ones(len(t)),waves(t,periods)]
    return np.linalg.lstsq(x/e[:,None],y/e,rcond=None)[0]


def train_period(t,y,e,bounds=(5.,15.)):
    ls=LombScargle(t,y,e)
    f=np.linspace(1/bounds[1],1/bounds[0],2001)
    k=np.argmax(ls.power(f))
    if k in (0,len(f)-1):
        return float(1/f[k]), True
    result=minimize_scalar(lambda z:-ls.power(z),bounds=(f[k-1],f[k+1]),method='bounded',
                           options={'xatol':1e-12})
    return float(1/result.x),False


def persistence(t,y,e,train,periods, width=.5):
    a=waves(t,periods)
    beta=fit_linear(t[train],y[train],e[train],periods)[1:]
    all_wave=a@beta
    hold=~train
    arms=[]
    for j,p in enumerate(periods):
        lock=a[:,2*j:2*j+2]@beta[2*j:2*j+2]
        resid=y-(all_wave-lock)
        w=1/e[hold]**2
        v=lock[hold]-np.average(lock[hold],weights=w)
        q=resid[hold]-np.average(resid[hold],weights=w)
        contrib=w*q*v
        fitted_scale=contrib.sum()/np.sum(w*v**2)
        test=block_sign_test(t[hold],contrib,modes=len(periods),width=width)
        arms.append(dict(period_h=p, signed_scale=float(fitted_scale), block_test=test))
    def rms(z):
        return float(np.std(y[hold]-z[hold]))
    one=fit_linear(t[train],y[train],e[train],periods[:1])
    return dict(components=arms, flat_rms_pp=rms(np.zeros(len(y))),
                one_mode_rms_pp=rms(a[:,:2]@one[1:]), full_rms_pp=rms(all_wave),
                train_visits=int(train.sum()),holdout_visits=int(hold.sum()), coefficients=beta.tolist())


def gp_profile(t,y,e,periods,group,strict,*,alias_radius=2):
    """Profile noise scales with GLS and compare fixed-frequency alternatives."""
    # Separate offsets for disjoint extractions and long gaps.
    z=np.eye(len(np.unique(group)))[np.unique(group,return_inverse=True)[1]]
    dt=np.abs(t[:,None]-t)
    e=e/np.median(e)
    D=np.diag(e**2)
    fixed=waves(t,periods)
    def whitening(logs):
        red,rho,white=np.exp(logs)
        d=np.sqrt(3)*dt/rho
        return cholesky(red**2*(1+d)*np.exp(-d)+white**2*D,lower=True,check_finite=False)
    def objective(logs, signal=fixed):
        l=whitening(logs)
        x=solve_triangular(l,np.c_[z,signal,y],lower=True)
        d=x[:,:-1]; target=x[:,-1]
        res=target-d@np.linalg.lstsq(d,target,rcond=None)[0]
        return .5*(res@res)+np.log(l.diagonal()).sum()
    noise=np.std(y-np.c_[z,fixed]@np.linalg.lstsq(np.c_[z,fixed],y,rcond=None)[0])
    lim=np.log([(0.003,30),(.03,4),(.03,40)])
    starts=([.4*noise,.15,noise],[noise,.55,noise],[.2*noise,1.6,noise])
    fits=[minimize(objective,np.clip(np.log(s),lim[:,0],lim[:,1]),bounds=lim,method='L-BFGS-B') for s in starts]
    opt=min(fits,key=lambda x:x.fun)
    def profile_alternative(signal):
        starts=[opt.x,np.log([max(noise,.05),min(periods)/2,max(noise*.5,.05)])]
        fits=[minimize(objective,np.clip(s,lim[:,0],lim[:,1]),args=(signal,),
                       method='L-BFGS-B',bounds=lim) for s in starts]
        return min(fits,key=lambda x:x.fun)
    constant_fit=profile_alternative(np.empty((len(y),0)))
    primary_fit=profile_alternative(fixed[:,:2]) if len(periods)>1 else opt
    cov=whitening(opt.x)
    def likelihood(l,a,Q=z,y=y):
        b=solve_triangular(l,np.c_[Q,a,y],lower=True)
        x,resp=b[:,:-1],b[:,-1]
        value=np.linalg.lstsq(x,resp,rcond=None)[0]
        d=resp-x@value
        return -.5*d@d-np.log(np.diag(l)).sum(), value, np.linalg.inv(x.T@x)
    null=likelihood(cov,np.empty((len(t),0)))[0]
    logL,value,parm_cov=likelihood(cov,fixed)
    one=likelihood(cov,fixed[:,:2])[0]
    gap=float(np.ptp(t))
    rho=float(np.exp(opt.x[1]))
    if min(periods) <= .06:
        raise ValueError("Period outside supported range")
    models=[]
    # Coarse uniform-frequency grid around each locked peak. Offsets use the
    # inverse total baseline; these are sensitivity weights at profiled noise.
    for j,p0 in enumerate(periods):
        freqs=1/p0+np.arange(-alias_radius,alias_radius+1)[:,None]/gap+np.linspace(-.45,.45,13)[None,:]/gap
        tests=[]
        for variant in (np.ones(len(t),bool),strict):
            tv=t[variant];yv=y[variant];q=z[variant]
            if not np.all(q.any(0)):
                raise ValueError("Strict mask loses an offset group")
            l=cholesky((cov@cov.T)[np.ix_(variant,variant)],lower=True)
            fixedothers=waves(tv,[p for k,p in enumerate(periods) if k!=j]) if len(periods)>1 else np.empty((len(tv),0))
            vals=[]
            for cell in freqs:
                vals.append([likelihood(l,np.c_[waves(tv,[1/f]),fixedothers],q,yv)[0] for f in cell])
            vals=np.array(vals)
            log_weights=logsumexp(vals,axis=1)
            tests.append(dict(weights=np.exp(log_weights-logsumexp(log_weights)).tolist(),
                              peaks=(1/np.take_along_axis(freqs,vals.argmax(1)[:,None],1)[:,0]).tolist()))
        models.append(dict(locked_period_h=p0, primary=tests[0], strict=tests[1]))
    # Fit noise again with timescales kept below half the shortest period.
    # This checks whether a GP near the period explains the wave.
    bound=lim.copy()
    bound[1,1]=min(bound[1,1],np.log(min(periods)/2))
    short=minimize(objective,np.clip(opt.x,bound[:,0],bound[:,1]),bounds=bound,method='L-BFGS-B')
    l=whitening(short.x)
    short_delta=2*(likelihood(l,fixed)[0]-likelihood(l,np.empty((len(t),0)))[0])
    return dict(kernel='Matern 3/2 plus relative white noise', converged=bool(opt.success),
                sigma_gp_pp=float(np.exp(opt.x[0])),rho_gp_h=rho,sigma_white_pp=float(np.exp(opt.x[2])),
                delta_2logL_full_vs_constant=float(2*(logL-null)),delta_2logL_full_vs_primary=float(2*(logL-one)),
                profiled_delta_2logL_full_vs_constant=float(2*(constant_fit.fun-opt.fun)),
                profiled_delta_2logL_full_vs_primary=float(2*(primary_fit.fun-opt.fun)),
                constant_fit_noise_pp_hours_pp=np.exp(constant_fit.x).tolist(),
                constant_optimizer_converged=bool(constant_fit.success),
                restricted_rho_2logL=float(short_delta),rho_near_mode=any(.5*p<=rho<=2*p for p in periods),
                aliases=models, coefficients=value[-2*len(periods):].tolist(),
                coefficient_covariance=parm_cov[-2*len(periods):,-2*len(periods):].tolist(),
                loglike=float(logL), passes_optimizer_bounds=bool(np.all(abs(opt.x-lim[:,0])>.001)
                    and np.all(abs(opt.x-lim[:,1])>.001)))

