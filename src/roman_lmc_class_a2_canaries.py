"""Coverage-conditioned, fixed-seed injections on distinct real quiet hosts."""
import numpy as np

from roman_lmc_class_a2 import FLARE_HALF_WIDTHS, continuous_groups
from roman_lmc_class_scoring import FRED_FWHM, MAX_CADENCE_HOURS, fred


def eclipse_mask(t, period, epoch, duration):
    return abs((t-epoch+.5*period)%period-.5*period)<=.5*duration


def coverage(t,v,arms,kind,truth):
    t=t-t[0]
    if kind=='periodic':
        return bool(np.ptp(t[arms==0])>=1.5*truth['period_h'])
    if kind=='dip':
        p,epoch,w=(truth[k] for k in ('period_h','epoch_h','duration_h'))
        in_dip=eclipse_mask(t,p,epoch,w)
        return bool(np.ptp(t)>=2.2*p and all(any(len(g)>=5 for g in continuous_groups(t,v,in_dip&(arms==side)))
                                           for side in (0,1)))
    th,vh=t[arms==1],v[arms==1]
    p,w=truth['peak_h'],truth['fwhm_h']
    in_block=any(len(g)>=4 and th[g[0]]<p<th[g[-1]]
                 for g in continuous_groups(th,vh,np.ones(len(th),bool)))
    sampled=any(len(g)>=4 for g in continuous_groups(th,vh,abs(th-p)<=.5*w))
    side_support=any(np.count_nonzero(abs(th-p)>2.5*half)>=8
                     and len(np.unique(np.floor(th[abs(th-p)>2.5*half]*2)))>=2
                     for half in FLARE_HALF_WIDTHS if half>=min(.1,w/2))
    return in_block and sampled and side_support


def draw(t,v,arms,kind,rng):
    t=t-t[0]
    if kind=='periodic':
        period,amp,phase=rng.uniform(.8,5.),rng.uniform(.015,.06),rng.uniform(0,2*np.pi)
        truth=dict(period_h=period,semiamplitude=amp,phase_rad=phase)
        signal=amp*np.sin(2*np.pi*t/period+phase)
    elif kind=='dip':
        period,depth=rng.uniform(2.5,10.),rng.uniform(.02,.10)
        steps=np.diff(t)
        nearby=steps[steps<=MAX_CADENCE_HOURS]
        if not len(nearby):
            return None
        frames=int(rng.integers(6,16)); duration=float(frames*np.median(nearby)); epoch=rng.uniform(0,period)
        truth=dict(period_h=period,depth=depth,frames=frames,epoch_h=epoch,duration_h=duration)
        signal=np.where(eclipse_mask(t,period,epoch,duration),-depth,0.)
    else:
        amp,width=rng.uniform(.05,.30),rng.uniform(.3,2.5)
        th,vh=t[arms==1],v[arms==1]
        blocks=[g[1:-1] for g in continuous_groups(th,vh,np.ones(len(th),bool)) if len(g)>=4]
        if not blocks:
            return None
        peak=float(th[rng.choice(np.concatenate(blocks))])
        truth=dict(amplitude=amp,fwhm_h=width,peak_h=peak)
        signal=amp*fred(t,peak,width/FRED_FWHM)
    return (signal,truth) if coverage(t,v,arms,kind,truth) else None


def design(archive,candidates,rng):
    used=set()
    injections=[]
    # Condition the draws on the timestamps and masks before measuring recovery.
    # Assign eclipses first because both halves must sample a dip.
    for kind in ('dip','periodic','flare'):
        accepted=0
        for idx in rng.permutation(candidates):
            if idx in used:
                continue
            t,v,_,arms=archive.curve(idx)
            for _ in range(64):
                injection=draw(t,v,arms,kind,rng)
                if injection is not None:
                    signal,truth=injection
                    injections.append((idx,kind,signal,truth))
                    used.add(idx)
                    accepted+=1
                    break
            if accepted==50:
                break
        if accepted!=50:
            raise ValueError(f'Only {accepted}/50 distinct quiet hosts support the frozen {kind} coverage requirements')
    assert len(used)==150
    return injections
