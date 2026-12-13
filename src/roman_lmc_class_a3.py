"""Sprint A3 flare veto and eclipse proposals with the unchanged A2 period scorer."""
from collections import defaultdict
import json
from pathlib import Path

import numpy as np

from roman_lmc_class_a2 import (
    FLOOR, FLARE_HALF_WIDTHS, adjacent_scatter, binned_scatter, continuous_groups,
    periodic_holdout, periodic_scan,
)
from roman_lmc_class_scoring import eclipse_boxes, eclipse_holdout, mad, model_view
from roman_lmc_confirmation import archived


A2_ARCHIVE = Path('/repo/outputs/roman-lmc-class-search/20261213T174013Z')
DISCOVERY_BOX_WIDTHS = tuple(range(5, 16))


def discovery(t, visits, y, arms):
    view = model_view(t, visits, y, arms)
    train = view['train_mask']
    td, vd, yd = (view[k][train] for k in ('t', 'visits', 'centered'))
    diff = adjacent_scatter(td, yd)
    periodic = periodic_scan(td, yd, diff) if diff is not None else None
    boxes = eclipse_boxes(td, vd, yd/max(diff,FLOOR), widths=DISCOVERY_BOX_WIDTHS) if diff is not None else []
    return dict(status='scored',train=periodic,discovery_boxes=boxes,noise=dict(sigma_diff=diff))


def blocks(t):
    return np.split(np.arange(len(t)), np.flatnonzero(np.diff(t)>.5)+1)


def quiet_noise(t, flux, peak_index, fwhm):
    distance = abs(t-t[peak_index])
    count = min(int(np.count_nonzero(distance<=1.5*fwhm)), int(.35*len(t)))
    quiet = np.ones(len(t),dtype=bool)
    quiet[np.argsort(distance,kind='stable')[:count]] = False
    use_tail = quiet.sum()<12
    if use_tail:
        quiet[:] = False
        quiet[np.argsort(flux,kind='stable')[:int(.70*len(t))]] = True
    if quiet.sum()<3:
        return None
    q = flux[quiet]
    scatter = binned_scatter(t[quiet],q)
    scale = mad(q)
    if scatter is None or scale<=0:
        return None
    return float(np.median(q)),scale,scatter[0],count,int(quiet.sum()),use_tail


def common_flags(positive, negative, totals):
    return np.stack(((positive>=3)|(positive>.02*totals),
                     (negative>=3)|(negative>.02*totals)))


class Ensemble:
    """Count eligible unmodified stars once per actual detector and visit."""

    def __init__(self, archive):
        self.archive = archive
        self.detectors, self.field_codes = np.unique(
            [f.split('-')[0].upper() for f in archive.arrays['fields']],return_inverse=True)
        shape = (len(self.detectors),len(archive.arrays['visits']))
        counts = np.zeros((3,*shape),dtype=np.int32)
        for i in archive.eligible():
            t,v,y,_ = archive.curve(i)
            codes = self.codes(i)
            for block in blocks(t):
                values = y[block]
                residual = values-np.median(values)
                threshold = 2.5*max(FLOOR,mad(values))
                key = (codes[block],v[block])
                np.add.at(counts[0],key,1)
                np.add.at(counts[1],key,residual>threshold)
                np.add.at(counts[2],key,residual<-threshold)
        self.counts = counts
        self.flags = common_flags(*counts[[1,2,0]])

    def codes(self,index):
        return self.field_codes[self.archive.arrays['field'][self.archive.geometry(index)]]

    def audit(self):
        a = self.archive
        events = defaultdict(list)
        prior = json.loads(archived(A2_ARCHIVE/'holdout_scores.json').read_text())
        for r in prior:
            for sign,name in enumerate(('flare','reverse')):
                if not (x:=r[name]):
                    continue
                _,v,_,arm = a.curve(r['index'])
                i = np.flatnonzero(arm==1)[x['peak_index']]
                d,j = self.codes(r['index'])[i],v[i]
                events[j].append(dict(uid=r['star_uid'],detector=str(self.detectors[d]),sign=name,
                                      flagged=bool(self.flags[sign,d,j]),
                                      peers=int(self.counts[sign+1,d,j]),support=int(self.counts[0,d,j])))
        shared = {str(a.arrays['visits'][j]): rows for j,rows in sorted(events.items())
                  if len({r['uid'] for r in rows})>1}
        assert len(shared)==10, 'A2 trigger-to-visit parity changed'
        # A single-star injection cannot modify this unmodified, frozen ensemble.
        assert not common_flags(np.array([1]),np.array([0]),np.array([100])).any()
        assert common_flags(np.array([3]),np.array([0]),np.array([1000]))[0,0]
        assert common_flags(np.array([0]),np.array([1]),np.array([30]))[1,0]
        return dict(shared=shared,flagged_visits=sum(any(r['flagged'] for r in v) for v in shared.values()),
                    all_associated_peaks_flagged=all(r['flagged'] for v in shared.values() for r in v),
                    flagged_detector_visits={str(d): self.flags[:,i].sum(axis=1).tolist()
                                             for i,d in enumerate(self.detectors)},
                    detector_visits={str(d):int(np.count_nonzero(self.counts[0,i])) for i,d in enumerate(self.detectors)},
                    single_injection_contributes_to_ensemble=False)


def flare_screen(t,visits,flux,flags):
    best = dict(pre_asymmetry=None,pre_common_mode=None,post_common_mode=None)
    for block in blocks(t):
        if len(block)<4:
            continue
        tb,vb,yb = t[block],visits[block],flux[block]
        maxima = np.flatnonzero((yb[1:-1]>=yb[:-2])&(yb[1:-1]>=yb[2:]))+1
        for peak in maxima[yb[maxima]>np.median(yb)]:
            distance = abs(tb-tb[peak])
            for half_width in FLARE_HALF_WIDTHS:
                near = distance<=half_width
                if near.sum()<4:
                    continue
                noise = quiet_noise(tb,yb,peak,2*half_width)
                if noise is None:
                    continue
                center,sigma,scatter,removed,nquiet,tail = noise
                excess = yb-center
                if excess[peak]<=max(4.5*sigma,3*scatter):
                    continue
                for group in continuous_groups(tb,vb,near&(excess>2.5*sigma)):
                    if len(group)<4 or peak not in group:
                        continue
                    lofo = float(np.partition(excess[group]/sigma,-2)[-2])
                    if lofo<=4.5:
                        continue
                    first,last = group[0],group[-1]
                    rise,fall = tb[peak]-tb[first],tb[last]-tb[peak]
                    asym = (fall-rise)/(fall+rise)
                    k = block[peak]
                    event = dict(start=int(block[first]),stop=int(block[last]+1),peak_index=int(k),
                                 peak_time=float(t[k]),peak_snr=float(excess[peak]/sigma),
                                 lofo_peak_snr=lofo,score=lofo,passed=True,contiguous_frames=len(group),
                                 sigma_quiet=sigma,quiet_binned_scatter=scatter,window_half_width_h=half_width,
                                 quiet_estimator='lower_signed_70pct' if tail else 'bounded_window',
                                 quiet_points=nquiet,exclusion_points=removed,
                                 rise_fall_asymmetry=float(asym),common_mode_glitch_visit=bool(flags[k]))
                    stages=['pre_asymmetry']
                    if asym>.05:
                        stages.append('pre_common_mode')
                        if not flags[k]:
                            stages.append('post_common_mode')
                    for stage in stages:
                        if best[stage] is None or lofo>best[stage]['score']:
                            best[stage]=event
    return best


def evaluate(t, visits, y, arms, scanned, flags, *, flare_scorer=flare_screen):
    view = model_view(t,visits,y,arms)
    train,held = view['train_mask'],view['holdout_mask']
    td,yd = view['t'][train],view['centered'][train]
    th,vh,yh = (view[k][held] for k in ('t','visits','centered'))
    model = scanned['train']
    periodic = periodic_holdout(th,yh,model,th[0]-td[-1]>24.) if model else None
    diff = scanned['noise']['sigma_diff']
    dip = None
    if scanned['discovery_boxes'] and diff is not None:
        n = max(diff,FLOOR)
        dip = eclipse_holdout(scanned['discovery_boxes'],eclipse_boxes(th,vh,yh/n),yd/n)
    flare,reverse = [flare_scorer(th,vh,sign*yh,flags[i]) for i,sign in enumerate((1,-1))]
    return dict(status='scored',periodic=periodic,dip=dip,flare=flare['post_common_mode'],
                reverse=reverse['post_common_mode'],noise=scanned['noise'],
                flare_stages=flare,reverse_stages=reverse)
