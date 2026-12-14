"""Explain the strict history failures from native Roman pixels and DQ."""
from collections import Counter
import numpy as np
from roman_datamodels import dqflags


def explain(data, histories, pairs):
    index = {v: i for i, v in enumerate(data['visit'])}
    yy, xx = np.indices(data['data'].shape[1:])
    names = {int(bit): member for member, bit in dqflags.pixel.__members__.items() if int(bit) and int(bit).bit_count()==1}
    causes = Counter()
    pixels = Counter()
    distinct = set()
    failed = []
    science_by_cause = {}
    prior_by_cause = {}
    for row in pairs:
        i, j = (index[row[k]] for k in ('science_visit','prior_visit'))
        if row['verified']=='True':
            continue
        x0,y0=data['xy'][i]
        footprint=np.hypot(xx-x0,yy-y0)<=3
        x,y=xx[footprint]+data['origin'][i,0],yy[footprint]+data['origin'][i,1]
        a,b=x-data['origin'][j,0],y-data['origin'][j,1]
        ok=(a>=0)&(b>=0)&(a<xx.shape[1])&(b<xx.shape[0])&(x>=0)&(y>=0)&(x<4088)&(y<4088)
        if not ok.all():
            cause=['outside_native_support']
            invalid_count=int((~ok).sum())
        else:
            dq=data['dq'][j,b,a]
            sci=data['data'][j,b,a]
            err=data['err'][j,b,a]
            known=(dq&(int(dqflags.pixel.SATURATED)|int(dqflags.pixel.PERSISTENCE)))!=0
            invalid=~known & ((dq!=0)|~np.isfinite(sci)|~np.isfinite(err)|(err<=0))
            assert invalid.any() and len(x)==int(row['fixed_pixels'])
            cause=[name for bit,name in names.items() if np.any(invalid&((dq&bit)!=0))]
            unnamed=~np.bitwise_or.reduce(np.array(list(names),dtype=np.uint32))
            if np.any(invalid&((dq&unnamed)!=0)): cause.append('other_DQ')
            if np.any(invalid&~np.isfinite(sci)): cause.append('nonfinite_SCI')
            if np.any(invalid&(~np.isfinite(err)|(err<=0))): cause.append('invalid_ERR')
            invalid_count=int(invalid.sum())
            for px,py in zip(x[invalid],y[invalid],strict=True):
                pixels[int(px),int(py)]+=1
                distinct.add((row['prior_visit'],int(px),int(py)))
        causes.update(cause)
        for label in cause:
            science_by_cause.setdefault(label,set()).add(row['science_visit'])
            prior_by_cause.setdefault(label,set()).add(row['prior_visit'])
        failed.append(dict(detector=row['detector'],science_visit=row['science_visit'],
            prior_visit=row['prior_visit'],lag_min=row['lag_min'],invalid_pixels=invalid_count,
            causes='|'.join(cause)))
    current=[]
    for i in range(len(data['visit'])):
        x,y=data['xy'][i]
        core=np.hypot(xx-x,yy-y)<=3.
        jump=(data['dq'][i][core]&int(dqflags.pixel.JUMP_DET))!=0
        current.append((bool(data['used'][i]),bool(jump.any())))
    tracks=np.asarray(data['origin'])+np.asarray(data['xy'])
    out=dict(failed_pairs=len(failed),causes=dict(causes),prior_visits_by_cause={k:len(v) for k,v in prior_by_cause.items()},
             science_visits_by_cause={k:len(v) for k,v in science_by_cause.items()},
             unique_bad_detector_pixels=len(pixels),unique_bad_exposure_pixels=len(distinct),
             repeated_fixed_pixels=[dict(x=x,y=y,pair_count=n) for (x,y),n in pixels.most_common(12)],
             failed_pairs_with_single_bad_pixel=sum(r['invalid_pixels']==1 for r in failed),
             no_scheduled_predecessor=sum(int(r['expected'])==0 for r in histories),
             science_visits=len(histories),science_with_full_clean_history=sum(r['clean_30min']=='True' for r in histories),
             all_visits_with_current_core_jump=sum(j for _,j in current),
             approved_science_with_current_core_jump=sum(u and j for u,j in current),
             excluded_visits_with_current_core_jump=sum(not u and j for u,j in current),
             native_center_track_min_px=np.min(tracks,axis=0).tolist(),
             native_center_track_max_px=np.max(tracks,axis=0).tolist())
    assert len(failed)==sum(r['verified']=='False' for r in pairs)
    return out,failed
