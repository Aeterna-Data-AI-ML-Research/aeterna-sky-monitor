"""Sensitivity to masked bright companions, independent of their PSF wings."""
import sqlite3
from contextlib import closing
from pathlib import Path
import numpy as np
from roman_lmc_pair_audit import O, archived, write_json, sha, save_bytes, progress_run, resource_log, leads
from roman_lmc_pair_checks import nuisance,unit,metric

root=Path('/audit')

def verified(name):
    with np.load(archived(root/(name+'.npz'))) as a: return {k:a[k] for k in a.files}

def run(record):
    output={}
    y,x=np.mgrid[-16:17,-16:17]
    for f,s,r,d in leads():
        for tag in ([f,'extra'] if f=='WFI09' else [f]):
            a=verified(tag)
            b=verified('fit-'+tag)
            assert np.array_equal(a['visit'],b['visit']) and int(a['source'][0])==s
            xy=b['xy']-16
            dq=a['dq'][:,0]
            data=a['data'][:,0]
            bad=(dq!=0)|~np.isfinite(data)|~np.isfinite(a['err'][:,0])|(a['err'][:,0]<=0)
            dx=x-xy[:,0,None,None]
            dy=y-xy[:,1,None,None]
            counts=[]
            for off in b['offsets'][1:3]:
                counts.append((bad&(np.hypot(dx-off[0],dy-off[1])<=2)).sum((1,2)))
            clean=b['clean']&~np.any(bad[:,15:18,15:18],axis=(1,2))&np.isfinite(b['ap'])
            if tag!='extra': clean &= np.arange(len(clean))>=219
            core=data[:,15:18,15:18]
            background=np.nanmedian(np.where(bad,np.nan,data),axis=(1,2))
            # Both bright WFI09 neighbors and the WFI05 EROS coordinate lie at negative x.
            # A fixed right column excludes all pixels at and to the left of the center.
            flux={'r3':b['ap'],'box3':core.sum((1,2))-9*background,
                  'away':core[:,:,2].sum(1)-3*background,'toward':core[:,:,0].sum(1)-3*background}
            t=b['t'][clean]
            pos=(a['origin'][:,0]+b['xy'])[clean]
            cols=np.c_[nuisance(b['xy'][clean]),pos-pos.mean(0),background[clean],
                       np.array(counts).T[clean]]
            z=b['flux'][clean,1:3]
            cols=np.c_[cols,(z-z.mean(0))/z.std(0)]
            # Side columns respond multiplicatively to pixel phase. Normalize by a
            # baseline with no time model, then residualize both data and template.
            result=dict(n=int(clean.sum()),nearby_clean=[int((clean&(v==0)).sum()) for v in counts],
                        both_neighbors_clean=int((clean&(counts[0]==0)&(counts[1]==0)).sum()))
            design=np.c_[np.ones(len(t)),cols]
            for k,v in flux.items():
                yy=v[clean]
                pred=design@np.linalg.lstsq(design,yy,rcond=None)[0]
                if pred.min()<=0: raise ValueError(k)
                score=metric(t,yy/pred-1,r['period'],unit(r,d),cols)
                result[k]=score
            print(tag,result['n'],result['nearby_clean'],result['both_neighbors_clean'],
                  [(k,round(result[k]['fixed_pct'],4),result[k]['null']['1'],result[k]['omit_hour_pct']) for k in flux])
            record('mask_stress','succeeded',name=tag,**result)
            output[tag]=result
    write_json(O/'stress.json',output)

if __name__=='__main__':
    with progress_run(O/'progress.sqlite3','pair-mask-stress') as record:
        record('primary','started',manifest=sha(root/'SHA256SUMS'),code=sha(Path(__file__)))
        with resource_log(O/'stress_resources.csv',working_set_guard=True) as resources:
            run(record)
        record('resources','succeeded',**resources)
    with closing(sqlite3.connect('file:/output/progress.sqlite3?mode=ro&immutable=1',uri=True)) as db:
        assert db.execute('PRAGMA integrity_check').fetchall()==[('ok',)]
    paths=('progress.sqlite3','stress_resources.csv','stress.json')
    save_bytes(O/'SHA256SUMS',''.join(sha(O/k)+'  '+k+'\n' for k in paths).encode())
