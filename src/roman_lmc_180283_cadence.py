"""Compare companion limits at matched WFI08 sampling on stored WFI09 data."""
from pathlib import Path
import shutil
import numpy as np
import audit
from progress import progress_run
from roman_verification_archive import checked,dump,rows,sha

PARENT = Path('outputs/roman-180283-verification/20261213T232155Z/input')
OUT = Path('/work/results')
PERIOD = 1.6844813076960223


def measured(rows_, probes, times):
    records = [dict(r, **{k: float(r[k]) for k in ('rate','error','response','target_rate','xy_x','xy_y')},
                    core_saturated=r['core_saturated']=='True') for r in rows_]
    injections = [{k:float(r[k]) for k in ('frozen_response','reclipped_response')} for r in probes]
    return audit.upper_limit(records,injections,times,PERIOD)


def nearest_template(source, template, origin):
    wanted=origin+template
    right=np.clip(np.searchsorted(source,wanted),0,len(source)-1)
    left=np.maximum(right-1,0)
    idx=np.where(abs(source[right]-wanted)<abs(source[left]-wanted),right,left)
    qualified=abs(source[idx]-wanted)<=1.25/60
    return np.unique(idx[qualified])


def run(log):
    time={r['visit']:(float(r['bjd_tdb'])-2461374.5)*24
          for r in rows(checked(audit.REVIEW,'clock.csv'))}
    visits=rows(checked(PARENT,'neighbor_wing_timeseries.csv'))
    injection=rows(checked(PARENT,'native_transfer_probes.csv'))
    all_windows=[]
    summary=[]
    for n in audit.NEIGHBORS:
        for idx in ('0','1'):
            def select(records,detector):
                return [r for r in records if (r['detector'],r['neighbor'],r['split'])==(detector,n,idx)]
            a,b=(sorted(select(visits,d),key=lambda r:time[r['visit']]) for d in audit.BANDS)
            pa,pb=(select(injection,d) for d in audit.BANDS)
            full_08=measured(a,pa,time)
            full_09=measured(b,pb,time)
            src=np.array([time[r['visit']] for r in b])
            t=np.array([time[r['visit']] for r in a])
            t-=t.min()
            for start in np.arange(src.min(),src.max()-t.max()+1e-6,1.):
                ids=nearest_template(src,t,start)
                if len(ids)<100:
                    continue
                use=[b[j] for j in ids]
                within=[p for p in pb if start<=time[p['visit']]<=start+t.max()]
                fit=measured(use,within,time)
                if fit is None:
                    continue
                all_windows.append(dict(neighbor=n,psf=int(idx),start_bjd_tdb=2461374.5+start/24,
                        visits=len(use),span_hr=float(np.ptp(src[ids])),upper_pp=fit['neighbor_95pct_ul_pp']))
            limits=[r['upper_pp'] for r in all_windows if r['neighbor']==n and r['psf']==int(idx)]
            summary.append(dict(neighbor=n,psf=int(idx),
                wfi08_visits=len(a),wfi08_span_hr=float(t.max()),wfi08_upper_pp=full_08['neighbor_95pct_ul_pp'],
                wfi09_visits=len(b),wfi09_upper_pp=full_09['neighbor_95pct_ul_pp'],
                matched_windows=len(limits),wfi09_matched_median_pp=float(np.median(limits)),
                wfi09_matched_min_pp=min(limits),wfi09_matched_max_pp=max(limits)))
    audit.write_csv(OUT/'matched_windows.csv',all_windows)
    dump(OUT/'cadence_comparison.json',dict(period_hr=PERIOD,
        definition='Place the actual WFI08 relative timestamps on the earlier-to-later WFI09 epoch, '
                   'one-hour steps. Match nearest WFI09 samples within 1.25 minutes, deduplicate, and '
                   'require 100 distinct samples. Overlapping windows are a sensitivity test.',
        source_hashes=dict(audit.archive.seen),results=summary))
    log('wfi08_cadence_on_wfi09','succeeded',windows=len(all_windows),results=summary)


if __name__=='__main__':
    OUT.mkdir()
    with progress_run(OUT/'progress.sqlite3','Roman-WFI08-WFI09-cadence-match') as log:
        run(log)
    shutil.copyfile(__file__,OUT/Path(__file__).name)
    (OUT/'SHA256SUMS').write_text(''.join(f'{sha(p)}  {p.name}\n' for p in sorted(OUT.iterdir()) if p.is_file()))
