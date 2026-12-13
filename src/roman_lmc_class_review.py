"""Independent-visit and catalog checks for a blind stellar screen."""
import csv
import json
from pathlib import Path

import numpy as np
from astropy.timeseries import BoxLeastSquares

from roman_lmc_class_io import write_json
from roman_lmc_confirmation import (archived, calibrated_curves, dataset_clock, independent_difference,
                                    read_independent, read_patch)
from roman_lmc_confirmation_stats import excess_test, good_flux, period_scan, periodic_test
from roman_lmc_discovery_pixels import save_npz
from roman_lmc_class_long import binary_metrics, extra_visits, permutation
from roman_lmc_stellar_search import METADATA, EVIDENCE, PREVIOUS, DATA, OUT
from roman_lmc_class_io import csv_output

FIELDS = ('wfi09-holdout','wfi09-development','wfi01-cadence','wfi09-fresh')


def load(file):
    return json.loads((OUT/file).read_text())


def supported(r):
    return all(r[m]['status']=='target_supported' for m in ('fitted','truth'))


def shortlist():
    for f in FIELDS:
        rows = load(f'pixels-{f}.json')
        for r in rows:
            if supported(r) or (r['kind']=='periodic' and r['score']>=6.) or (r['kind']=='periodic' and r['score']>=4. and r['period']<2.7) or (
                    r['kind']=='flare' and r['score']>=4.5) or (
                    r['kind']=='dip' and r.get('includes_dip') and sum(x>=3 for x in r['box_events'])>=2):
                yield r


def repeat(record):
    # Limit disjoint WFI09 checks to ranked coherent peaks inside the search grid.
    clock=dataset_clock(METADATA)
    contexts={}
    pool=list(shortlist())
    for field in FIELDS:
        if not field.startswith('wfi09'):
            continue
        leads = [r for r in pool if r['field']==field and r['kind']=='periodic' and r['period']<2.7
                 and r['score']>=4.]
        if not leads:
            continue
        ctx=read_patch(PREVIOUS,EVIDENCE,field,leads)
        # Apply fixed WCS scenes only at the selected discovery positions.
        contexts[field]=ctx
        record('repeat_targets','succeeded',field=field,ids=[r['source'] for r in leads])
    if not contexts:
        raise ValueError('No period leads')
    read_independent(contexts,DATA,clock,record)
    records=[]
    for field,ctx in contexts.items():
        visits,epochs,t,blocks,flux,err,factor,index=calibrated_curves(ctx,clock,record)
        assert not ctx['discovery_visits'].intersection(visits)
        save_npz(OUT/f'repeat-{field}.npz',visit=visits,t=t,blocks=blocks,y=flux,error=err,source=ctx['stars'])
        for r in ctx['leads']:
            j=r['source']
            col=index[j]
            y,e=flux[:,col],err[:,col]
            good=good_flux(y,e)
            controls=[index[k] for k in r['controls']]
            excess=excess_test(y,e,blocks,flux[:,controls].T,err[:,controls].T)
            spec=period_scan(t,e,blocks,good,r['period'],np.ptp(ctx['v']['time']))
            periodic=periodic_test(spec,y,t,blocks,.05/len(pool),excess.get('comparison_reduced_chi2',1.),j,r['period'])
            delta,image,block=independent_difference(ctx,j,epochs,blocks,y,good,factor[:,col])
            if image is not None:
                save_npz(OUT/f'{field}-{j}-repeat.npz',**image)
            result=dict(field=field,source=j,usable=int(good.sum()),period=r['period'],periodic=periodic,
                        excess=excess,localization=delta)
            records.append(result)
            print(field,j,result['usable'],periodic.get('lobe_p_value'),excess.get('p_value'),delta['status'])
            record('independent_test','succeeded',**result)
    write_json(OUT/'repeat.json',records)


def catalog(record):
    from roman_lmc_repeat_catalogs import tap_query, GAIA, OGLE, SIMBAD
    import requests
    rows=list(shortlist())
    for r in load('long.json'):
        if r['kind']=='periodic' or (r['kind']=='dip' and (r['score']>=4 or sum(x>3 for x in r.get('box_events',[]))>=2)) or (r['kind']=='flare' and (r['score']>=3.5 or r['field']=='WFI09')):
            rows.append(r)
    leads={(r['field'],r['source']):dict(patch=r['field'],source=r['source'],ra_deg=r['ra'],dec_deg=r['dec']) for r in rows}
    leads=list(leads.values())
    receipts=OUT/'receipts'
    receipts.mkdir(exist_ok=True)
    output={}
    for i in range(0,len(leads),9):
        folder=receipts/str(i)
        folder.mkdir(exist_ok=True)
        batch=leads[i:i+9]
        for name,url in [('gaia_dr3',GAIA),('ogle_ocs',OGLE),('simbad',SIMBAD[0])]:
            try:
                answer=tap_query(name,url,folder,batch)
                for k,v in answer.items():
                    output.setdefault(k,{})[name]=v
                record('catalog_batch','succeeded',catalog=name,batch=i,queries=len(batch),
                       hits=sum(len(v) for v in answer.values()))
                print(name,i,len(batch),sum(len(v) for v in answer.values()))
            except (requests.RequestException, ValueError, KeyError) as error:
                record('catalog_unavailable','succeeded',catalog=name,batch=i,reason=str(error)[:130])
                print(name,i,'unavailable',str(error)[:80])
        write_json(OUT/'cones.json',output)


def screen_curves(field,rows,extended,curves):
    path=OUT/(('long-' if extended else '')+field+'.npz')
    with np.load(path) as f:
        y,t,s,n,vis = [f[k] for k in ('y','t','source','noise','visit')]
    signals=np.clip(np.nan_to_num(y/n),-6,6)
    norm=np.linalg.norm(signals,axis=0)
    signals/=np.maximum(1e-5,norm)
    for r in rows:
        i=r['i']
        assert s[i]==r['source']
        correlations=signals[:,i]@signals
        correlations[i]=0
        r.update(peer_r=float(max(abs(correlations))),peer=int(s[np.argmax(abs(correlations))]),
                 correlated_peers=int((abs(correlations)>.5).sum()))
        if r['kind']=='dip' and r.get('box_h'):
            valid=np.isfinite(y[:,i])
            period=r['box_h']
            bls=BoxLeastSquares(t[valid],np.clip(y[valid,i]/n[i],-8,8))
            fit=bls.power([period],[r['box_min']/60],objective='snr',oversample=5)
            epoch=float(fit.transit_time[0])
            r.update(epoch=epoch,**binary_metrics(t,y[:,i],period,epoch,r['box_min']/60))
        if r['kind']=='periodic' and not extended:
            test=(t>20) if field=='wfi01-cadence' else (np.floor((t-t[0])/.21).astype(int)%2)==1
            test &= np.isfinite(y[:,i])
            phase=2*np.pi*t[test]/r['period']
            free=field=='wfi01-cadence'
            design=np.column_stack([np.cos(phase),np.sin(phase)]) if free else np.cos(phase-r['phi'])[:,None]
            r['p']=permutation(t[test],y[test,i],design,r['source'],fixed=not free)
        if r['kind']=='flare':
            core=y[r['start']:r['end'],i]
            r['core_percent']=[float(x*100) if np.isfinite(x) else None for x in core]
        key=field,r['source']
        if key not in curves:
            curves[key]=[dict(field=field,source=r['source'],visit=v,time_hours=float(a),relative_flux=float(b))
                         for v,a,b in zip(vis,t,y[:,i]) if np.isfinite(b)]


def review(record):
    from roman_lmc_discovery_search import catalog_matches
    from roman_lmc_class_search import LONG
    rows=list(shortlist())
    extra=load('long.json')
    witness=extra_visits(extra)
    write_json(OUT/'alternate_visits.json',witness)
    rows += [r for r in extra if r['kind']=='periodic' or (r['kind']=='dip' and (
             r['score']>=4. or sum(d>=3 for d in r.get('box_events',[]))>=2)) or (
             r['kind']=='flare' and (r['score']>=3.5 or r['field']=='WFI09'))]
    cached,curves={},{}
    for f in (*FIELDS,*LONG):
        group=[r for r in rows if r['field']==f]
        if not group:
            continue
        screen_curves(f,group,f in LONG,curves)
        unique = {r['source']:dict(source=r['source'],ra_deg=r['ra'],dec_deg=r['dec']) for r in group}
        cached[f]=catalog_matches(list(unique.values()),EVIDENCE,f,reuse_cones=True)
        record('cached_catalog','succeeded',field=f,sources=len(unique))
    csv_output(OUT/'light_curves.csv',(row for series in curves.values() for row in series),
               fields=['field','source','visit','time_hours','relative_flux'])
    cones=load('cones.json') if (OUT/'cones.json').exists() else {}
    for r in rows:
        r['cached']=cached[r['field']][r['source']]
        r['direct']=cones.get(f"{r['field']}-{r['source']}",{})
    write_json(OUT/'review.json',rows)
    fields=['field','source','kind','ra','dec','count','score','period','amp','amp2','train','test','p','visit',
            'relative_peak','relative_mean','box_h','box_min','primary','secondary','box_adv','odd_even_gain',
            'peer_r','peer','correlated_peers','flagged','common','localization','other_psf','catalog_hits']
    def compact(r):
        return {k:r.get(k) for k in fields}|dict(localization=r.get('fitted',{}).get('status'),
            other_psf=r.get('truth',{}).get('status'),catalog_hits='|'.join(str(m['identifier'])
            for m in r['cached']['matches'] if m['variable_catalog']))
    csv_output(OUT/'review.csv',map(compact,rows),fields=fields)
    record('review_export','succeeded',rows=len(rows),distinct=len(set((r['field'],r['source']) for r in rows)))
