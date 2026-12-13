"""Build the release tables and a portable diagnostic plot for the selected light curves."""
from collections import Counter

import numpy as np
from scipy.spatial import cKDTree
from roman_lmc_class_io import write_json, save_bytes, csv_output
from roman_lmc_class_review import FIELDS, load, supported
from roman_lmc_stellar_search import OUT


def fold_plot():
    panels=[('WFI05',83636),('WFI09',180283),('wfi09-holdout',7613),('WFI04',58529),
            ('WFI02',63244),('wfi01-cadence',2187)]
    shapes={(r['field'],r['source']):r for r in load('shapes.json')}
    svg=['<svg width="1080" height="1080" viewBox="0 0 1080 1080" xmlns="http://www.w3.org/2000/svg" role="img">',
         '<title>Roman LMC phase-folded light curves for six exploratory leads</title>',
         '<rect width="1080" height="1080" fill="#f6f8fb"/>',
         '<g font-family="Arial,sans-serif" fill="#182d45">',
         '<text x="43" y="50" font-size="28" font-weight="bold">Roman LMC  /  Six periodic leads</text>',
         '<text x="44" y="83" font-size="17">F146 relative flux (%) by phase. Each dot is a visit. Orange marks show bin medians.</text>']
    for j,(field,source) in enumerate(panels):
        doubled=j>=4
        p=shapes[field,source]['period']*(2 if doubled else 1)
        name=('long-' if field.startswith('W') else '')+field
        with np.load(OUT/(name+'.npz')) as a:
            v=a['y'][:,list(a['source']).index(source)]*100
            mask=np.isfinite(v)
            v=v[mask]
            phase=a['t'][mask]/p%1
        bound=max(.1,np.ceil(np.max(abs(v))*10)/10)
        x,y=105+515*(j%2),189+293*(j//2)
        svg.extend([f'<rect x="{x-75}" y="{y-77}" width="505" height="282" fill="white" rx="8"/>',
                    f'<text x="{x-55}" y="{y-45}" font-weight="bold" font-size="18">{field}  /  {source}</text>',
                    f'<text x="{x-55}" y="{y-21}" font-size="15">{"Double period" if doubled else "Trial period"} {p:.3f} h  ·  {len(v)} visits</text>'])
        for k in range(3):
            top=y+82*k
            svg.append(f'<path d="M{x} {top} h395" stroke="#d5deea"/>')
            svg.append(f'<text text-anchor="end" x="{x-8}" y="{top+4}" font-size="13">{bound*(1-k):g}</text>')
        for k in range(5):
            svg.append(f'<text text-anchor="middle" x="{x+395*k/4}" y="{y+187}" font-size="13">{k/4:.2f}</text>')
        for a,b in zip(phase,v):
            svg.append(f'<circle cx="{x+395*a:.2f}" cy="{y+82-82*b/bound:.2f}" r="2.4" fill="#125b91" opacity=".49"/>')
        for k in range(16):
            m=v[(phase*16).astype(int)==k]
            if len(m)>=3:
                svg.append(f'<path d="M{x+395*(k+.12)/16:.1f} {y+82-82*np.median(m)/bound:.2f} h18" stroke="#c04817" stroke-width="4"/>')
    svg+=['<text x="43" y="1025" font-size="16">The bottom row tests alternating minima. Phase zero is the first scheduled visit of each sequence.</text>',
          '<text x="43" y="1051" font-size="16">Panels use separate flux scales. Time gaps can shift the apparent phase, especially for WFI01.</text></g></svg>']
    save_bytes(OUT/'phase_folds.svg',('\n'.join(svg)+'\n').encode())


def report(record):
    from roman_lmc_class_search import LONG
    fields=[*FIELDS,*LONG]
    counts=[load(f'{field}.json')['stats'] for field in fields]
    events=[r for field in FIELDS for r in load(f'pixels-{field}.json')]
    rows=load('review.json')
    cones=load('cones.json')
    checks=load('vsx.json') if (OUT/'vsx.json').exists() else {}
    checked={}
    for r in rows:
        name=f"{r['field']}-{r['source']}"
        if name in checked:
            continue
        direct=cones.get(name,{})
        hits=[str(item['identifier']) for item in r['cached']['matches'] if item['variable_catalog']]
        online={}
        for catalog, matches in direct.items():
            text=[]
            for hit in matches:
                c=hit['columns']
                label=c.get('source_id') or c.get('main_id') or c.get('object_id') or '?'
                if catalog=='gaia_dr3':
                    label+=' '+(c.get('phot_variable_flag') or 'unknown')
                text.append(f"{label} ({hit['separation_arcsec']:.3f} arcsec)")
            online[catalog]=' | '.join(text) or 'no match'
        vsx=checks.get(name,{})
        status=vsx.get('status','not checked')
        if status=='queried':
            status=' | '.join(str(v.get('Name',v)) for v in vsx['matches']) or 'no match'
        checked[name]=dict(vsx=status,name=name,ra_deg=r['ra'],dec_deg=r['dec'],cached_variable_hits=' | '.join(hits),
                           **{k:online.get(k,'unavailable') for k in ('gaia_dr3','ogle_ocs','simbad')})
    csv_output(OUT/'catalog.csv',list(checked.values()),fields=list(next(iter(checked.values()))))
    stats=dict(counts=counts,**{key:sum(s[key] for s in counts) for key in ('stars','usable','measurements')},
          patch_screens={key:[sum(s[key][i] for s in counts[:4]) for i in range(3)] for key in ('flare','reverse','dip','bump','periodic')},
          pixels=dict(tested=dict(Counter(r['kind'] for r in events)),
                      both=dict(Counter(r['kind'] for r in events if supported(r)))),
          reviewed=len(rows),catalog_names=len(checked),queries={key:sum(key in c for c in cones.values()) for key in ('gaia_dr3','ogle_ocs','simbad')})
    sky=np.array([[v['ra_deg'],v['dec_deg']] for v in checked.values()])
    ra,de=np.radians(sky.T)
    xyz=np.column_stack([np.cos(de)*np.cos(ra),np.cos(de)*np.sin(ra),np.sin(de)])
    stats['pairs_within_half_arcsec']=sorted([list(p) for p in cKDTree(xyz).query_pairs(np.radians(.5/3600))])
    stats['duplicates']=[]
    keys=list(checked)
    for i,j in stats['pairs_within_half_arcsec']:
        sep=np.degrees(2*np.arcsin(np.linalg.norm(xyz[i]-xyz[j])/2))*3600
        stats['duplicates'].append(dict(a=keys[i],b=keys[j],arcsec=float(sep)))
    stats['vsx_queries']=sum(v['status']=='queried' for v in checks.values())
    if (OUT/'pulse_pixels.json').exists():
        sample=load('pulse_pixels.json')
        stats['long_pulses']={kind:dict(tested=sum(r['kind']==kind for r in sample),
              passed=sum(r['kind']==kind and r['support'] for r in sample)) for kind in ('flare','reverse')}
    for r in load('repeat.json'):
        assert r['source'] in [v['source'] for v in rows if v['field']==r['field']]
    write_json(OUT/'summary.json',stats)
    fold_plot()
    record('class_report','succeeded',**stats)
    print({k:v for k,v in stats.items() if k!='counts'})
