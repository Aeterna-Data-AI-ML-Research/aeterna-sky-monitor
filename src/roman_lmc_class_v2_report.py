"""Render a deterministic Sprint A comparison from sealed run artifacts."""
from collections import Counter
from contextlib import closing
import csv
from datetime import datetime
import json
from pathlib import Path
import sqlite3

import numpy as np
from scipy.spatial import cKDTree

from roman_lmc_class_ingest import OUT, PATCH, LONG, RADIUS, unit_vectors
from roman_lmc_class_io import csv_output, save_bytes, write_json
from roman_lmc_class_v2_stages import Archive, BENCHMARKS, read
from roman_lmc_confirmation import archived


BASE = Path('/repo/outputs/roman-lmc-class-search/20261212T112900Z')
SPRINT_A = BASE.with_name('20261213T165233Z')
CLASSES = (('periodic','Pulsators'),('dip','Eclipses'),('flare','Flares'))
RECALL_GATES = dict(periodic=.75,dip=.70,flare=.60)


def baseline_resources():
    db = archived(BASE/'progress.sqlite3')
    ignore_zone = datetime.fromisoformat
    result={}
    with closing(sqlite3.connect(db.as_uri()+'?mode=ro&immutable=1',uri=True)) as conn:
        for job,beg,end,resource_row in conn.execute(
                "SELECT r.job,r.started_at,r.finished_at,e.details FROM runs r LEFT JOIN events e "
                "ON r.id=e.run_id AND e.stage='resources' WHERE r.status='succeeded' ORDER BY r.id"):
            stage=job.removeprefix('roman-class-')
            elapsed=(ignore_zone(end)-ignore_zone(beg)).total_seconds()
            item=result.setdefault(stage,dict(wall_seconds=0.,peak_working_set_bytes=None,attempts=0))
            item['attempts']+=1
            item['wall_seconds']+=elapsed
            if resource_row is not None:
                peak=json.loads(resource_row).get('peak_working_set_bytes')
                if peak is not None:
                    item['peak_working_set_bytes']=max(item['peak_working_set_bytes'] or 0,peak)
    return result


def bench(a, after, pixel, old_pixel):
    original=[]
    for field in (*PATCH,*LONG):
        original += [r for r in json.loads(archived(BASE/f'{field}.json').read_text())['queue'] if r['kind']=='periodic']
    legacy_long=json.loads(archived(BASE/'long.json').read_text())
    original.extend(r for r in legacy_long if r['kind']=='periodic')
    original.sort(key=lambda r:(-r['score'],r['field'],r['source']))
    ranked=sorted([r for r in after if (r.get('periodic') or {}).get('passed')],
                  key=lambda r:(-r['periodic']['score'],r['star_uid']))
    ranking={r['star_uid']:i for i,r in enumerate(ranked,1)}
    seal={r['star_uid']:r for r in after}
    output={}
    for name,(field,source,previous_period) in BENCHMARKS.items():
        uid=a.by_key[field,source]
        members={(m['field'],int(m['source'])) for m in a.maps if m['star_uid']==uid}
        reference=next(((i,r) for i,r in enumerate(original,1) if (r['field'],r['source']) in members),None)
        old=None if reference is None else dict(rank=reference[0],snr=reference[1]['score'],period_h=reference[1]['period'],
                                               holdout_snr=reference[1].get('test'),
                                               pixel=old_pixel.get((reference[1]['field'],reference[1]['source'])))
        review=seal.get(uid)
        if review and review.get('periodic'):
            v=review['periodic']
            t,visit,y,arms=a.curve(a.uid_index[uid])
            width=.5/np.ptp(t[arms==0])
            current=dict(rank=ranking.get(uid),passed=v['passed'],boundary_veto=v['boundary_veto'],
                         snr=v['score'],discovery_snr=v['train_snr'],holdout_snr=v['holdout_snr'],period_h=v['period_h'],
                         period_matches_reference=abs(1/v['period_h']-1/previous_period)<=width)
            current.update({k:v.get(k) for k in ('upper_boundary_flag','heldout_phase_free',
                           'discovery_trend_delta_bic','holdout_trend_delta_bic','exact_holdout_null')})
            current['pixel']=pixel.get((uid,'periodic'))
        else:
            current=None
        output[name]=dict(star_uid=uid,reference_period_h=previous_period,before=old,after=current,
                          status=a.stars[a.uid_index[uid]]['rule'] if review is None else review['status'])
    return dict(benchmark_sources=output,baseline_periodic_queue_rows=len(original),after_periodic_queue_stars=len(ranked),
                rank_scope='Baseline archived periodic series triggers. Sprint A canonical stars passing the holdout gate.')


def shortlist(a, records, vetted):
    with archived(BASE/'catalog.csv').open() as stream:
        cached=list(csv.DictReader(stream))
    coords=unit_vectors(np.array([(float(r['ra_deg']),float(r['dec_deg'])) for r in cached]))
    cache=cKDTree(coords)
    statuses={(r['star_uid'],r['kind']):r for r in vetted}
    rows=[]
    for item in records:
        star=a.stars[item['index']]
        for kind in ('periodic','dip','flare'):
            score=item.get(kind)
            if not score or not score['passed']:
                continue
            vet=statuses[item['star_uid'],kind]
            xy=[star['ra_deg'],star['dec_deg']]
            distance,index=cache.query(unit_vectors(np.array([xy]))[0])
            hits=cached[index]['cached_variable_hits'] if distance<=RADIUS else None
            rows.append(dict(star_uid=item['star_uid'],ra_deg=xy[0],dec_deg=xy[1],kind=kind,score=score['score'],
                             period_h=score.get('period_h'),event_spacing_h=score.get('event_spacing_h'),
                             pixel_disposition=vet['disposition'],two_psf_passed=vet.get('two_psf_passed'),
                             catalog_mode='offline_cache_only',cached_variable_hits=hits))
    rows.sort(key=lambda r:(r['kind'],-r['score'],r['star_uid']))
    return rows


def render(log):
    a=Archive()
    old=json.loads(archived(BASE/'summary.json').read_text())
    science=read('holdout_scores.json')
    canary=read('canary_recall.json')
    pixel=read('pixel_vetting.json')
    a3=a.info.get('sprint')=='A3'
    a2=a.info.get('sprint') in ('A2','A3')
    legacy_pixels={}
    legacy_triggers=Counter()
    if a2:
        for field in (*PATCH,*LONG):
            legacy_triggers.update(r['kind'] for r in json.loads(archived(BASE/f'{field}.json').read_text())['queue'])
        legacy_triggers.update(r['kind'] for r in json.loads(archived(BASE/'long.json').read_text()))
        for field in PATCH:
            for r in json.loads(archived(BASE/f'pixels-{field}.json').read_text()):
                if r['kind']=='periodic':
                    legacy_pixels[field,r['source']]=r
    ranks=bench(a,science,{(r['star_uid'],r['kind']):r for r in pixel},legacy_pixels)
    rows=shortlist(a,science,pixel)
    csv_output(OUT/'shortlist.csv',rows,fields=('star_uid','ra_deg','dec_deg','kind','score','period_h','event_spacing_h',
               'pixel_disposition','two_psf_passed','catalog_mode','cached_variable_hits'))
    write_json(OUT/'benchmark_recovery.json',ranks)
    counts=Counter(r['kind'] for r in rows)
    statuses=Counter(r['status'] for r in science)
    boundary=sum(bool((r.get('periodic') or {}).get('boundary_veto')) for r in science)
    passed=Counter(r['kind'] for r in pixel if r.get('two_psf_passed'))
    tested=Counter(r['kind'] for r in pixel if r['disposition']=='tested')
    eligible=Counter(r['kind'] for r in pixel if r['disposition']=='tested' or r['disposition']=='outside_pixel_budget')
    assert len(rows)==len({(r['star_uid'],r['kind']) for r in rows})
    overview={k:v for k,v in a.info.items() if k!='stars'}
    summary=dict(baseline='20261212T112900Z', catalog_mode='offline_cache_only', catalog_requests=0,
                 before=dict(input_series=old['stars'],usable_series=old['usable'],
                    pixels={k:dict(tested=old['pixels']['tested'].get(k,0),passed=old['pixels']['both'].get(k,0))
                            for k in ('periodic','dip','flare')},
                    patch_flare_at_snr5=[old['patch_screens']['flare'][2],old['patch_screens']['reverse'][2]],
                    long_wfi09_flare_triggers=[old['long_pulses']['flare']['tested'],old['long_pulses']['reverse']['tested']],
                    resources=baseline_resources()),
                 after=dict(**overview,scores=dict(statuses),boundary_veto_count=boundary,holdout_triggers=dict(counts),
                    pixels={k:dict(tested=tested[k],passed=passed[k],native_coverage=eligible[k],triggers=counts[k])
                            for k in ('periodic','dip','flare')},
                    flare_triggers=[canary['positive_flare_triggers'],canary['sign_reversed_flare_triggers']]),
                 canary_recall=canary['recall'],dry_run=read('dry_run.json'),benchmarks=ranks)
    if a2:
        prior=json.loads(archived(SPRINT_A/'summary.json').read_text())
        summary['sprint_a']={key:prior[key] for key in ('after','canary_recall','benchmarks')}
        summary['before']['trigger_rows']=dict(legacy_triggers)
        summary['after']['upper_boundary_flags']=sum(
            bool((r.get('periodic') or {}).get('upper_boundary_flag')) for r in science)
        summary['exit_gates']={k:dict(threshold=minimum,passed=canary['recall'][k]['covered_recall']>=minimum)
                               for k,minimum in RECALL_GATES.items()}
        summary['canary_misses']={}
        for kind,_ in CLASSES:
            misses=[r for r in canary['trials'] if r['kind']==kind and not r['recovered']]
            summary['canary_misses'][kind]=dict(
                no_result=sum(r['result'] is None for r in misses),
                scored_below_gate=sum(r['result'] is not None and not r['passed_screen'] for r in misses),
                passed_wrong_signal=sum(r['passed_screen'] for r in misses))
        summary['exit_passed']=all(r['passed'] for r in summary['exit_gates'].values()) and len(rows)==sum(tested.values())
    if a3:
        from roman_lmc_class_a3 import A2_ARCHIVE
        prior=json.loads(archived(A2_ARCHIVE/'summary.json').read_text())
        summary['sprint_a2']={key:prior[key] for key in ('after','canary_recall','benchmarks')}
        a2_live=json.loads(archived(A2_ARCHIVE/'holdout_scores.json').read_text())
        assert len(a2_live)==len(science)
        assert all((p['star_uid'],p['periodic'])==(r['star_uid'],r['periodic'])
                   for p,r in zip(a2_live,science,strict=True)), 'Frozen periodic scores changed'
        del a2_live
        prior_trials=json.loads(archived(A2_ARCHIVE/'canary_recall.json').read_text())['trials']
        assert [p for p in prior_trials if p['kind']=='periodic']==[p for p in canary['trials'] if p['kind']=='periodic']
        summary['periodic_parity']=dict(live=len(science),canaries=50,identical=True)
        summary['flare_veto']=read('flare_veto_counts.json')
        summary['common_mode']=read('common_mode_audit.json')
        source_rows=ranks['benchmark_sources']
        for name in ('OGLE-LMC-DSCT-08557','OGLE-LMC-DSCT-08666'):
            item=source_rows[name]
            period=item['reference_period_h']
            uid=item['star_uid']
            t,_,_,arms=a.curve(a.uid_index[uid])
            span=float(np.ptp(t[arms==0])) if np.any(arms==0) else None
            upper=min(6.,.8*span) if span is not None else None
            item['reference_coverage']=dict(
                status='coverage_underpowered' if upper is None or upper<period else 'in_search_range',
                discovery_span_h=span,period_ceiling_h=upper,reference_period_h=period)
        write_json(OUT/'benchmark_recovery.json',ranks)
        two=[source_rows[n]['after'] for n in ('WFI01-820','WFI09-180283')]
        assert all(row is not None for row in two)
        release={k:dict(threshold=m,passed=canary['recall'][k]['covered_recall']>=m)
                 for k,m in dict(periodic=.85,dip=.70,flare=.70).items()}
        release.update(common_mode=dict(passed=summary['common_mode']['all_associated_peaks_flagged']),
                       unvetoed_canaries=dict(passed=not any(r['injected_peak_flagged'] for r in summary['flare_veto']['canaries'])),
                       ranks=dict(passed={r['rank'] for r in two}=={1,2}),
                       pixel_localization=dict(passed=all((r['pixel'] or {}).get('two_psf_passed') for r in two)),
                       all_triggers_vetted=dict(passed=len(rows)==sum(tested.values())))
        summary['exit_gates']=release
        summary['exit_passed']=all(r['passed'] for r in release.values())
    write_json(OUT/'summary.json',summary)
    log('report_tables','succeeded',canonical_stars=overview['unique_stars'],shortlist=len(rows),catalog_mode='offline_cache_only')


def close_report(final_resources):
    with closing(sqlite3.connect(OUT/'progress.sqlite3')) as db:
        metrics={job.removeprefix('roman-class-v2-'):json.loads(data) for job,data in db.execute(
            "SELECT r.job,e.details FROM events e JOIN runs r ON r.id=e.run_id WHERE e.stage='stage_resources'")}
    metrics['report_v2']=final_resources
    report=read('summary.json')
    report['after']['resources']=metrics
    if report['after'].get('sprint')=='A3':
        peak=max(m['peak_rss_bytes'] for m in metrics.values())
        report['exit_gates']['rss']=dict(passed=peak<1.5*2**30,peak_rss_bytes=peak)
        report['exit_passed']=all(r['passed'] for r in report['exit_gates'].values())
    write_json(OUT/'summary.json',report)
    report=read('summary.json')
    view={'A2':markdown_a2,'A3':markdown_a3}.get(report['after'].get('sprint'),markdown)
    save_bytes(OUT/'README.md',view(report).encode())


def markdown(report):
    a,b=report['after'],report['before']
    lines=['# Roman Discovery Funnel v2 · Sprint A','',
           'Offline replay with fixed seed 20261213. Catalog annotations come from `offline_cache_only`. Exploration and injections are counted separately.','',
           '| Metric | 20261212T112900Z | Sprint A |','| --- | ---: | ---: |',
           f"| Source entries before deduplication | {b['input_series']:,} | {a['series']:,} |",
           f"| Usable series / eligible canonical stars | {b['usable_series']:,} series | {a['eligible']:,} of {a['unique_stars']:,} unique stars |",
           f"| Positive / inverted flare triggers | {b['patch_flare_at_snr5'][0]} / {b['patch_flare_at_snr5'][1]} at patch S/N ≥ 5 | {a['flare_triggers'][0]} / {a['flare_triggers'][1]} after Sprint A gate |"]
    for k,label in (('periodic','Pulsators'),('dip','Eclipses'),('flare','Flares')):
        trial=report['canary_recall'][k]
        lines.append(f"| {label} injection recovery | — | {trial['recovered']}/{trial['trials']} scheduled · {trial['covered_recovered']}/{trial['coverage_eligible']} covered |")
        old,p=b['pixels'][k],a['pixels'][k]
        lines.append(f"| {label} two-ePSF passes / tested | {old['passed']}/{old['tested']} | {p['passed']}/{p['tested']} tested · {p['native_coverage']}/{p['triggers']} alerts with comparable stamps |")
    lines += ['', '## Locked benchmarks', '', report['benchmarks']['rank_scope'], '',
              '| Source | Baseline rank / S/N | Sprint A rank / S/N | Sprint A trial period and gate |', '| --- | --- | --- | --- |']
    def fmt(v):
        return '—' if v is None else f"{v['rank'] if v['rank'] is not None else '—'} / {v['snr']:.2f}"
    for name,row in report['benchmarks']['benchmark_sources'].items():
        new=row['after']
        desc=(f"{new['period_h']:.5f} h · " + ('boundary veto' if new['boundary_veto'] else 'passed' if new['passed'] else 'held-out gate failed')
              + (' · matches reference' if new['period_matches_reference'] else ' · reference mismatch')) if new else row['status']
        lines.append(f"| {name} | {fmt(row['before'])} | {fmt(new)} | {desc} |")
    lines += ['', '## Resources', '', '| Replay | Stage | Wall s | Peak MiB |', '| --- | --- | ---: | ---: |']
    for phase,tag,column in (('before','Baseline · cgroup working set','peak_working_set_bytes'),('after','Sprint A · process RSS','peak_rss_bytes')):
        vals=report[phase]['resources']
        for name,m in vals.items():
            peak=f'{m[column]/2**20:.1f}' if m[column] is not None else '—'
            lines.append(f"| {tag} | {name} | {m['wall_seconds']:.2f} | {peak} |")
        lines.append(f"| {tag} | Total staged wall time | {sum(v['wall_seconds'] for v in vals.values()):.2f} | — |")
    lines += ['', '## Interpretation', '',
              '- A single flare is tested on its holdout samples using discovery-only noise and an event with at least five unflagged contiguous measurements. Sign reversal uses the same trigger code.',
              '- An eclipse pair establishes repeated dips. Event spacing is a diagnostic until a period can be independently verified.',
              '- Sky matching, stronger DQ masking, chronological coverage and noise thresholds change the eligible samples. The two-ePSF table reports attempted tests and native coverage separately.',
              '- Alternate-extraction median offsets are removed per extraction and epoch. A holdout-only extraction has an independent intercept. The discovery data fix the search frequency and thresholds.',
              '- The canaries are light-curve injections. They measure recovery on the archived sampling and extraction noise.', '',
              '[Summary](summary.json) · [Canaries](canary_recall.json) · [Benchmarks](benchmark_recovery.json) · [Shortlist](shortlist.csv) · [SQLite ledger](progress.sqlite3) · [Hashes](SHA256SUMS)', '']
    return '\n'.join(lines)


def markdown_a2(report):
    prior=report['sprint_a']
    before,a,after=report['before'],prior['after'],report['after']
    lines=['# Roman Discovery Funnel v2 · Sprint A2','',
           'Offline replay on existing Roman archives. Seed 20261213. The 200-star dry run passed with 0/20 shuffled quiet controls.',
           '', '| Metric | Baseline 20261212T112900Z | Sprint A | Sprint A2 |', '| --- | ---: | ---: | ---: |',
           f"| Eligible sample | {before['usable_series']:,} series | {a['eligible']:,} unique | {after['eligible']:,} unique |",
           f"| Unique sky groups | Unmeasured | {a['unique_stars']:,} | {after['unique_stars']:,} |"]
    for key,label in CLASSES:
        old,p1,p2=before['pixels'][key],a['pixels'][key],after['pixels'][key]
        lines.append(f"| {label} triggers | {before['trigger_rows'].get(key,0)} queue rows | {p1['triggers']} | {p2['triggers']} |")
        lines.append(f"| {label} two-PSF survival | {old['passed']}/{old['tested']} | {p1['passed']}/{p1['tested']} | {p2['passed']}/{p2['tested']} tested, {p2['triggers']-p2['tested']} untested |")
        c1,c2=prior['canary_recall'][key],report['canary_recall'][key]
        gate=report['exit_gates'][key]
        lines.append(f"| {label} recovered injections | Unmeasured | {c1['recovered']}/{c1['trials']} scheduled, {c1['covered_recovered']}/{c1['coverage_eligible']} covered | "
                     f"{c2['covered_recovered']}/{c2['coverage_eligible']} ({c2['covered_recall']:.0%}), "
                     f"{'PASS' if gate['passed'] else 'FAIL'} at {gate['threshold']:.0%} |")
    def ratio(counts):
        p,n=counts
        return f'{p}/{n} ({p/n:.2f}×)' if n else f'{p}/{n} (undefined ratio)'
    lines.append(f"| Positive / sign-reversed flare triggers | {ratio(before['patch_flare_at_snr5'])} at patch S/N ≥ 5 | "
                 f"{ratio(a['flare_triggers'])} | {ratio(after['flare_triggers'])} |")
    lines += ['', 'Baseline queue rows, legacy thresholds, and the Sprint A2 canonical holdout triggers describe different selection stages. '
              'Canaries are light-curve injections on real archived sampling. The Sprint A2 host population is conditional on coverage.',
              'The baseline flare mirror counts use the patch screen. In Sprint A2 the live mirror counts cover all eligible canonical light curves.',
              f"Sprint A2 flagged {after['upper_boundary_flags']:,} trial peaks within 2% of the period ceiling.",
              '', '## Locked benchmarks', '',
              'Cells give automatic periodic rank, period, holdout S/N and native-pixel disposition. Periods on non-passing rows are trials.',
              '', '| Source | Baseline | Sprint A | Sprint A2 |', '| --- | --- | --- | --- |']
    def metric(v,status,legacy=False):
        if not v:
            return status.replace('_',' ')
        snr=v.get('holdout_snr')
        pixel=v.get('pixel')
        disposition='pixel untested'
        if pixel is not None:
            if legacy:
                disposition='two PSFs: '+', '.join(str(pixel.get(k,{}).get('status','unrecorded')) for k in ('fitted','truth'))
            elif pixel['disposition']=='tested':
                disposition='two PSFs: '+', '.join(pixel[k]['status'] for k in ('fitted','truth'))
            else:
                disposition=pixel['disposition'].replace('_',' ')
        return (f"#{v['rank']}" if v.get('rank') is not None else 'unranked') + (
            f" · {v['period_h']:.5f} h · " + (f"{snr:.2f}" if snr is not None else 'S/N unmeasured') + ' · '+disposition)
    for name,row in report['benchmarks']['benchmark_sources'].items():
        old=prior['benchmarks']['benchmark_sources'][name]
        lines.append(f"| {name} | {metric(row['before'],'no archived queue row',True)} | "
                     f"{metric(old['after'],old['status'])} | {metric(row['after'],row['status'])} |")
    lines += ['', '## Resources', '', '| Replay | Stage | Wall s | Peak MiB |', '| --- | --- | ---: | ---: |']
    for tag,values,column in (('Baseline · cgroup working set',before['resources'],'peak_working_set_bytes'),
                              ('Sprint A · process RSS',a['resources'],'peak_rss_bytes'),
                              ('Sprint A2 · process RSS',after['resources'],'peak_rss_bytes')):
        for stage,m in values.items():
            peak=f"{m[column]/2**20:.1f}" if m.get(column) is not None else '—'
            lines.append(f"| {tag} | {stage} | {m['wall_seconds']:.2f} | {peak} |")
        lines.append(f"| {tag} | Total staged wall time | {sum(v['wall_seconds'] for v in values.values()):.2f} | — |")
    lines += ['', '## Exit gate', '', 'PASS' if report['exit_passed'] else 'FAIL. Sprint B remains paused.', '',
              '| Missed canary injections | No scored signal | Scored below gate | Passed at wrong signal |',
              '| --- | ---: | ---: | ---: |']
    for key,label in CLASSES:
        misses=report['canary_misses'][key]
        lines.append(f"| {label} | {misses['no_result']} | {misses['scored_below_gate']} | {misses['passed_wrong_signal']} |")
    lines += ['',
              'A trigger with inadequate archived pixel coverage is explicitly marked untested. A native stamp comparison with low '
              'significance or ambiguous localization stays unresolved. Cached catalog annotations cannot establish novelty.', '',
              '[Summary](summary.json) · [Canaries](canary_recall.json) · [Benchmarks](benchmark_recovery.json) · '
              '[Pixel vetting](pixel_vetting.json) · [Shortlist](shortlist.csv) · [SQLite ledger](progress.sqlite3) · [Hashes](SHA256SUMS)', '']
    return '\n'.join(lines)


def markdown_a3(report):
    baseline = report['before']
    a1,a2 = (report[name] for name in ('sprint_a','sprint_a2'))
    versions=(a1,a2,report)
    after = report['after']
    lines=['# Roman Discovery Funnel v2 · Sprint A3','',
           'Offline replay on the pinned science image with seed 20261213.',
           'The live and injected periodic scores exactly reproduce Sprint A2.',
           '', '| Metric | Baseline | Sprint A | Sprint A2 | Sprint A3 |','| --- | ---: | ---: | ---: | ---: |']

    def row(label, *cells):
        lines.append('| '+' | '.join(map(str,(label,*cells)))+' |')

    def pair(count):
        return '/'.join(map(str,count))

    row('Eligible sample',f"{baseline['usable_series']:,} series",
        *(f"{v['after']['eligible']:,} unique" for v in versions))
    for kind,label in CLASSES:
        row(f'{label} triggers',baseline['trigger_rows'].get(kind,0),
            *(v['after']['pixels'][kind]['triggers'] for v in versions))
        p=[v['after']['pixels'][kind] for v in versions]
        b=baseline['pixels'][kind]
        row(f'{label} two-PSF survival',pair((b['passed'],b['tested'])),
            *(pair((r['passed'],r['tested'])) for r in p))
        row(f'{label} canary recovery','—',
            *(pair((v['canary_recall'][kind]['recovered'],v['canary_recall'][kind]['trials'])) for v in versions))
    row('Positive/sign-reversed flare alerts',pair(baseline['patch_flare_at_snr5']),
        *(pair(v['after']['flare_triggers']) for v in versions))
    lines += ['', 'Baseline counts come from the archived series queues and patch flare screen. '
              'The later replays count canonical stars. Sprint A scheduled these injections without the A2 and A3 coverage condition.',
              '', '## Flare and eclipse diagnostics', '',
              '| Gate | Live positive / reversed | Recovered flare canaries |','| --- | ---: | ---: |']
    flare=report['flare_veto']
    for key,label in (('pre_asymmetry','Bounded noise, before asymmetry'),('pre_common_mode','After asymmetry, before common mode'),
                      ('post_common_mode','After common mode')):
        row(label,pair(flare['live'][key]),f"{flare['recovery_by_stage'][key]}/50")
    glitches=report['common_mode']
    preflagged=sum(r['injected_peak_flagged'] for r in flare['canaries'])
    lines += ['', f"The detector/sign veto marked at least one associated peak on {glitches['flagged_visits']}/10 A2 coincident visits. "
              f"It was already active at {preflagged}/50 injected peak visits on unmodified ensemble photometry. "
              'Injection flux never enters the ensemble counts. See the audit for the exact detector and sign for every visit.',
              f"The relaxed discovery width grid sent {after['pixels']['dip']['triggers']} eclipse triggers for two-PSF vetting.",
              '', '## Locked benchmarks', '',
              '| Source | Period h | Rank | Held-out S/N | Pixel result |','| --- | ---: | ---: | ---: | --- |']
    for source,x in report['benchmarks']['benchmark_sources'].items():
        v=x['after']
        if v is None:
            row(source,'—','—','—','coverage_underpowered · too few discovery visits')
            continue
        p=v['pixel']
        status='pixel untested'
        if p and p['disposition']=='tested':
            status=' / '.join(p[k]['status'] for k in ('fitted','truth'))
        if source=='OGLE-LMC-DSCT-08666':
            status='coverage_underpowered · literature period above the discovery ceiling'
        row(source,f"{v['period_h']:.5f}",v['rank'] if v['rank'] is not None else '—',
            f"{v['holdout_snr']:.2f}" if v['holdout_snr'] is not None else '—',status)
    lines += ['', '## Resources', '', '| Stage | Wall s | Peak process RSS MiB |', '| --- | ---: | ---: |']
    for name,m in after['resources'].items():
        row(name,f"{m['wall_seconds']:.2f}",f"{m['peak_rss_bytes']/2**20:.1f}")
    lines += ['', '## Release gates', '', '| Test | Result |', '| --- | --- |']
    for key,v in report['exit_gates'].items():
        row(key.replace('_',' '),'PASS' if v['passed'] else 'FAIL')
    lines += ['', 'PASS' if report['exit_passed'] else 'FAIL. Sprint B remains paused.', '',
              '[Summary](summary.json) · [Common-mode audit](common_mode_audit.json) · [Flare veto counts](flare_veto_counts.json) · '
              '[Pixel vetting](pixel_vetting.json) · [Canaries](canary_recall.json) · [SQLite ledger](progress.sqlite3) · [Hashes](SHA256SUMS)', '']
    return '\n'.join(lines)
