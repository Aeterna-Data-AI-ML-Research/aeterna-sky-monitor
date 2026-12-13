"""Generate the v2026.2 comparison only after validating its archived receipts."""
import json
from pathlib import Path
import sqlite3
import sys

from roman_verification import Draft202012Validator, SCHEMA, STAGES, digest


def checked_report(root):
    validator = Draft202012Validator(json.loads(SCHEMA.read_text()))
    for folder in sorted(root.iterdir()):
        if not (folder/'receipt'/'gate_receipt.json').is_file():
            continue
        raw=folder/'input'
        done=folder/'receipt'
        for p in (raw,done):
            for line in (p/'SHA256SUMS').read_text().splitlines():
                sha,name=line.split('  ',1)
                if digest(p/name)!=sha:
                    raise ValueError(f'Archive checksum failed for {p/name}')
            with sqlite3.connect((p/'progress.sqlite3').as_uri()+'?mode=ro',uri=True) as db:
                assert db.execute('PRAGMA integrity_check').fetchall()==[('ok',)]
                assert db.execute('PRAGMA foreign_key_check').fetchall()==[]
        receipt=json.loads((done/'gate_receipt.json').read_text())
        validator.validate(receipt)
        with sqlite3.connect((done/'progress.sqlite3').as_uri()+'?mode=ro',uri=True) as db:
            stages=dict(db.execute('SELECT stage,id FROM events ORDER BY id'))
            assert stages['receipt_validated'] < stages['summary']
        science=raw/'science.json'
        with sqlite3.connect((raw/'progress.sqlite3').as_uri()+'?mode=ro',uri=True) as db:
            payload,=db.execute('SELECT details FROM events WHERE stage=?',(STAGES[2],)).fetchone()
            assert json.loads(payload)['science_sha256']==digest(science)
        yield folder.name,receipt,json.loads(science.read_text())


def build(root):
    cases={k:(g,d) for k,g,d in checked_report(root)}
    names=('820','184508','212287','dsct','rrlyr')
    controls=sorted(k for k in cases if k.startswith(('WFI01-ref-','WFI09-ref-')))
    assert len(cases)==13 and len(controls)==8 and all(k in cases for k in names)
    lines=['# Roman v2026.2 verification follow-up','',
           'The science calculations used already archived exposures. Thirteen receipts validated in offline Docker. '
           'The science image ran with 1.5 CPUs, 2 GiB RAM including swap and one numerical thread. '
           'The archive preserves per-object input and finalizer ledgers, manifest hashes and original pixel receipts.','',
           '| Object | 0 Provenance | 1 Hygiene | 2 Persistence | 3 DIA | 4 GP | 5 SED | 6 Catalogs | Tier |',
           '| --- | --- | --- | --- | --- | --- | --- | --- | --- |']
    for name in names[:3]:
        g,d=cases[name]
        statuses=' | '.join(g[s]['status'] for s in STAGES)
        tier=g['stage_7_decision']['tier'].split('_')[1]
        lines.append(f"| [{g['candidate_id']}]({name}/receipt/gate_receipt.json) | {statuses} | {tier} |")
    lines += ['', '## Locked-waveform tests', '',
              '| Object | Period (h) | Fit / test visits | Blocks | Null | Adjusted p | Timing outcome |',
              '| --- | ---: | ---: | ---: | --- | ---: | --- |']
    for name in names:
        g,d=cases[name]
        r=d['timing']
        for c in r['components']:
            q=c['block_test']
            lines.append(f"| {g['candidate_id']} | {c['period_h']:.6f} | {r['train_visits']} / "
                         f"{r['holdout_visits']} | {q['occupied_blocks']} | {q['method']} | "
                         f"{q['adjusted_p']:.5g} | {q['outcome']} |")
    lines += ['', 'The 820 holdout passed both chronological half tests. The 184508 modes used a disjoint, interleaved same-epoch holdout. '
              'The WFI09-212287 search used only its 378 training visits over the frozen 5–15 h range. '
              'The best period then predicted the 113 test visits. This resolves the direct period-selection leakage for the replay. '
              'Independent WFI08 coherence and the original blind-search trials are still open. '
              'The positive controls use chronological 60/40 splits and both correctly trigger the known-variable veto.',
              '', '## Phased native-pixel localization','',
              '| Object | Mode | Centroid separation (px) | 2D p | Largest one-hour deletion movement (px) | Directed veto |',
              '| --- | --- | ---: | ---: | ---: | --- |']
    for name in names[:2]:
        g,d=cases[name]
        dia=g[STAGES[3]]
        rows=dia['per_detector_dia']+dia.get('additional_mode_dia',[])
        for row,m in zip(rows,d['phased_dia']['modes'],strict=True):
            lines.append(f"| {g['candidate_id']} | {m['period_h']:.4f} h | {row['offset_px']:.3f} | "
                         f"{row['p_2d']:.4g} | {m['max_jackknife_change_px']:.3f} | "
                         f"{'Yes' if row['points_toward_bright_neighbor'] else 'No'} |")
    lines += ['', 'DIA uses frozen training phases, native pixels with DQ equal to zero and an off-target matching kernel. '
              'The centroid covariance includes one-hour deletion scatter and the measured target injection bias. '
              'The 10% injections use Gaussian cores and a fixed kernel. Wider PSF wings and saturated-neighbor histories remain open. '
              'A radius alone cannot reject a candidate. For 184508 the large changes under block deletion prevent a localization pass.',
              '', '## Correlated-noise fits', '',
              '| Object | σGP (pp) | ρGP (min) | σwhite (pp) | Refitted Δ2 log L vs constant | Δ2 log L vs one mode |',
              '| --- | ---: | ---: | ---: | ---: | ---: |']
    for name in names[:2]:
        g,d=cases[name]
        p=d['GP']
        lines.append(f"| {g['candidate_id']} | {p['sigma_gp_pp']:.3f} | {60*p['rho_gp_h']:.2f} | "
                     f"{p['sigma_white_pp']:.3f} | {p['profiled_delta_2logL_full_vs_constant']:.2f} | "
                     f"{p['profiled_delta_2logL_full_vs_primary']:.2f} |")
    lines += ['', 'The joint timing models use Matérn-3/2 red noise, relative white errors and separate extraction offsets. '
              'The competing constant and one-mode models each refit their noise terms. These likelihood differences are conditional on the tested periods. '
              'The five local alias cells per mode use fitted noise scales. They are sensitivity weights rather than a survey discovery probability. '
              'Further phase-error propagation and alias coverage are needed for a full Stage 4 pass.',
              '', '## SED diagnostics', '',
              '| Object | Slope (AB mag/μm) | χ² hot | χ² cool | Δχ² cool − hot | dof |',
              '| --- | ---: | ---: | ---: | ---: | ---: |']
    for name in names[:2]:
        g,d=cases[name]
        vals=d['sed_templates']; slope=g[STAGES[5]]['sed_slope_ab_per_um']
        lines.append(f"| {g['candidate_id']} | {slope['value']:+.3f} ± {slope['err']:.3f} | "
                     f"{vals['hot_A5V']['0.12']:.3f} | {vals['cool_M7V']['0.12']:.3f} | "
                     f"{vals['delta_chi2']:+.3f} | {vals['dof']} |")
    lines += ['', 'The fixed templates are CALSPEC HD14943 (A5 V) and VB8 (M7 V) through the available Roman passbands. '
              'The comparison uses a shared extinction scenario with A_V = 0.12 mag and R_V = 3.1. A positive slope indicates a blue observed tilt. '
              'The table assumes diagonal magnitude errors. It does not resolve phase offsets, subtype or membership. '
              'The preferred hot template for 820 still leaves excess residuals. '
              '[CALSPEC stellar spectra](https://www.stsci.edu/hst/instrumentation/reference-data-for-calibration-and-tools/astronomical-catalogs/calspec.html) '
              '· [SVO Roman F129 profile](https://svo2.cab.inta-csic.es/theory/fps/fps.php?ID=Roman/WFI.F129)',
              '', '## Negative reference controls', '',
              '| Reference | Nearest cataloged LPV (arcsec) | Timing | Injected centroid bias (px) | Tier |',
              '| --- | ---: | --- | ---: | --- |']
    for name in controls:
        g,d=cases[name]
        sep=d['reference']['lpv_sep_arcsec']
        timing=', '.join(v['block_test']['outcome'] for v in d['timing']['components'])
        bias=(d.get('dia') or {}).get('injected_centroid_bias_px')
        bias=f'{bias:.3f}' if bias is not None else 'Unavailable'
        lines.append(f"| [{name}]({name}/receipt/gate_receipt.json) | {sep:.3f} | "
                     f"{timing} | {bias} | {g['stage_7_decision']['tier'].split('_')[1]} |")
    powered=sum(all(c['block_test']['outcome']!='UNDERPOWERED' for c in cases[k][1]['timing']['components']) for k in controls)
    near=sum(2<=cases[k][1]['reference']['lpv_sep_arcsec']<=3 for k in controls)
    alerts=sum(cases[k][1]['alert'] for k in controls)
    promotions=sum(cases[k][0]['stage_7_decision']['publication_ready'] for k in controls)
    lines += ['', f'{alerts}/{powered} evaluable references produced a fixed-period alert. '
                    f'{promotions}/{len(controls)} entered Tier 1. {near} references are 2–3 arcseconds from a known LPV. '
                    f'The exact one-sided 95% upper bound for zero alerts in {powered} independent trials is {1-.05**(1/powered):.1%}. '
                    'Shared exposures and the small, targeted sample limit this bound as a survey estimate. '
                    'The reference stars were chosen as control candidates and may have variability outside the tested range.',
              '', 'Stage 1 still needs complete prior-exposure detector history and regression confirmation. '
              'The 820 archive passes the 25-catalog dual-cone audit. The 184508 cached catalog results do not constitute the complete audit. '
              'Neither source reaches Tier 1. The prerequisite for ML mining remains open.']
    return '\n'.join(lines)+'\n'


if __name__=='__main__':
    print(build(Path(sys.argv[1]).resolve()),end='')

