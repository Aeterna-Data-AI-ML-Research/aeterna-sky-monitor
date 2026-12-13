"""Render the stage summary from a sealed science run and its v2026.2 receipt."""
import json
from pathlib import Path
import sqlite3
import sys

from roman_verification import Draft202012Validator, SCHEMA, STAGES, digest


def verify_folder(path):
    for line in (path/'SHA256SUMS').read_text().splitlines():
        sha,name=line.split('  ',1)
        if digest(path/name)!=sha:
            raise ValueError(f'Archive checksum changed for {path/name}')
    with sqlite3.connect((path/'progress.sqlite3').as_uri()+'?mode=ro',uri=True) as db:
        assert db.execute('PRAGMA integrity_check').fetchall()==[('ok',)]
        assert not db.execute('PRAGMA foreign_key_check').fetchall()


def report(root):
    inputs=root/'input'
    receipt=root/'receipt'
    verify_folder(inputs)
    verify_folder(receipt)
    g=json.loads((receipt/'gate_receipt.json').read_text())
    Draft202012Validator(json.loads(SCHEMA.read_text())).validate(g)
    with sqlite3.connect((receipt/'progress.sqlite3').as_uri()+'?mode=ro',uri=True) as db:
        ids=dict(db.execute("SELECT stage,id FROM events WHERE status='succeeded'"))
        assert ids['receipt_validated']<ids['summary']
    with sqlite3.connect((inputs/'progress.sqlite3').as_uri()+'?mode=ro',uri=True) as db:
        row,=db.execute("SELECT details FROM events WHERE stage=?",(STAGES[4],)).fetchone()
        assert json.loads(row)['science_sha256']==digest(inputs/'science.json')
    d=json.loads((inputs/'science.json').read_text())
    a=d['aliases']['variants'][0]
    strict=d['aliases']['variants'][1]
    corrected=d['subpixel_corrected_aliases']['variants'][0]
    center=sorted(a['aliases'],key=lambda r:-r['weights']['all'])[:2]
    gp=d['aliases']['profile']
    c=d['comparison_stars']
    final=g['stage_7_decision']['tier']
    lines=['# WFI01-820 · Detector history, empirical PSF and phase propagation','',
       'Offline replay of archived F146 visits in the existing Roman science image. The receipt validated before this report. '
       'Detector coordinates and DQ came from verified WFI01 cutouts. The analysis used 1.5 CPUs, a 2 GiB RAM and swap ceiling '
       'and one numerical thread.',
       '',
       '| Gate | Decision | Finding |','| --- | --- | --- |']
    for key in STAGES:
        v=g[key]
        reason=v.get('reason','')
        lines.append(f"| {key} | {v['status']} | {reason} |")
    lines.extend(['',f'**Decision · {final}**','',
        '## Detector persistence history','',
        '| Cohort | Science visits | Previous image footprint verified | Verified / expected prior pixel checks in 30 min | Prior saturation hits |', 
        '| --- | ---: | ---: | ---: | ---: |'])
    for r,name in zip(d['persistence'],('Discovery','Independent 114','Additional 290')):
        s=r['lookback_30']
        lines.append(f"| {name} | {r['visits']} | {r['immediate_predecessor_covered']} | {s['covered']} / {s['expected']} | {s['any_saturation_visits']} |")
    current={k:sum(r['current_flagged'][k] for r in d['persistence']) for k in ('saturation','persistence','jumps')}
    lines.extend(['',f'Target apertures contained {current["saturation"]} saturation-flagged visits, '
        f'{current["persistence"]} persistence-flagged visits and {current["jumps"]} jump-flagged visits. '
        'Counts are per visit in the 3 px footprint. The checks trace the same physical detector coordinates in prior frames. '
        'An absent cutout or incomplete footprint counts as missing. The archive search is limited to recorded commissioning visits in the test lookback. '
        'Longer detector history remains incomplete.',
        '', '## Subpixel response','',
        '| Held-out cohort | Residual RMS before / after (pp) | F146 semiamplitude before / after (pp) |',
        '| --- | ---: | ---: |'])
    for r in d['purged_subpixel']['results']:
        lines.append(f"| {r['cohort']} | {r['before']['rms_pp']:.3f} / {r['after']['rms_pp']:.3f} | "
                     f"{r['before']['amplitude_pp']:.3f} / {r['after']['amplitude_pp']:.3f} |")
    lines.extend(['','The first x and y harmonics were learned outside each chronological test window and a 30-minute gap on either side. '
        f'The comparison-star audit returned {c["adjusted_alerts"]} corrected alerts in {c["evaluable"]} evaluable tests at P, 2P and the cadence diagnostic.',
        '', '| Validation cohort | Subpixel only, matched visits (pp) | With prior-illumination term (pp) |',
        '| --- | ---: | ---: |'])
    for base,r in zip(d['matched_history_subpixel_baseline'],d['history_and_subpixel']):
        lines.append(f"| {r['validation']} | {base['rms_after_pp']:.3f} | {r['rms_after_pp']:.3f} |")
    lines.extend(['','The prior-illumination predictor is the log of the largest measured rate sum over the same target pixels in the preceding five minutes. '
        'This proxy can include the target light in an earlier exposure. It cannot calibrate the detector persistence response.',
        '', '## Native-pixel empirical PSF leakage','',
        '| Companion | Usable PSF × visit fits | Median absolute leakage (pp) | 95th percentile (pp) | Maximum (pp) |',
        '| --- | ---: | ---: | ---: | ---: |'])
    close=[r for r in d['injection'] if r['neighbor'] in ('791','794','806','OGLE-LMC-LPV-45339')]
    greatest=sorted([r for r in d['injection'] if r['model_visits'] and r not in close],
                    key=lambda r:-r['max_pp'])[:4]
    for r in close+greatest:
        metrics=' | '.join(f'{r[k]:.4f}' if k in r else 'Unavailable' for k in ('median_pp','p95_pp','max_pp'))
        lines.append(f"| {r['neighbor']} | {r['model_visits']} | {metrics} |")
    radius=g[STAGES[3]]['per_detector_dia'][0]['offset_px']
    refs=', '.join(f"{len(r['stars'])} stars and {r['reference_samples']} stamps" for r in d['psf_references'])
    lines.extend(['',f'The 10% insertions used two independent empirical PSF estimates from {refs}. '
        f'The 36 px model uses separate wing bins with equal weight per reference star. The phased centroid separation remains {radius:.3f} px. '
        'Injection measurements hold the native aperture and its sky mask fixed. A saturated core uses a local fit to supported wing pixels. '
        'Sparse sky or wing support prevents a leakage bound for a companion without usable measurements.',
        '', '## Propagated aliases and held-out phase','',
        '| Period (h) | Original fit weight | All visits | Clean-history mask | Subpixel corrected | Phase difference on 114 late visits (cycles) | On 290 late visits (cycles) |',
        '| ---: | ---: | ---: | ---: | ---: | ---: | ---: |'])
    def phase(q):
        v=q['observed_minus_predicted']
        lo,hi=v['delta_interval_68_cycles']
        return f"{v['center_cycles']:+.3f} [{v['center_cycles']+lo:+.3f}, {v['center_cycles']+hi:+.3f}]"
    for r in center:
        sid=r['cycle']
        k=next(v for v in strict['aliases'] if v['cycle']==sid)
        cc=next(v for v in corrected['aliases'] if v['cycle']==sid)
        estimates=r['training']['predictions']
        lines.append(f"| {r['joint_peak_h']:.7f} | {r['weights']['training']:.2%} | {r['weights']['all']:.2%} | "
                     f"{k['weights']['all']:.2%} | {cc['weights']['all']:.2%} | {phase(estimates[0])} | {phase(estimates[1])} |")
    early=[q['within_0p20_cycles'] for r in center for q in r['early_only']['predictions']]
    lines.extend(['',f"Matérn-3/2 ρ is {gp['rho_gp_h']*60:.2f} minutes. Separately refitting the no-wave model gives "
        f"Δ2 log L = {gp['profiled_delta_2logL_full_vs_constant']:.2f} in favor of a periodic signal. "
        f"The early-only forecasts have {min(early):.1%}–{max(early):.1%} of their phase differences within ±0.2 cycles. "
        'The two-epoch trained forecasts are much tighter, but both later validation cohorts share the same late epoch. '
        'The weights compare cycle-count families conditional on the frequency grid and fitted noise. The phase intervals integrate frequency '
        'and sinusoidal coefficient covariance at fixed profiled noise scales.',
        '', f'Timing uses exact WFI01 exposure headers where available. {d["timing_header_fallback_count"]} discovery visits use verified WFI01 cutout start/duration '
        'with the checksummed shared spacecraft trajectory. Calibration uncertainty between extraction methods is represented by separate flux offsets.',
        '', '[Gate receipt](receipt/gate_receipt.json) · [Science metrics](input/science.json) · [Detector history](input/history.csv) '
        '· [Injections](input/injections.csv) · [Execution ledger](execution.sqlite3)'])
    return '\n'.join(lines)+'\n'


if __name__=='__main__':
    print(report(Path(sys.argv[1]).resolve()),end='')

