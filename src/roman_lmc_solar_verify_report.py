"""Validate all per-source receipts before rendering the aggregate solar audit."""
from collections import Counter
from contextlib import closing
import csv
import os
from pathlib import Path
import shutil
import sqlite3

from jsonschema import Draft202012Validator

from progress import progress_run
from roman_verification import SCHEMA, STAGES, decode, digest, multiband, require, verify

STAGE = Path('/audit/science')
OUT = Path('/work/results')


def verified_file(folder, relative):
    manifest = dict(reversed(row.split('  ', 1))
                    for row in (folder/'SHA256SUMS').read_text().splitlines())
    path = folder / relative
    require(relative in manifest and path.is_file() and not path.is_symlink()
            and digest(path) == manifest[relative], f'Changed staged evidence {relative}')
    return path


def check_documented_rule(receipt, source, science):
    sed = science.get('sed')
    if not sed or not sed['exposure_count_ceiling']:
        return
    plan = decode(verified_file(source, 'run.json').read_text())
    stage = dict(status='WARN', n_exposures_per_filter=sed['n_exposures_per_filter'],
                 filter_measurements=[dict(filter=band, detected=band in sed['observed_filters'],
                     ab_mag=sed['observed_filters'].get(band, {}).get('l4_ab_mag'),
                     total_err_mag=sed['model_fit_error_mag'].get(band))
                     for band in sed['n_exposures_per_filter']])
    multiband(stage, plan['key_color_filters'], plan['sed_template'])
    from math import isclose
    rfit = receipt[STAGES[5]]['sed_fit']
    fit = stage['sed_fit']
    require(rfit['dof']==fit['dof'] and isclose(rfit['chi2'],fit['chi2'],abs_tol=1e-9)
            and isclose(rfit['offset_mag'],fit['offset_mag'],abs_tol=1e-9),
            'Protocol FULL_SED result disagrees with the sealed diagnostic')


def output_rows(validated):
    for receipt, science in validated:
        cat = science['catalog']
        high = science['high_resolution']
        sed = science.get('sed', {})
        fit = sed.get('sed_fit', {})
        dq = science['adopted_core_visits_with_flags']
        row = dict(candidate=receipt['candidate_id'], ra_icrs_deg=receipt['icrs_coords']['ra_deg'],
                   dec_icrs_deg=receipt['icrs_coords']['dec_deg'], matched_visits=cat['l4_positional_matches'],
                   clean_bands=cat['l4_psf_detections'], native_core_visits=science['native_core_checks'],
                   retained_native_core_visits=science['native_core_adopted_checks'],
                   bjd_tdb_converted=receipt[STAGES[1]].get('bjd_converted_count'),
                   catalog_position_separation_arcsec=cat['median_separation_arcsec'],
                   current_core_saturation_visits=dq['saturated'],
                   current_core_persistence_visits=dq['persistence'], current_core_jump_visits=dq['jump_det'],
                   f062_minus_f106_ab=cat['l4_f062_minus_f106_ab'],
                   f062_minus_f106_error_mag=cat['l4_f062_minus_f106_error_mag'],
                   solar_chi2=fit.get('chi2'), solar_dof=fit.get('dof'),
                   fixed_solar_screen_supported=sed.get('fixed_solar_screen_supported'),
                   sed_mode=sed.get('evaluation_mode'), hot_cool_delta_chi2=sed.get('best_template_delta_chi2'),
                   high_resolution_status=high['status'],
                   hst_footprints=sum(r['obs_collection']=='HST' for r in high.get('overlaps', [])),
                   jwst_footprints=sum(r['obs_collection']=='JWST' for r in high.get('overlaps', [])),
                   cached_gaia_status=science['cached_gaia_status'])
        row.update({f'stage_{i}': receipt[k]['status'] for i,k in enumerate(STAGES)})
        row['tier'] = receipt['stage_7_decision']['tier']
        yield row


def render(rows, resource):
    n = len(rows)
    passed = sum(row['fixed_solar_screen_supported'] is True for row in rows)
    capped = sum(row['sed_mode']=='FULL_SED' for row in rows)
    counts = dict(Counter(r['tier'] for r in rows))
    total_core = sum(r['native_core_visits'] for r in rows)
    retained_core = sum(r['retained_native_core_visits'] for r in rows)
    hst = sum(r['hst_footprints']>0 for r in rows)
    jwst = sum(r['jwst_footprints']>0 for r in rows)
    unqueried = sum(r['high_resolution_status']=='query_unavailable' for r in rows)
    short_fit = [r for r in rows if r['solar_chi2'] is not None]
    best = min(short_fit, key=lambda r: (-r['clean_bands'], r['solar_chi2']/r['solar_dof'])) if short_fit else None
    lines = [
        '# Roman solar-candidate verification',
        '',
        f'Applied the [Roman Time-Domain Discovery Verification Protocol v2026.2.1](../protocols/VERIFICATION_PROTOCOL.md) to the {n} sources retained by the [official Level 4 color screen](ROMAN_LMC_SOLAR_L4_CROSSMATCH.md). All {n} individual gate receipts passed schema validation. The protocol decisions are '+', '.join(f'{k} for {v}' for k,v in counts.items())+'.',
        '',
        f'**{passed}/{n}** passed the fixed solar-spectrum diagnostic. **{capped}/{n}** triggered the single-exposure color threshold. This was a retrospective replay of Dataset Q. The selection has no predeclared variability signal or independent timing holdout. A solar-shaped spectrum and a brightness consistent with the assumed LMC distance leave stellar gravity and membership unresolved.',
        '',
        '## Gate results',
        '',
        '| Gate | Outcomes | Evidence and limitations |',
        '| --- | --- | --- |',
    ]
    notes = [
        'Verified archive identity, native cutout and header digests, catalog selections, exposure IDs, and SQLite. The prior catalog selection was reused with an empty independent holdout.',
        f'Audited {total_core} candidate-exposure target cores in the available cutouts, including {retained_core} cores in visits with usable official photometry. Checked current saturation, persistence, and jump flags. A 30-minute predecessor history and a phase-based hygiene replay require further evidence.',
        'No frozen variability waveform or independent chronological holdout was supplied.',
        'Measured static positional counterparts. Phased difference centroids and period-specific neighbor leakage remain unavailable.',
        'A registered period and waveform are required for the GP, alias and binary-symmetry checks.',
        'Measured the SED and exposure counts. Joint native scene fits with separated neighbor, PSF and phase uncertainties and independent stellar classification remain unavailable.',
        'Audited Roman positional identification and the prior cached Gaia status. The dual-cone variable-catalog and P/2P audit remains unavailable.',
    ]
    for i, note in enumerate(notes):
        count = Counter(row[f'stage_{i}'] for row in rows)
        outcomes = ', '.join(f'{status} {amount}' for status, amount in sorted(count.items()))
        lines.append(f'| {i} | {outcomes} | {note} |')
    lines.extend(['', '## Candidate results', '',
                 'Catalog matches are unique by visit and filter. Native cores refer to candidate–exposure checks. Solar χ² uses a fixed unreddened solar shape and one fitted magnitude offset. The diagnostic threshold is reduced χ² ≤ 2.5. “OK” refers to that diagnostic.',
                 '',
                 '| Candidate | Matches | Clean filters | Native cores | F062−F106 (AB mag) | Solar χ² / dof | Solar SED | Color mode |',
                 '| --- | ---: | ---: | ---: | ---: | ---: | --- | --- |'])
    for r in rows:
        fit = '—' if r['solar_chi2'] is None else f"{r['solar_chi2']:.2f} / {r['solar_dof']}"
        color = f"{r['f062_minus_f106_ab']:+.3f} ± {r['f062_minus_f106_error_mag']:.3f}"
        result = '—' if r['fixed_solar_screen_supported'] is None else (
            'OK' if r['fixed_solar_screen_supported'] else 'Exceeds threshold')
        lines.append(f"| {r['candidate']} | {r['matched_visits']} | {r['clean_bands']} | "
                     f"{r['native_core_visits']} | {color} | {fit} | {result} | {r['sed_mode'] or '—'} |")
    sat, pers, jumps = [sum(row[key] for row in rows) for key in
                        ('current_core_saturation_visits','current_core_persistence_visits','current_core_jump_visits')]
    bjd = sum(r['bjd_tdb_converted'] or 0 for r in rows)
    hotcool = sum(r['hot_cool_delta_chi2'] is not None for r in rows)
    archive_summary = (f'HST and JWST archive footprint coverage is unavailable for all {n} candidates because the MAST lookups timed out.'
                       if unqueried == n else
                       f'Parsed archive footprints overlap {hst} candidates in HST ACS/WFC3 and {jwst} in JWST, with queries unavailable for {unqueried}. See each `science.json` for the archive evidence.')
    lines.extend(['', f'The retained visits with native core coverage yielded {sat} saturation, {pers} persistence, and {jumps} jump-flagged candidate–exposure checks. The clock converted {bjd} candidate–exposure midpoints to BJD_TDB from archived spacecraft states. {archive_summary}',
                  '',
                  f'The existing two-template CALSPEC comparison completed for {hotcool}/{n} with every detected passband and a fixed extinction scenario. Its χ² difference compares the particular A5 V and M7 V templates. The solar-shape diagnostic fits only an offset and carries the official catalog errors plus the existing 0.08 mag template allowance. The catalog colors share Roman images and calibration with the earlier extraction. [Solar magnitudes](https://mips.as.arizona.edu/~cnaw/sun) · [SVO Roman response curves](https://svo2.cab.inta-csic.es/theory/fps3/index.php?id=Roman) · [MAST footprint query documentation](https://docs.astropy.org/projects/astroquery/en/stable/mast/mast_obsquery.html)'])
    if best:
        lines.extend(['', f"**{best['candidate']}** has the widest catalog wavelength coverage among the audited sources, with {best['clean_bands']} clean bands and solar χ²/dof = {best['solar_chi2']:.2f}/{best['solar_dof']}."])
    lines.extend(['', '## Replay', '', '```bash',
                  'run=$(date -u +%Y%m%dT%H%M%SZ)',
                  'bash scripts/run_roman_lmc_solar_verify.sh "$run" aux',
                  'bash scripts/run_roman_lmc_solar_verify.sh "$run" science',
                  'bash scripts/run_roman_lmc_solar_verify.sh "$run" verify',
                  '```', '',
                  f'Reference run `{os.environ["ROMAN_SOLAR_AUDIT_RUN"]}` outputs are in `tmp/roman-lmc-solar-verify/`. The science extraction and receipt validation ran with Docker networking disabled, 1.5 CPU cores, 2 GiB RAM and a 2 GiB memory-plus-swap limit, one numerical thread and read-only inputs. Science container peak memory was {resource:.0f} MiB. Acquisition requested reference curves and footprint metadata. No new Roman, HST, or JWST science images were downloaded. The report was rendered after all saved receipts passed validation.',
                  ''])
    return '\n'.join(lines)


def main():
    contract = decode(SCHEMA.read_text())
    validator = Draft202012Validator(contract)
    validator.check_schema(contract)
    roots = sorted(path for path in (STAGE/'inputs').iterdir()
                   if not path.name.startswith('.') and path.is_dir())
    require(len(roots)==13, 'Expected 13 sealed candidate inputs')
    for rel in ('docs/protocols/gate_schema.json','src/roman_verification.py','src/roman_block_null.py'):
        require(digest(Path('/app')/rel) == digest(Path('/repo')/rel),
                f'Existing verification image is stale for {rel}; rebuild using the protocol runner')
    ledger = OUT/'progress.sqlite3'
    shutil.copyfile(verified_file(STAGE,'progress.sqlite3'), ledger)
    pairs = []
    with progress_run(ledger,'solar-v2026.2.1-validated-report') as record:
        for source in roots:
            name = source.name
            verified_file(STAGE, f'inputs/{name}/SHA256SUMS')
            data = decode(verified_file(source,'science.json').read_text())
            dest = OUT/'receipts'/name
            dest.parent.mkdir(exist_ok=True)
            verify(source, dest)
            receipt = decode(verified_file(dest,'gate_receipt.json').read_text())
            validator.validate(receipt)
            require(receipt['candidate_id']==name, 'Gate receipt candidate identity changed')
            check_documented_rule(receipt, source, data)
            pairs.append((receipt, data))
            record('candidate_receipt_validated','succeeded',candidate=name,
                   receipt_sha256=digest(dest/'gate_receipt.json'),
                   science_sha256=digest(source/'science.json'),
                   tier=receipt['stage_7_decision']['tier'])
        rows = list(output_rows(pairs))
        with (OUT/'gates.csv').open('w',newline='') as stream:
            writer = csv.DictWriter(stream,fieldnames=list(rows[0]))
            writer.writeheader()
            writer.writerows(rows)
        peak = pairs[0][0][STAGES[0]]['peak_memory_mib']
        (OUT/'REPORT.md').write_text(render(rows, peak))
        record('batch_report_written','succeeded',validated_receipts=len(rows),sha256=digest(OUT/'REPORT.md'))
    with closing(sqlite3.connect(ledger.as_uri()+'?mode=ro',uri=True)) as db:
        require(db.execute('PRAGMA integrity_check').fetchall()==[('ok',)]
                and not db.execute('PRAGMA foreign_key_check').fetchall(), 'Invalid final ledger')
    (OUT/'SHA256SUMS').write_text(''.join(f'{digest(p)}  {p.relative_to(OUT)}\n'
                                          for p in sorted(OUT.rglob('*')) if p.is_file()))
    print(f"Validated {len(rows)} Roman verification receipts")


if __name__ == '__main__':
    main()
