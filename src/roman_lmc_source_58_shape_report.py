"""Calibrate model evidence with matched controls and render the source-58 audit."""
import csv
from html import escape
import json
import os
from pathlib import Path

from asdf._jsonschema import Draft4Validator
import numpy as np

from expanded_sample import write_json
from real_photometry import resource_log
from roman_lmc_source_58_shape_fit import MODELS, evaluate_object
from roman_lmc_source_58_shape_inputs import BLUE, ROOT, TARGET, DEG_TO_TANGENT, train


def improvement(result, model):
    return -result['blue_loeo']['metrics'][model]['delta_core_chi2_vs_A']


def control_calibration(target, controls):
    result = {}
    for model in ('B', 'C'):
        values = np.array([improvement(row, model) for row in controls])
        measured = improvement(target, model)
        screened = [row['id'] for i, row in enumerate(controls)
                    if values[i] > max(0., float(np.quantile(np.delete(values, i), .95)))
                    and all(f['scores'][model]['core_chi2'] < f['scores']['A']['core_chi2']
                            for f in row['blue_loeo']['folds'])
                    and all(x['metrics'][model]['delta_core_chi2_vs_A'] < 0 for x in row['cross_band'].values())
                    and row['combined']['in_sample'][model]['delta_bic_vs_A'] <= -6]
        result[model] = dict(target_improvement=measured, threshold_95=float(np.quantile(values, .95)),
                             percentile=float(100*np.mean(values <= measured)), sample_size=len(values),
                             controls_at_or_above_target=int(np.sum(values >= measured)),
                             empirical_upper_tail_probability=float((1+np.sum(values >= measured))/(1+len(values))),
                             control_values=values.tolist(), matched_control_screen_hits=len(screened),
                             matched_control_screen_ids=screened, matched_control_screen_rate=len(screened)/len(values))
    return result


def adjudicate(target, controls, alternate, comparison):
    criteria = {}
    for model in ('B', 'C'):
        other = 'C' if model == 'B' else 'B'
        blue = target['blue_loeo']['folds']
        statistic = target['combined']['in_sample'][model]
        tests = dict(
            positive_all_blue_folds=all(f['scores'][model]['core_chi2'] < f['scores']['A']['core_chi2']
                                        and f['training_converged'][model] for f in blue),
            positive_both_cross_band_directions=all(
                row['metrics'][model]['delta_core_chi2_vs_A'] < 0 for row in target['cross_band'].values()),
            passes_95th_control_percentile=comparison[model]['target_improvement'] > max(0, comparison[model]['threshold_95']),
            improves_blue_core_over_other_complex_model=improvement(target, model) >= improvement(target, other)+6,
            improves_combined_bic=statistic['delta_bic_vs_A'] <= -6,
            morphology_interior_and_converged=statistic['converged'] and not statistic['at_geometry_bound'],
            survives_alternate_psf=improvement(alternate, model) > max(0, comparison[model]['threshold_95'])
                and improvement(alternate, model) > improvement(alternate, other),
        )
        if model == 'B':
            tests['detects_both_components_and_resolves_offset'] = (
                statistic['separation_error_arcsec'] is not None
                and statistic['separation_arcsec'] > 2*statistic['separation_error_arcsec']
                and all(r > .08 for r in statistic['component_flux_ratios']))
        else:
            tests['intrinsic_width_resolved'] = (statistic['intrinsic_fwhm_error_arcsec'] is not None
                and statistic['intrinsic_fwhm_arcsec'] > 2*statistic['intrinsic_fwhm_error_arcsec'])
        criteria[model] = {key: bool(value) for key, value in tests.items()}
    a = target['blue_loeo']['metrics']['A']
    a_red = a['core_chi2']/a['n_core_pixels']
    a_control = [row['blue_loeo']['metrics']['A']['core_chi2']/row['blue_loeo']['metrics']['A']['n_core_pixels'] for row in controls]
    def cross_ratio(item):
        return sum(row['metrics']['A']['core_chi2'] for row in item['cross_band'].values()) / item['blue_loeo']['metrics']['A']['core_chi2']
    criteria['A'] = dict(
        no_complex_blue_improvement=all(improvement(target, m) <= max(2., .5*comparison[m]['threshold_95']) for m in ('B', 'C')),
        good_point_residuals=a_red <= float(np.quantile(a_control, .90)),
        point_prediction_stable=cross_ratio(target) <= max(1., float(np.quantile([cross_ratio(c) for c in controls], .90)))
            and all(f['training_converged']['A'] for row in target['cross_band'].values() for f in row['folds']),
        point_preferred_combined_bic=all(target['combined']['in_sample'][m]['delta_bic_vs_A'] >= 6 for m in ('B', 'C')),
        consistent_with_alternate_epsf=all(improvement(alternate, m) <= max(2., .5*comparison[m]['threshold_95']) for m in ('B', 'C')),
    )
    criteria['A'] = {key: bool(value) for key, value in criteria['A'].items()}
    verdict = 'INCONCLUSIVE_PSF_LIMITED'
    for model, label in (('B', 'RESOLVED_OR_MARGINAL_BLEND'), ('C', 'EXTENDED_NONSTELLAR'), ('A', 'POINT_SOURCE')):
        if all(criteria[model].values()):
            verdict = label
            break
    return verdict, criteria


def svg(path, scenes, fits):
    blue = [s for s in scenes if s.visit.band in BLUE]
    panels = 7
    canvas_width, step_x, step_y, tile = 1110, 139, 156, 120
    elements = [f'<svg xmlns="http://www.w3.org/2000/svg" viewBox="0 0 {canvas_width} {122+step_y*len(blue)}" role="img" aria-labelledby="title desc">',
                '<title id="title">LMC1272-field-58 native-pixel model residuals</title>',
                '<desc id="desc">Each row shows the detector pixels for one exposure, followed by A, B and C model images and error-weighted residuals. Masked pixels are dark gray.</desc>',
                '<rect width="100%" height="100%" fill="#101824"/>',
                '<g fill="#eff4fa" font-family="sans-serif" font-size="14">',
                '<text x="24" y="34" font-size="22">LMC1272-field-58 · Native Roman morphology</text>',
                '<text x="24" y="59">Model images use the data scale per visit. Residuals are data minus model in ERR units (blue −5σ, red +5σ).</text>']
    label_x = 130
    headings = ('Observed', 'A · Point', 'A residual', 'B · Blend', 'B residual', 'C · Extended', 'C residual')
    for i, label in enumerate(headings):
        elements.append(f'<text x="{label_x+i*step_x}" y="94">{escape(label)}</text>')

    for row, scene in enumerate(blue):
        y = 108+row*step_y
        elements.extend((f'<text x="24" y="{y+20}">{scene.visit.band}</text>',
                         f'<text x="24" y="{y+40}" font-size="10">…{scene.visit.visit_id[-9:]}</text>'))
        values = scene.data[scene.valid]
        low, high = np.percentile(values, (10, 99.5))
        arrays = [scene.data]
        for model in MODELS:
            fit = scene.profile(model, fits[model].x, metrics=True)
            image = np.full_like(scene.data, np.nan)
            residual = image.copy()
            image[scene.valid] = fit.model
            residual[scene.valid] = fit.residual/scene.err
            arrays.extend((image, residual))
        cells = scene.data.shape[0]
        size = tile/cells
        for i, array in enumerate(arrays[:panels]):
            x = label_x+i*step_x
            residual_panel = i > 0 and i%2 == 0
            for r, c in np.ndindex(array.shape):
                if scene.mask[r, c]:
                    color = '#293243'
                elif residual_panel:
                    v = float(np.clip(array[r, c]/5., -1., 1.))
                    rgb = (int(245+min(0,v)*192), int(245-abs(v)*171), int(245-max(0,v)*185))
                    color = '#%02x%02x%02x' % rgb
                else:
                    level = int(255*np.clip((array[r, c]-low)/max(high-low, 1e-9), 0., 1.)**.52)
                    color = '#%02x%02x%02x' % (level, level, level)
                elements.append(f'<rect x="{x+c*size:.2f}" y="{y+r*size:.2f}" width="{size:.2f}" height="{size:.2f}" fill="{color}"/>')
    path.write_text('\n'.join([*elements, '</g>', '</svg>'])+'\n')


def render(report):
    target, metrics = report['target'], report['control_calibration']
    combined = target['combined']
    rows = ['| Input | Folds | A χ² / RMS | B Δχ² / RMS | C Δχ² / RMS |',
            '| --- | ---: | ---: | ---: | ---: |']
    items = [(b, row['loeo']) for b, row in target['bands'].items()]
    items += [('Combined same-filter', combined['loeo']), *target['cross_band'].items()]
    for label, block in items:
        m = block['metrics']
        if m is None:
            rows.append(f'| {label} | 0 | — | — | — |')
            continue
        rows.append(f'| {label} | {block["n_folds"]} | {m["A"]["chi2"]:.2f} / {m["A"]["rms_native"]:.4f} | '
                    f'{m["B"]["delta_chi2_vs_A"]:+.2f} / {m["B"]["rms_native"]:.4f} | '
                    f'{m["C"]["delta_chi2_vs_A"]:+.2f} / {m["C"]["rms_native"]:.4f} |')
    tests = ['| Model | Combined in-sample χ²ν | ΔBIC vs A | Criteria missed |', '| --- | ---: | ---: | --- |']
    for model, fit in combined['in_sample'].items():
        missed = ', '.join(key.replace('_', ' ') for key, value in report['decision_criteria'][model].items() if not value)
        tests.append(f'| {model} | {fit["reduced_chi2"]:.3f} | {fit["delta_bic_vs_A"]:+.2f} | {missed or "None"} |')
    per_band = ['| Filter | A χ²ν | B χ²ν / ΔBIC | C χ²ν / ΔBIC |', '| --- | ---: | ---: | ---: |']
    for band, row in target['bands'].items():
        a, b, c = (row['in_sample'][m] for m in MODELS)
        per_band.append(f'| {band} | {a["reduced_chi2"]:.3f} | {b["reduced_chi2"]:.3f} / {b["delta_bic_vs_A"]:+.2f} | '
                        f'{c["reduced_chi2"]:.3f} / {c["delta_bic_vs_A"]:+.2f} |')
    blend = combined['in_sample']['B']
    extended = combined['in_sample']['C']
    def pm(value, error, unit):
        return f'{value:.3f} ± {error:.3f} {unit}' if error is not None else f'{value:.3f} {unit} (local error unresolved)'
    return '\n'.join([
        '# Native Roman morphology of LMC1272-field-58', '',
        f'**{report["verdict"]}** · `{report["tier"]}`', '',
        f'Dataset Q, PID 1006. ICRS {report["icrs_deg"][0]}°, {report["icrs_deg"][1]}°. '
        f'{report["usable_visits"]} of {len(report["input_visits"])} checksummed detector frames passed the target-core mask and registration checks. '
        f'{len(report["controls"])} stars passed the blue brightness and crowding match.', '',
        'Nearby-source coordinates come from repeated native detections and are fixed across all three models. '
        'The retained Level 4 excerpt records a nearest-neighbor distance of 0.733″ without its coordinates. '
        'The scene includes the repeated native detections on either side of that distance, so the exact Level 4 neighbor identity remains unverified.', '',
        '## Held-out prediction', '',
        'Geometry is estimated on training visits and frozen on held-out visits. Held-out scene amplitudes and the sky plane are profiled with the same ERR weights and DQ mask. '
        'Negative Δχ² favors the alternative. The table scores the whole stamp and gives RMS in native image units. '
        'The decision uses both directions of the blue cross-filter test and the same-filter blue core, within five pixels of the target.', '',
        *rows, '', '## In-sample shape and empirical calibration', '', *tests, '', *per_band, '',
        f'Model B separation is {pm(blend["separation_arcsec"], blend["separation_error_arcsec"], "arcsec")}. '
        f'Its position angle is {pm(blend["position_angle_east_of_north_deg"], blend["position_angle_error_deg"], "degrees")} east of north modulo 180°. '
        f'Model C intrinsic circular Gaussian FWHM is {pm(extended["intrinsic_fwhm_arcsec"], extended["intrinsic_fwhm_error_arcsec"], "arcsec")}. '
        'These are local fit uncertainties conditional on the scene and ePSF. Widths and separations at a search bound are recorded in the JSON.', '',
        f'The blue held-out core χ² improvements over A are {metrics["B"]["target_improvement"]:+.2f} for B and '
        f'{metrics["C"]["target_improvement"]:+.2f} for C. The empirical percentile ranks are '
        f'{metrics["B"]["percentile"]:.1f}% and {metrics["C"]["percentile"]:.1f}%. The table of controls includes the individual improvements. '
        'This finite control sample measures local mismatch and includes stars of unverified intrinsic morphology. Its minimum add-one upper-tail probability is '
        f'{100/(1+len(report["controls"])):.2f}%.', '',
        f'Using a leave-one-control-out 95th percentile and requiring blue-fold, cross-filter and BIC corroboration, '
        f'{metrics["B"]["matched_control_screen_hits"]}/{len(report["controls"])} comparison stars showed an apparent blend and '
        f'{metrics["C"]["matched_control_screen_hits"]}/{len(report["controls"])} showed apparent extension. '
        'This is an apparent morphology rate for the matched field sample. An independently labeled set of single stars would be needed to measure a true false-extension rate.', '',
        f'SED follow-through status is `{report["sed"]["status"]}`. ' + report['sed']['reason'], '',
        '## Audit files', '',
        '- [Validated machine-readable results](shape_audit.json)',
        '- [Matched controls](controls.csv)',
        '- [Native data and residuals](residuals.svg)',
        '- [SQLite ledger](progress.sqlite3) · [Integrity check](sqlite_verification.json) · [SHA256SUMS](SHA256SUMS)', '',
        'The run uses the pinned science image, offline network mode, 1.5 CPU cores, a 2 GiB RAM and swap ceiling, and seed 20261213. '
        'Run `bash scripts/run_roman_lmc_source_58_shape.sh` from the repository root to reproduce.', ''])


def report_controls(path, results):
    columns = ['id', 'ra_deg', 'dec_deg', 'brightness_proxy_F062', 'brightness_proxy_F087', 'nearest_arcsec', 'neighbor_count',
               'blue_folds', 'combined_folds', 'A_blue_core_chi2', 'B_blue_core_chi2', 'C_blue_core_chi2',
               'B_blue_delta_core_chi2', 'C_blue_delta_core_chi2', 'A_combined_predictive_chi2',
               'B_combined_predictive_chi2', 'C_combined_predictive_chi2', 'B_combined_delta_bic', 'C_combined_delta_bic']
    with path.open('w', newline='') as handle:
        writer = csv.writer(handle)
        writer.writerow(columns)
        for result in results:
            world = TARGET+np.asarray(result['en_arcsec'])/DEG_TO_TANGENT
            b, c = result['blue_loeo'], result['combined']
            writer.writerow([result['id'], *world, *[result['ab_proxy_anchored_to_target_l4'][f] for f in BLUE],
                             result['nearest_neighbor_arcsec'], result['neighbors_within_1p55_arcsec'], b['n_folds'],
                             c['loeo']['n_folds'], *[b['metrics'][m]['core_chi2'] for m in MODELS],
                             *[b['metrics'][m]['delta_core_chi2_vs_A'] for m in ('B', 'C')],
                             *[c['loeo']['metrics'][m]['chi2'] for m in MODELS],
                             *[c['in_sample'][m]['delta_bic_vs_A'] for m in ('B', 'C')]])


def analyze(visits, inventory, catalog, objects, eligible, record, out):
    if not 10 <= len(objects)-1 <= 15:
        raise ValueError(f'Expected 10–15 matched controls, got {len(objects)-1}')
    with resource_log(out/'resources.csv', working_set_guard=True) as resources:
        for visit in visits:
            print('Training ePSF', visit.band, visit.visit_id, flush=True)
            count = train(visit, objects, record)
            row = next(r for r in inventory if r['visit_id'] == visit.visit_id)
            row['epsf_trainers'] = count
        target, scenes, fits = evaluate_object(visits, objects[0], catalog, record)
        alternate, _, _ = evaluate_object(visits, objects[0], catalog, record, alternate=True)
        controls = []
        for obj in objects[1:]:
            print('Evaluating matched control', obj['id'], flush=True)
            result, _, _ = evaluate_object(visits, obj, catalog, record)
            controls.append(result)
        comparison = control_calibration(target, controls)
        verdict, criteria = adjudicate(target, controls, alternate, comparison)
        record('calibrate_and_adjudicate', 'succeeded', verdict=verdict, criteria=criteria,
               blue_improvement={model: improvement(target, model) for model in ('B', 'C')},
               control_calibration=comparison)
        sed = dict(status='not_run', reason='The morphology did not establish a reproducible point-source decomposition.')
        if verdict in ('POINT_SOURCE', 'RESOLVED_OR_MARGINAL_BLEND'):
            from roman_lmc_source_58_shape_sed import calculate_sed
            sed = calculate_sed(verdict, scenes, fits, catalog, record)
        else:
            record('conditional_sed', 'succeeded', outcome=sed['status'], reason=sed['reason'])
        report_controls(out/'controls.csv', controls)
        svg(out/'residuals.svg', scenes, fits)
    report = dict(schema_version='1.0', run_id=os.environ['ROMAN_SHAPE_RUN'], candidate='LMC1272-field-58',
                  icrs_deg=TARGET.tolist(), program_id=1006, seed=20261213, image=os.environ['ROMAN_VALIDATOR_DIGEST'],
                  tier='TIER_3_EXPLORATORY', verdict=verdict, decision_criteria=criteria, sed=sed,
                  exposures_downloaded=0, input_visits=inventory, usable_visits=len(visits), eligible_controls=eligible,
                  target=target, target_alternate_epsf=alternate, controls=controls, control_calibration=comparison,
                  nearest_catalog_neighbor_arcsec=.733,
                  fixed_scene_cat_en_arcsec=catalog[(np.linalg.norm(catalog, axis=1) > .46)
                                                    & (np.linalg.norm(catalog, axis=1) < 1.70)].tolist(),
                  settings=dict(oversampling=4, source_mask='DQ == 0 and finite data and ERR > 0', evaluation_core_px=5,
                                sky='same first-order plane, refit per visit', model_C='circular Gaussian',
                                crossvalidation_flux='fit per exposure at fixed trained geometry',
                                decision_primary='matched-control blue same-band LOEO core chi-square'),
                  resource_peaks=resources)
    validator = Draft4Validator(load_schema())
    validator.validate(report)
    write_json(out/'shape_audit.json', report)
    record('schema_validation', 'succeeded', schema='source_58_shape_schema.json')
    (out/'README.md').write_text(render(json.loads((out/'shape_audit.json').read_text())))
    record('render', 'succeeded', files=['README.md', 'controls.csv', 'residuals.svg'])


def load_schema():
    path = Path(ROOT/'docs/protocols/source_58_shape_schema.json')
    schema = json.loads(path.read_text())
    Draft4Validator.check_schema(schema)
    return schema
