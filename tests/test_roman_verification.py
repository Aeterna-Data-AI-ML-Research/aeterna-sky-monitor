"""Synthetic verification inputs only. These are not science products."""
import hashlib
import json
import math
from pathlib import Path
import sqlite3
import tempfile
import unittest
from unittest.mock import patch

from jsonschema import ValidationError

import roman_verification as gate
from roman_block_null import block_sign_test
from progress import (SCHEMA, archive_receipt, checkpoint_transaction, network_disabled,
                      parse_sha256sums, require_checkpointed_sqlite, sqlite_sidecars,
                      unique_pairs, verify_archive_digest)


def direction(x, y, sx=.1, sy=.1):
    return dict(dx_px=x, dy_px=y, sigma_x_px=sx, sigma_y_px=sy,
                neighbor_projections=[dict(neighbor_id="east", dx_px=1., dy_px=0.)])


def magnitude(f, mag):
    return dict(filter=f, detected=True, ab_mag=mag, total_err_mag=.2,
                photon_sky_err_mag=.1, neighbor_cov_err_mag=.1, psf_sys_err_mag=.1,
                phase_offset_err_mag=.1)


def sample():
    plan = dict(candidate_id="TEST-ONLY", icrs_coords=dict(ra_deg=0., dec_deg=0., epoch_year=2026.),
                key_color_filters=["F106", "F213"],
                sed_template=dict(model_id="synthetic", ab_mag={"F106": 0, "F213": 0, "F146": 0},
                                  max_chi2=10))
    detector = dict(detector="WFI01", usable_exposures=10,
                    period_hr=dict(value=1., err=.1, unit="h"),
                    semiamplitude_pct=dict(value=1., err=.1, unit="%"),
                    residual_scatter_pct=.1, amplitude_snr=10)
    stages = [
        dict(docker_image_digest="sha256:"+"a"*64, network_disabled=True, cpu_limit=1.5,
             memory_limit_gib=2, peak_memory_mib=55, sqlite_integrity_ok=True,
             archived_files_verified=10, discovery_visit_ids=["a"], holdout_visit_ids=["b"]),
        dict(time_scale="BJD_TDB_MIDPOINT", bjd_converted_count=10, total_exposures_count=10,
             min_edge_margin_px=20, saturation_or_persistence_flagged=False,
             detrending_scatter_check=dict(baseline_scatter_pct=.2, corrected_scatter_pct=.1),
             subpixel_correlation_p=.9, comparison_stars_shared_power_count=0,
             window_function_alias_flagged=False),
        dict(discovery_exposures=1, holdout_exposures=1, per_detector_fits=[detector],
             cross_detector_period_sigma_diff=None, split_window_passed=True, null_test_draws=8192,
             null_test_exceedances=0, trials_factor_n=1, withheld_model_rms_pp=dict(single_frequency=.1),
             selected_complexity_model="single_frequency"),
        dict(per_detector_dia=[dict(detector="WFI01", **direction(-.18, .01),
                                    artificial_source_max_bias_px=.01, jackknife_stable=True)],
             cross_detector_dia_to_dia=None, aperture_sweep_amplitude_range_pct=[1., 1.1],
             neighbor_10pct_injection_bleed_pp=.05, neighbors_favoring_waveform_count=0,
             strict_mask_check=dict(performed=True, shifted_period_hr=1., alias_cycle_offset=0,
                                    min_snr=8.)),
        dict(kernel_name="Matern32", gp_timescale_degenerate_with_period=False,
             gp_hyperparameters_by_detector=[dict(detector="WFI01", sigma_gp=.1, rho_gp_hr=.1,
                                                 sigma_white=.2)],
             phase_consistency_cycles=dict(value=0., err=.1, unit="cycles"),
             binary_2p_odd_even_diff_pp=dict(value=0., err=.1, unit="pp"),
             alias_hypotheses=[dict(period_hr=1., primary_weight=1., strict_mask_weight=1.)],
             weights_are_conditional_only=True),
        dict(n_exposures_per_filter=dict(F106=1, F213=2, F146=3),
             scene_components_count=3, joint_multidither_forced_astrometry=True, oversampled_psf_used=True,
             filter_measurements=[magnitude("F106", 20.), magnitude("F213", 20.2), magnitude("F146", 19.8)],
             excluded_neighbor_catalog_photometry=[], hst_jwst_archive_overlap=False,
             excluded_physical_classes=[], viable_physical_classes=["synthetic"]),
        dict(catalogs_queried_count=12, association_cone_arcsec=2, context_cone_arcsec=5,
             known_variable_matches_within_association_cone=0, nearest_catalog_source_arcsec=None,
             period_or_2p_match_in_context_cone=False)]
    return plan, [dict(s, status="PASS", sqlite_run_id=i+1) for i,s in enumerate(stages)]


def seal(root, plan, stages):
    root.mkdir()
    (root/"run.json").write_text(json.dumps(plan))
    db = sqlite3.connect(root/"progress.sqlite3")
    db.executescript(SCHEMA)
    for k, stage in zip(gate.STAGES, stages):
        path = root / (k + ".json")
        path.write_text(json.dumps(stage))
        db.execute("INSERT INTO runs(job,status) VALUES (?,'succeeded')", (k,))
        db.execute("INSERT INTO events(run_id,stage,status,details) VALUES (?,?,'succeeded',?)",
                   (stage["sqlite_run_id"], k, json.dumps({"sha256":gate.digest(path)})))
    db.commit()
    db.close()
    manifest = "".join(f"{gate.digest(p)}  {p.name}\n" for p in sorted(root.iterdir()))
    (root/"SHA256SUMS").write_text(manifest)


class Verification(unittest.TestCase):
    def setUp(self):
        temp = tempfile.TemporaryDirectory()
        self.addCleanup(temp.cleanup)
        self.root = Path(temp.name) / "input"
        self.out = self.root.parent / "out"
        self.plan, self.stages = sample()

    def execute(self):
        seal(self.root, self.plan, self.stages)
        return gate.verify(self.root, self.out)

    def test_no_radial_kill_and_all_band_sed(self):
        receipt = self.execute()
        self.assertTrue(receipt["stage_7_decision"]["publication_ready"])
        q = receipt[gate.STAGES[5]]
        self.assertTrue(q["exposure_count_ceiling"])
        self.assertEqual(q["evaluation_mode"], "FULL_SED")
        self.assertEqual(q["sed_fit"]["dof"], 2)
        self.assertAlmostEqual(q["sed_fit"]["chi2"], 2.)
        self.assertEqual((self.out/"summary.md").read_text(), gate.summary(receipt))
        with sqlite3.connect(self.out/"progress.sqlite3") as db:
            self.assertEqual(db.execute("SELECT stage FROM events ORDER BY id DESC LIMIT 2").fetchall(),
                             [("summary",), ("receipt_validated",)])

    def test_projection_sign_significance_and_strict_boundaries(self):
        for x, sx, flag in [(.15, .05, False), (.16, .08, False), (.16, .079, True),
                            (-.18, .06, False), (.19, .10, False)]:
            row = direction(x, 0, sx)
            gate.dia(row)
            self.assertEqual(row["points_toward_bright_neighbor"], flag)
        for p in [.00269, .00271, 1.]:
            row = direction(0, .1*math.sqrt(-2*math.log(p)))
            gate.dia(row)
            self.assertEqual(row["inconsistent_with_zero"], p < .0027)
        with self.assertRaises(ValueError):
            gate.dia(direction(0, 0, 0))

    def test_tie_and_directed_kill_before_other_files(self):
        self.stages = self.stages[:4]
        loc = self.stages[3]
        loc["per_detector_dia"].append(dict(loc["per_detector_dia"][0], detector="WFI02"))
        loc["cross_detector_dia_to_dia"] = dict(direction(.17, 0, .07), from_detector="WFI01",
                                                 to_detector="WFI02", reference_stars=12)
        data = self.execute()
        self.assertEqual(data[gate.STAGES[3]]["status"], "FAIL")
        self.assertEqual(data[gate.STAGES[4]]["status"], "SKIPPED")
        self.assertEqual(data["stage_7_decision"]["tier"], "TIER_4_REJECTED")

    def test_2d_alone_warns(self):
        self.stages[3]["per_detector_dia"][0].update(dy_px=.5)
        self.assertEqual(self.execute()[gate.STAGES[3]]["status"], "WARN")

    def test_early_stop(self):
        self.stages = self.stages[:2]
        self.stages[1]["bjd_converted_count"] = 9
        receipt = self.execute()
        self.assertEqual(receipt[gate.STAGES[1]]["status"], "FAIL")
        self.assertEqual(receipt[gate.STAGES[2]]["status"], "SKIPPED")

    def test_disjointness(self):
        self.stages = self.stages[:1]
        self.stages[0]["holdout_visit_ids"] = ["a"]
        self.assertEqual(self.execute()[gate.STAGES[0]]["status"], "FAIL")

    def test_exact_resolution_boundaries(self):
        for blocks, modes, wanted in [(4, 1, "UNDERPOWERED"), (7, 1, "PASS"),
                                      (7, 2, "UNDERPOWERED"), (8, 2, "PASS")]:
            fit = block_sign_test(list(range(blocks)), [1.]*blocks, modes=modes)
            self.assertEqual(fit["outcome"], wanted)
            self.assertEqual(fit["draws"], 2**blocks)
            self.assertEqual(fit["p"], 2**-blocks)
        fit = block_sign_test(list(range(8)), [1.]*7+[0.], modes=2)
        self.assertEqual(fit["outcome"], "UNDERPOWERED")
        self.assertEqual(fit["active_blocks"], 7)

    def test_v2_underpowered_receipt(self):
        self.plan["schema_version"] = "2026.2"
        s = self.stages[2]
        s.update(block_null_tests=[block_sign_test(list(range(4)), [1.]*4)],
                 null_test_draws=16, null_test_exceedances=1)
        g = self.execute()
        self.assertEqual(g[gate.STAGES[2]]["status"], "UNDERPOWERED")
        self.assertFalse(g["stage_7_decision"]["publication_ready"])

    def test_v2_exact_pass_below_8192_draws(self):
        self.plan["schema_version"] = "2026.2"
        self.stages[2].update(block_null_tests=[block_sign_test(list(range(7)), [1.]*7)],
                              null_test_draws=128, null_test_exceedances=1)
        self.assertEqual(self.execute()[gate.STAGES[2]]["status"], "PASS")

    def revised_input(self):
        self.plan.update(schema_version="2026.2", policy_revision="2026.2.1")
        null = block_sign_test(list(range(7)), [1.]*7)
        self.stages[2].update(block_null_tests=[null], null_test_draws=128, null_test_exceedances=1)
        self.stages[1]["persistence_history"] = dict(
            lookback_minutes=30, expected_checks=100, verified_checks=95, prior_saturation_hits=0,
            prior_persistence_hits=0,
            current_saturation_hits=0, current_persistence_hits=0, clean_history_checks=[
                dict(cohort=1, full_amplitude_pp=1., clean_amplitude_pp=.90, training_visits=20,
                     holdout_visits=20, block_test=null)])
        self.stages[4]["alias_hypotheses"] = [
            dict(period_hr=1., primary_weight=.91, strict_mask_weight=.90),
            dict(period_hr=1.02, primary_weight=.09, strict_mask_weight=.10)]
        loc = self.stages[3]
        loc["per_detector_dia"][0].update(dx_px=-.14, sigma_x_px=.01)
        loc.update(neighbor_10pct_injection_bleed_pp=5., target_semiamplitude_pp=1.,
                   required_neighbor_ids=["east"], neighbor_constraints=[
                       dict(neighbor_id="east", period_hr=p, transfer_coeff=.1, neighbor_95pct_ul_pp=.9)
                       for p in (1., 1.02)])

    def current_input(self, policy="2026.2.3"):
        self.revised_input()
        self.plan["policy_revision"] = policy
        if policy == gate.POLICY_REVISION:
            self.plan["schema_version"] = "2026.4"
        check = self.stages[1]["persistence_history"]["clean_history_checks"][0]
        check.update(clean_amplitude_pp=.97, alias_weights=[dict(period_hr=1., full_weight=1., clean_weight=1.)])

    def v20264_input(self, *, freeze=False, coverage=95, blocks=8, offset=-0.05,
                     leakage_ul=0.4, independent=False, locked=False, joint=False,
                     classes=None, primary_weight=0.96):
        self.current_input(gate.POLICY_REVISION)
        null = block_sign_test(list(range(blocks)), [1.] * blocks)
        self.stages[2].update(block_null_tests=[null], null_test_draws=null["draws"],
                              null_test_exceedances=null["exceedances"],
                              reference_stars_passing=0, independent_epoch_or_detector=independent)
        hist = self.stages[1]["persistence_history"]
        hist["verified_checks"] = coverage
        hist["clean_history_checks"][0].update(
            block_test=null, clean_amplitude_pp=.97, full_amplitude_pp=1.)
        self.stages[0]["precommitted_freeze_verified"] = freeze
        loc = self.stages[3]
        loc["per_detector_dia"][0].update(dx_px=offset, sigma_x_px=.02, dy_px=0., sigma_y_px=.02)
        loc["neighbor_constraints"] = [
            dict(neighbor_id="east", period_hr=p, transfer_coeff=.1, neighbor_95pct_ul_pp=leakage_ul)
            for p in (1., 1.02)]
        if independent:
            row = dict(loc["per_detector_dia"][0], detector="WFI02")
            loc["per_detector_dia"].append(row)
            loc["cross_detector_dia_to_dia"] = dict(
                direction(offset, 0, .02), from_detector="WFI01", to_detector="WFI02",
                reference_stars=12)
        self.stages[4].update(
            multi_epoch_phase_locked=locked,
            alias_hypotheses=[dict(period_hr=1., primary_weight=primary_weight, strict_mask_weight=primary_weight),
                              dict(period_hr=1.02, primary_weight=round(1 - primary_weight, 12),
                                   strict_mask_weight=round(1 - primary_weight, 12))])
        self.stages[5]["joint_multidither_forced_astrometry"] = joint
        self.stages[5]["stellar_photometric_consistency"] = True
        self.stages[5]["detector_only_chromatic_artifact"] = False
        if classes is not None:
            self.stages[5]["viable_physical_classes"] = classes

    def morphology_input(self, n):
        self.current_input()
        self.plan["requires_morphology"] = True
        self.stages[3]["morphology_scene_scaling"] = dict(
            stamp=dict(baseline_chi2=1000., residual_dof=100, n_effective=120),
            core=dict(baseline_chi2=300., residual_dof=30, n_effective=40),
            held_out_baseline_core_chi2_nu=10., point_prediction_stable=True,
            alternatives=[dict(model=model, stamp=dict(raw_delta_chi2=stamp, delta_parameters=2),
                               core=dict(raw_delta_chi2=core, delta_parameters=2),
                               held_out_core_delta_chi2=held, same_filter_stable=True,
                               cross_filter_stable=True, alternate_epsf_stable=True, geometry_resolved=True)
                          for model, stamp, core, held in [("B", -500., -200., -90.), ("C", -20., -10., -5.)]],
            controls=[dict(control_id=str(i), baseline_core_chi2_nu=2., model_B_held_out_core_delta_chi2=-5.,
                           model_C_held_out_core_delta_chi2=-5.) for i in range(n)])

    def test_current_crowded_scene_scaling_and_small_control_veto(self):
        self.morphology_input(13)
        receipt = self.execute()
        stage = receipt[gate.STAGES[3]]
        audit = stage["morphology_scene_scaling"]
        self.assertEqual(stage["status"], "WARN")
        self.assertFalse(audit["control_power_sufficient"])
        self.assertEqual(audit["verdict"], "INCONCLUSIVE_PSF_LIMITED")
        b = audit["alternatives"][0]
        self.assertAlmostEqual(b["stamp"]["scaled_delta_bic_eff"], -50 + 2*math.log(120))
        self.assertAlmostEqual(b["core"]["scaled_delta_bic_eff"], -20 + 2*math.log(40))
        self.assertEqual(b["scaled_held_out_core_delta_chi2"], -9.)
        self.assertAlmostEqual(b["empirical_tail_p"], 1/14)
        self.assertIn("Crowded-scene morphology", (self.out/"summary.md").read_text())

    def test_current_crowded_scene_uses_matched_control_tail(self):
        self.morphology_input(25)
        stage = self.execute()[gate.STAGES[3]]
        audit = stage["morphology_scene_scaling"]
        self.assertTrue(audit["control_power_sufficient"])
        self.assertEqual(audit["verdict"], "RESOLVED_OR_MARGINAL_BLEND")
        self.assertAlmostEqual(audit["alternatives"][0]["empirical_tail_p"], 1/26)
        self.assertEqual(stage["status"], "PASS")

    def test_current_clean_history_alias_shift_warns_and_discloses_subpixel_alias(self):
        self.current_input()
        check = self.stages[1]["persistence_history"]["clean_history_checks"][0]
        check["alias_weights"] = [dict(period_hr=1., full_weight=.90, clean_weight=.87),
                                  dict(period_hr=1.02, full_weight=.10, clean_weight=.13)]
        self.stages[4]["alias_hypotheses"] = [dict(period_hr=1., primary_weight=.94, strict_mask_weight=.94,
                                                   subpixel_corrected_weight=.89),
                                            dict(period_hr=1.02, primary_weight=.06, strict_mask_weight=.06,
                                                 subpixel_corrected_weight=.11)]
        receipt = self.execute()
        self.assertEqual(receipt[gate.STAGES[1]]["status"], "WARN")
        self.assertEqual(receipt[gate.STAGES[4]]["alias_periods_to_report_hr"], [1., 1.02])

    def test_current_requires_morphology_when_frozen(self):
        self.current_input()
        self.plan["requires_morphology"] = True
        self.assertEqual(self.execute()[gate.STAGES[3]]["status"], "WARN")

    def test_current_null_draw_floor(self):
        self.current_input()
        self.stages[2]["block_null_tests"] = [block_sign_test(list(range(15)), [1.]*15, draws=8192)]
        with self.assertRaisesRegex(ValueError, "Incorrect null enumeration"):
            self.execute()

    def test_revised_tier_1a_centroid_path_and_alias_disclosure(self):
        self.revised_input()
        self.stages[5].update(status="UNAVAILABLE", reason="Classification precision limited.")
        receipt = self.execute()
        self.assertEqual(receipt["stage_7_decision"]["tier"], "TIER_1A_CONFIRMED_VARIABLE")
        self.assertFalse(receipt["stage_7_decision"]["classification_ready"])
        row = receipt[gate.STAGES[3]]["per_detector_dia"][0]
        self.assertTrue(row["passed"] and row["inconsistent_with_zero"])
        self.assertEqual(receipt[gate.STAGES[4]]["alias_periods_to_report_hr"], [1., 1.02])
        self.assertIn("1.02000000 h", (self.out/"summary.md").read_text())

    def test_revised_tier_1b(self):
        self.revised_input()
        receipt = self.execute()
        self.assertEqual(receipt["stage_7_decision"]["tier"], "TIER_1B_CLASSIFIED_DISCOVERY")
        self.assertTrue(receipt["stage_7_decision"]["classification_ready"])

    def test_revised_coverage_below_95_percent(self):
        self.revised_input()
        self.stages[1]["persistence_history"]["verified_checks"] = 94
        self.assertEqual(self.execute()[gate.STAGES[1]]["status"], "WARN")

    def test_revised_missing_alias_limit(self):
        self.revised_input()
        self.stages[3]["neighbor_constraints"].pop()
        receipt = self.execute()
        self.assertEqual(receipt[gate.STAGES[3]]["status"], "WARN")
        self.assertFalse(receipt["stage_7_decision"]["publication_ready"])

    def test_revised_leakage_equal_to_budget_preserves_priority_hold(self):
        self.revised_input()
        self.stages[3]["neighbor_constraints"][0]["neighbor_95pct_ul_pp"] = 1.
        self.stages[5].update(status="UNAVAILABLE", reason="Classification precision limited.")
        self.plan.update(preregistration_commit_sha="1234567", preregistration_file_sha256="a"*64)
        receipt = self.execute()
        self.assertEqual(receipt[gate.STAGES[3]]["status"], "WARN")
        self.assertEqual(receipt["stage_7_decision"]["tier"], "TIER_2_PRIORITY_HOLD")

    def test_revised_catalog_veto_precedes_split_tier(self):
        self.revised_input()
        self.stages[6]["known_variable_matches_within_association_cone"] = 1
        self.assertEqual(self.execute()["stage_7_decision"]["tier"], "TIER_4_REJECTED")

    def test_clean_exit_missing_model(self):
        self.plan.pop("sed_template")
        q = self.execute()[gate.STAGES[5]]
        self.assertEqual(q["status"], "WARN")
        self.assertIsNone(q["sed_fit"])

    def test_nonkey_singleton(self):
        self.stages[5]["n_exposures_per_filter"].update(F106=2, F146=1)
        self.assertEqual(self.execute()[gate.STAGES[5]]["evaluation_mode"], "STANDARD")

    def test_zero_and_missing_counts(self):
        self.stages[5]["n_exposures_per_filter"]["F213"] = 0
        with self.assertRaisesRegex(ValueError, "Detection without"):
            self.execute()
        self.assertFalse((self.out/"summary.md").exists())

    def test_skip_undetected_in_sed(self):
        self.stages[5]["filter_measurements"][2].update(detected=False, ab_mag=None, total_err_mag=None)
        q = self.execute()[gate.STAGES[5]]
        self.assertEqual(q["sed_fit"]["filters"], ["F106", "F213"])
        self.assertAlmostEqual(q["sed_fit"]["chi2"], .5)

    def test_no_radial_rejection_override(self):
        self.stages[3].update(status="FAIL", reason="radius only")
        with self.assertRaisesRegex(ValueError, "Localization vetoes"):
            self.execute()

    def test_schema_blocks_inconsistent_decision_and_flags(self):
        data = self.execute()
        validator = gate.Draft202012Validator(gate.decode(gate.SCHEMA.read_text()))
        dia = data[gate.STAGES[3]]["per_detector_dia"][0]
        dia["inconsistent_with_zero"] = True
        self.assertFalse(validator.is_valid(data))
        dia["inconsistent_with_zero"] = False
        data[gate.STAGES[5]]["sed_fit"] = None
        self.assertFalse(validator.is_valid(data))
        data[gate.STAGES[5]].update(status="WARN", reason="No SED")
        self.assertFalse(validator.is_valid(data))

    def test_bad_schema_never_renders(self):
        self.stages[4]["weights_are_conditional_only"] = False
        with patch.object(gate,"summary") as render, self.assertRaises(ValidationError):
            self.execute()
        render.assert_not_called()
        self.assertFalse((self.out/"summary.md").exists())
        self.assertTrue((self.out/"gate_receipt.json").exists())

    def test_tampered_artifact(self):
        seal(self.root, self.plan, self.stages)
        (self.root/(gate.STAGES[3]+".json")).write_text("{}")
        with self.assertRaises(ValueError):
            gate.verify(self.root, self.out)
        self.assertFalse((self.out/"summary.md").exists())

    def test_extra_unlisted_file_rejected(self):
        seal(self.root, self.plan, self.stages)
        (self.root/"bonus.txt").write_text("not in the manifest")
        with self.assertRaisesRegex(ValueError, "every delivered artifact"):
            gate.verify(self.root, self.out)

    def test_unread_sha256sums_row_rejected(self):
        seal(self.root, self.plan, self.stages)
        extra = self.root / "bonus.json"
        extra.write_text("{}")
        (self.root/"SHA256SUMS").write_text(
            (self.root/"SHA256SUMS").read_text() + f"{gate.digest(extra)}  {extra.name}\n")
        with self.assertRaisesRegex(ValueError, "not a verification input"):
            gate.verify(self.root, self.out)

    def test_path_escape_in_sha256sums(self):
        seal(self.root, self.plan, self.stages)
        (self.root/"SHA256SUMS").write_text("a"*64 + "  ../run.json\n")
        with self.assertRaisesRegex(ValueError, "relative"):
            gate.verify(self.root, self.out)

    def test_absolute_sha256sums_name(self):
        with self.assertRaisesRegex(ValueError, "relative"):
            parse_sha256sums("a"*64 + "  /etc/passwd\n")

    def test_binary_sha256sums_marker_rejected(self):
        with self.assertRaises(ValueError):
            parse_sha256sums("a"*64 + "  *run.json\n")

    def test_duplicate_sha256sums_rejected(self):
        line = "a"*64 + "  run.json\n"
        with self.assertRaisesRegex(ValueError, "Duplicate"):
            parse_sha256sums(line + line)

    def test_journal_sidecar_rejected(self):
        seal(self.root, self.plan, self.stages)
        (self.root/"progress.sqlite3-journal").write_bytes(b"hot")
        with self.assertRaisesRegex(ValueError, "checkpointed"):
            gate.verify(self.root, self.out)

    def test_wal_and_shm_sidecars_rejected(self):
        path = self.root.parent / "progress.sqlite3"
        path.write_bytes(b"x")
        (self.root.parent / "progress.sqlite3-wal").write_bytes(b"w")
        (self.root.parent / "progress.sqlite3-shm").write_bytes(b"s")
        self.assertEqual(len(sqlite_sidecars(path)), 2)
        with self.assertRaisesRegex(ValueError, "checkpointed"):
            require_checkpointed_sqlite(path)

    def test_later_stage_file_after_hard_stop(self):
        self.stages = self.stages[:2]
        self.stages[1]["bjd_converted_count"] = 9
        seal(self.root, self.plan, self.stages)
        extra = self.root / (gate.STAGES[2] + ".json")
        extra.write_text("{}")
        (self.root/"SHA256SUMS").write_text(
            (self.root/"SHA256SUMS").read_text() + f"{gate.digest(extra)}  {extra.name}\n")
        with self.assertRaisesRegex(ValueError, "Do not supply"):
            gate.verify(self.root, self.out)

    def test_conflicting_ledger_hashes_fail(self):
        seal(self.root, self.plan, self.stages)
        db = sqlite3.connect(self.root/"progress.sqlite3")
        db.execute("INSERT INTO events (run_id, stage, status, details) VALUES (1, ?, 'succeeded', ?)",
                   (gate.STAGES[0], json.dumps({"sha256": "b"*64})))
        db.commit()
        db.close()
        (self.root/"SHA256SUMS").write_text(
            "".join(f"{gate.digest(p)}  {p.name}\n" for p in sorted(self.root.iterdir())
                    if p.name != "SHA256SUMS"))
        with self.assertRaisesRegex(ValueError, "ledger digest"):
            gate.verify(self.root, self.out)

    def test_revised_stage_5_fail_is_not_tier_1a(self):
        self.revised_input()
        self.stages[5].update(status="FAIL", reason="Physics stage failed.")
        receipt = self.execute()
        self.assertNotIn(receipt["stage_7_decision"]["tier"],
                         {"TIER_1A_CONFIRMED_VARIABLE", "TIER_1B_CLASSIFIED_DISCOVERY"})

    def test_publication_ready_still_requires_human_review(self):
        self.revised_input()
        receipt = self.execute()
        decision = receipt["stage_7_decision"]
        self.assertTrue(decision["publication_ready"])
        self.assertIn("human review", decision["recommended_next_action"])

    def test_duplicate_ids_within_discovery(self):
        self.stages = self.stages[:1]
        self.stages[0]["discovery_visit_ids"] = ["01", "01"]
        self.stages[0]["holdout_visit_ids"] = ["02"]
        self.assertEqual(self.execute()[gate.STAGES[0]]["status"], "FAIL")

    def test_leading_zeros_are_distinct_string_ids(self):
        self.stages[0]["discovery_visit_ids"] = ["01"]
        self.stages[0]["holdout_visit_ids"] = ["1"]
        stage = self.execute()[gate.STAGES[0]]
        self.assertEqual(stage["status"], "PASS")
        self.assertEqual(stage["duplicate_exposures_count"], 0)

    def test_writer_uses_delete_journal(self):
        path = self.root.parent / "live.sqlite3"
        with checkpoint_transaction(path) as database:
            database.execute("CREATE TABLE t (x INTEGER)")
            database.execute("INSERT INTO t VALUES (1)")
        self.assertEqual(sqlite_sidecars(path), [])
        with sqlite3.connect(path) as database:
            self.assertEqual(database.execute("PRAGMA journal_mode").fetchone()[0].lower(), "delete")

    def test_network_disabled_is_fail_closed(self):
        with patch.dict("os.environ"):
            import os
            os.environ.pop("ROMAN_NETWORK_DISABLED", None)
            self.assertFalse(network_disabled())
        with patch.dict("os.environ", {"ROMAN_NETWORK_DISABLED": "0"}):
            self.assertFalse(network_disabled())
        with patch.dict("os.environ", {"ROMAN_NETWORK_DISABLED": "1"}):
            self.assertTrue(network_disabled())
        with patch.dict("os.environ", {"ROMAN_NETWORK_DISABLED": "true"}):
            self.assertTrue(network_disabled())

    def test_archive_receipt_never_treats_etag_as_sha256(self):
        receipt = archive_receipt({"url": "https://bucket.amazonaws.com/a.asdf",
                                   "etag": "a"*64, "md5": "b"*32})
        self.assertIsNone(receipt["sha256"])
        self.assertEqual(receipt["etag"], "a"*64)
        with self.assertRaisesRegex(ValueError, "does not match"):
            verify_archive_digest("c"*64, {"sha256": "d"*64})
        verify_archive_digest("d"*64, {"sha256": "d"*64})
        with self.assertRaisesRegex(ValueError, "no SHA-256 or MD5"):
            verify_archive_digest("d"*64, {"etag": "a"*32})
        with self.assertRaisesRegex(ValueError, "MD5 cannot be checked"):
            verify_archive_digest("d"*64, {"md5": "b"*32})
        verify_archive_digest("d"*64, {"md5": hashlib.md5(b"asdf").hexdigest()}, body=b"asdf")

    def test_unique_json_pairs(self):
        unique_pairs([("a", 1), ("b", 2)])
        with self.assertRaisesRegex(ValueError, "Duplicate"):
            unique_pairs([("a", 1), ("a", 2)])

    def test_v202623_stage0_warn_skipped_is_unverified(self):
        self.current_input()
        self.stages = self.stages[:1]
        self.stages[0].update(status="WARN", reason="No candidate-specific freeze.")
        receipt = self.execute()
        self.assertEqual(receipt[gate.STAGES[0]]["status"], "WARN")
        for key in gate.STAGES[1:]:
            self.assertEqual(receipt[key]["status"], "SKIPPED")
        self.assertEqual(receipt["stage_7_decision"]["tier"], "UNVERIFIED")
        self.assertFalse(receipt["stage_7_decision"]["publication_ready"])

    def test_v202623_stage1_fail_skipped_is_tier4(self):
        self.current_input()
        self.stages = self.stages[:2]
        self.stages[1]["bjd_converted_count"] = 9
        receipt = self.execute()
        self.assertEqual(receipt[gate.STAGES[1]]["status"], "FAIL")
        self.assertEqual(receipt[gate.STAGES[2]]["status"], "SKIPPED")
        self.assertEqual(receipt["stage_7_decision"]["tier"], "TIER_4_REJECTED")
        self.assertFalse(receipt["stage_7_decision"]["publication_ready"])

    def test_v202623_stage0_warn_executed_caps_at_tier3(self):
        self.current_input()
        self.stages[0].update(status="WARN", reason="No candidate-specific freeze.")
        receipt = self.execute()
        self.assertEqual(receipt[gate.STAGES[0]]["status"], "WARN")
        self.assertTrue(all(receipt[k]["status"] != "SKIPPED" for k in gate.STAGES[1:]))
        self.assertEqual(receipt["stage_7_decision"]["tier"], "TIER_3_EXPLORATORY")
        self.assertFalse(receipt["stage_7_decision"]["publication_ready"])

    def test_v202623_executed_warn_unavailable_is_tier3(self):
        self.current_input()
        self.stages[1]["persistence_history"]["verified_checks"] = 94
        self.stages[5].update(status="UNAVAILABLE", reason="No forced color.")
        receipt = self.execute()
        self.assertEqual(receipt[gate.STAGES[0]]["status"], "PASS")
        self.assertEqual(receipt[gate.STAGES[1]]["status"], "WARN")
        self.assertEqual(receipt[gate.STAGES[5]]["status"], "UNAVAILABLE")
        self.assertTrue(all(receipt[k]["status"] != "SKIPPED" for k in gate.STAGES))
        self.assertEqual(receipt["stage_7_decision"]["tier"], "TIER_3_EXPLORATORY")
        self.assertFalse(receipt["stage_7_decision"]["publication_ready"])

    def test_v202623_tier1_and_tier2_promotion(self):
        self.current_input()
        self.stages[5].update(status="UNAVAILABLE", reason="Classification precision limited.")
        receipt = self.execute()
        self.assertEqual(receipt["stage_7_decision"]["tier"], "TIER_1A_CONFIRMED_VARIABLE")
        self.assertTrue(receipt["stage_7_decision"]["publication_ready"])
        self.assertFalse(receipt["stage_7_decision"]["classification_ready"])

        self.setUp()
        self.current_input()
        receipt = self.execute()
        self.assertEqual(receipt["stage_7_decision"]["tier"], "TIER_1B_CLASSIFIED_DISCOVERY")
        self.assertTrue(receipt["stage_7_decision"]["classification_ready"])

        self.setUp()
        self.current_input()
        self.stages[3]["neighbor_constraints"][0]["neighbor_95pct_ul_pp"] = 1.
        self.stages[5].update(status="UNAVAILABLE", reason="Classification precision limited.")
        self.plan.update(preregistration_commit_sha="1234567", preregistration_file_sha256="a" * 64)
        receipt = self.execute()
        self.assertEqual(receipt[gate.STAGES[3]]["status"], "WARN")
        self.assertEqual(receipt["stage_7_decision"]["tier"], "TIER_2_PRIORITY_HOLD")

    def test_v202622_stage0_warn_still_tier3(self):
        self.current_input()
        self.plan["policy_revision"] = "2026.2.2"
        self.stages = self.stages[:1]
        self.stages[0].update(status="WARN", reason="No candidate-specific freeze.")
        receipt = self.execute()
        self.assertEqual(receipt["stage_7_decision"]["tier"], "TIER_3_EXPLORATORY")

    def test_v20264_tier1_confirmed(self):
        self.v20264_input(freeze=True, independent=True, locked=True, joint=True, classes=["pulsator"])
        receipt = self.execute()
        decision = receipt["stage_7_decision"]
        self.assertEqual(decision["tier"], "TIER_1_CONFIRMED")
        self.assertTrue(decision["publication_ready"])
        self.assertEqual(decision["publication_scope"], "MULTI_EPOCH_CONFIRMED")
        self.assertEqual(decision["classification_status"], "CLASSIFIED")
        self.assertEqual([receipt[k]["status"] for k in gate.STAGES], ["PASS"] * 7)

    def test_v20264_tier2_verified_open_class_does_not_downgrade(self):
        self.v20264_input(classes=["binary", "pulsator"])
        receipt = self.execute()
        decision = receipt["stage_7_decision"]
        self.assertEqual(decision["tier"], "TIER_2_VERIFIED")
        self.assertTrue(decision["publication_ready"])
        self.assertEqual(decision["publication_scope"], "SINGLE_EPOCH_VERIFIED")
        self.assertEqual(decision["classification_status"], "OPEN_DEGENERATE")
        self.assertEqual(receipt[gate.STAGES[0]]["status"], "PASS_SINGLE_EPOCH")
        self.assertEqual(receipt[gate.STAGES[5]]["status"], "PASS_SINGLE_EPOCH")
        self.assertEqual(receipt[gate.STAGES[6]]["status"], "PASS")

    def test_v20264_tier3_exploratory(self):
        self.v20264_input(primary_weight=0.80, classes=["pulsator"])
        receipt = self.execute()
        self.assertEqual(receipt[gate.STAGES[4]]["status"], "WARN")
        self.assertEqual(receipt["stage_7_decision"]["tier"], "TIER_3_EXPLORATORY")
        self.assertFalse(receipt["stage_7_decision"]["publication_ready"])

    def test_v20264_tier4_rejected(self):
        self.v20264_input()
        self.stages[6]["known_variable_matches_within_association_cone"] = 1
        receipt = self.execute()
        self.assertEqual(receipt["stage_7_decision"]["tier"], "TIER_4_REJECTED")
        self.assertFalse(receipt["stage_7_decision"]["publication_ready"])

    def test_v20264_unverified_core_underpowered(self):
        self.v20264_input()
        weak = block_sign_test(list(range(4)), [1.] * 4)
        self.stages[2].update(block_null_tests=[weak], null_test_draws=weak["draws"],
                              null_test_exceedances=weak["exceedances"])
        receipt = self.execute()
        self.assertEqual(receipt[gate.STAGES[2]]["status"], "UNDERPOWERED")
        self.assertEqual(receipt["stage_7_decision"]["tier"], "UNVERIFIED")
        self.assertFalse(receipt["stage_7_decision"]["publication_ready"])

    def test_v20264_unverified_core_skipped(self):
        self.v20264_input()
        self.stages = self.stages[:1]
        self.stages[0].update(status="WARN", reason="No candidate-specific freeze.")
        receipt = self.execute()
        self.assertEqual(receipt[gate.STAGES[0]]["status"], "PASS_SINGLE_EPOCH")
        self.assertEqual(receipt[gate.STAGES[1]]["status"], "SKIPPED")
        self.assertEqual(receipt["stage_7_decision"]["tier"], "UNVERIFIED")

    def test_v20264_free_phase_scatter_does_not_block_tier2(self):
        self.v20264_input(classes=["binary", "pulsator"])
        self.stages[3]["per_detector_dia"][0]["jackknife_stable"] = False
        receipt = self.execute()
        self.assertEqual(receipt[gate.STAGES[3]]["status"], "PASS_SINGLE_EPOCH")
        self.assertIn("logged diagnostic", receipt[gate.STAGES[3]]["reason"])
        self.assertEqual(receipt["stage_7_decision"]["tier"], "TIER_2_VERIFIED")

    def test_v20264_second_detector_requires_frozen_waveform_tie(self):
        self.v20264_input(classes=["pulsator"])
        loc = self.stages[3]
        loc["per_detector_dia"].append(dict(loc["per_detector_dia"][0], detector="WFI02"))
        loc["cross_detector_dia_to_dia"] = None
        receipt = self.execute()
        self.assertEqual(receipt[gate.STAGES[3]]["status"], "WARN")
        self.assertEqual(receipt["stage_7_decision"]["tier"], "TIER_3_EXPLORATORY")

    def test_v20264_faint_band_sky_mask_does_not_block_tier2(self):
        self.v20264_input(classes=["binary", "pulsator"])
        self.stages[5].update(status="WARN", reason="F213 sky-mask spread.",
                              faint_band_sky_mask_spread=True)
        receipt = self.execute()
        self.assertEqual(receipt[gate.STAGES[5]]["status"], "PASS_SINGLE_EPOCH")
        self.assertEqual(receipt["stage_7_decision"]["tier"], "TIER_2_VERIFIED")
        self.assertEqual(receipt["stage_7_decision"]["classification_status"], "OPEN_DEGENERATE")

    def test_v20264_supplemental_holdout_clears_single_epoch(self):
        self.v20264_input(classes=["pulsator"])
        self.stages[2]["split_window_passed"] = False
        self.stages[2]["supplemental_holdout"] = True
        receipt = self.execute()
        self.assertEqual(receipt[gate.STAGES[2]]["status"], "PASS_SINGLE_EPOCH")
        self.assertEqual(receipt["stage_7_decision"]["tier"], "TIER_2_VERIFIED")

    def test_v20264_seven_block_off_epoch_is_multi_epoch_pass(self):
        self.v20264_input(freeze=True, independent=True, locked=True, joint=True, classes=["pulsator"])
        off = block_sign_test(list(range(7)), [1.] * 7, modes=1)
        self.stages[2]["preregistered_off_epoch"] = dict(
            active_blocks=off["active_blocks"], occupied_blocks=off["occupied_blocks"],
            adjusted_p=off["adjusted_p"], independent_dates=7)
        receipt = self.execute()
        self.assertEqual(receipt[gate.STAGES[2]]["status"], "PASS")
        self.assertEqual(receipt["stage_7_decision"]["tier"], "TIER_1_CONFIRMED")


if __name__ == "__main__":
    unittest.main()
