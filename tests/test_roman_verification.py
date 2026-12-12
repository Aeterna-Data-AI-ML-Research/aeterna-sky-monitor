"""Synthetic verification inputs only. These are not science products."""
import json
import math
from pathlib import Path
import sqlite3
import tempfile
import unittest
from unittest.mock import patch

from jsonschema import ValidationError

import roman_verification as gate
from progress import SCHEMA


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


if __name__ == "__main__":
    unittest.main()
