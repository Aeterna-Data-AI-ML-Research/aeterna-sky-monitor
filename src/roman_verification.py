"""Offline finalizer for Roman candidate verification runs."""

import argparse
import hashlib
import json
import math
import os
import sqlite3
from contextlib import closing
from pathlib import Path

from jsonschema import Draft202012Validator

from progress import parse_sha256sums, progress_run, require_checkpointed_sqlite, sealed_files


SCHEMA = Path(__file__).resolve().parents[1] / "docs/protocols/gate_schema.json"
STAGES = ("stage_0_provenance", "stage_1_hygiene", "stage_2_persistence",
          "stage_3_localization", "stage_4_timing_gp", "stage_5_multiband_physics",
          "stage_6_catalog_novelty")
KILL = {1, 2, 3, 6}
POLICY_REVISION = "2026.4"
HISTORICAL_POLICIES = {"2026.2.1", "2026.2.2", "2026.2.3"}
REVISED_POLICIES = HISTORICAL_POLICIES | {POLICY_REVISION}
CURRENT_POLICIES = {"2026.2.2", "2026.2.3", POLICY_REVISION}
MIN_MORPHOLOGY_CONTROLS = 25
CORE_GATES = tuple(k for i, k in enumerate(STAGES) if i != 5)
CORE_STAGES = STAGES[1:5]
PASSING = {"PASS", "PASS_SINGLE_EPOCH"}
WEAK_CORE = {"SKIPPED", "UNDERPOWERED", "UNAVAILABLE"}
LEAKAGE_BUDGET = {POLICY_REVISION: 0.05}


def require(ok, message):
    if not ok:
        raise ValueError(message)


def unique_object(pairs):
    pairs = list(pairs)
    obj = dict(pairs)
    require(len(obj) == len(pairs), "Duplicate JSON key or manifest entry")
    return obj


def decode(data):
    obj = json.loads(data, object_pairs_hook=unique_object)
    json.dumps(obj, allow_nan=False)  # also rejects overflow and nonstandard NaN
    return obj


def digest(path):
    with path.open("rb") as stream:
        return hashlib.file_digest(stream, "sha256").hexdigest()


def save(path, data):
    tmp = path.with_suffix(path.suffix + ".part")
    with tmp.open("xb") as stream:
        stream.write(data.encode())
        stream.flush()
        os.fsync(stream.fileno())
    os.replace(tmp, path)


def dia(row, revised=False):
    """Use diagonal errors for the requested chi-square, full covariance for projections."""
    x, y = row["dx_px"], row["dy_px"]
    sx, sy = row["sigma_x_px"], row["sigma_y_px"]
    cov = row.setdefault("cov_xy_px2", 0.0)
    require(sx > 0 and sy > 0 and abs(cov) < sx * sy, "Invalid DIA uncertainty matrix")

    def projected_error(u, v):
        return math.sqrt((u*sx)**2 + (v*sy)**2 + 2*u*v*cov)

    radius = math.hypot(x, y)
    chi2 = (x / sx)**2 + (y / sy)**2
    p = math.exp(-chi2 / 2)
    seen = set()
    for n in row["neighbor_projections"]:
        require(n["neighbor_id"] not in seen, "Duplicate neighbor")
        seen.add(n["neighbor_id"])
        length = math.hypot(n["dx_px"], n["dy_px"])
        require(length > 0, "Missing neighbor direction")
        u, v = n["dx_px"]/length, n["dy_px"]/length
        shift = x*u + y*v
        sigma = projected_error(u, v)
        z = shift / sigma
        n.update(parallel_px=shift, sigma_parallel_px=sigma, z=z,
                 flagged=shift > 0.15 and z > 2)
    toward = any(n["flagged"] for n in row["neighbor_projections"])
    if revised:
        row["radial_clear"] = radius <= .15
    row.update(offset_px=radius, offset_err_px=projected_error(x/radius, y/radius) if radius else None,
               chi2_2d=chi2, p_2d=p, inconsistent_with_zero=p < 0.0027,
               points_toward_bright_neighbor=toward,
               passed=(p >= 0.0027 or (revised and radius <= .15)) and not toward)


def mark(stage, status, reason):
    if stage["status"] == "FAIL":
        return
    stage["status"] = status
    stage["reason"] = " ".join(filter(None, [stage.get("reason"), reason]))


def localize(stage, revised=False, v4=False):
    rows = stage["per_detector_dia"]
    detectors = {r["detector"] for r in rows}
    require(len(rows) == len(detectors), "Duplicate DIA detector")
    tie = stage["cross_detector_dia_to_dia"]
    if tie is not None:
        pair = {tie["from_detector"], tie["to_detector"]}
        require(len(pair) == 2 and pair <= detectors, "Unknown DIA detector pair")
        known = {n["neighbor_id"] for r in rows if r["detector"] in pair
                 for n in r["neighbor_projections"]}
        require(known <= {n["neighbor_id"] for n in tie["neighbor_projections"]},
                "Direct tie lacks a known bright neighbor")
    elif len(rows) > 1 and not v4:
        mark(stage, "WARN", "Missing direct variable-centroid tie.")
    secondary = stage.get("additional_mode_dia", [])
    require(all(r["detector"] in detectors for r in secondary), "Unknown detector for additional mode")
    for row in rows + secondary + ([tie] if tie is not None else []):
        dia(row, revised)
        name = row.get("detector") or f"{row['from_detector']} to {row['to_detector']}"
        if "period_hr" in row:
            name += f" ({row['period_hr']:.5g} h)"
        flagged = [n["neighbor_id"] for n in row["neighbor_projections"] if n["flagged"]]
        if flagged:
            mark(stage, "FAIL", f"{name} significant displacement toward {', '.join(flagged)}.")
        elif not row["passed"]:
            mark(stage, "WARN", f"{name} inconsistent with zero. Review localization.")
    if stage["neighbors_favoring_waveform_count"]:
        mark(stage, "FAIL", "Stronger waveform support on a neighbor.")
    unstable = any(r["jackknife_stable"] is not True or r["artificial_source_max_bias_px"] is None
                   for r in rows + secondary)
    if unstable and not v4:
        mark(stage, "WARN", "Unresolved centroid bias or deletion sensitivity.")
    elif unstable and v4:
        note = "Sparse free-phase deletion scatter is a logged diagnostic, not a Tier 2 blocker."
        if note not in (stage.get("reason") or ""):
            stage["reason"] = " ".join(filter(None, [stage.get("reason"), note]))
    if (not revised and any(r["neighbor_projections"] for r in rows)
            and stage["neighbor_10pct_injection_bleed_pp"] is None):
        mark(stage, "WARN", "Missing bright-neighbor injection.")


def multiband(stage, key_filters, template):
    """One pass, with a single fitted magnitude offset for a predeclared SED shape."""
    counts = stage["n_exposures_per_filter"]
    bands = stage["filter_measurements"]
    measured = {r["filter"] for r in bands}
    require(len(measured) == len(bands) and measured == set(counts), "Band/count mismatch")
    require(set(key_filters) <= measured, "Missing key filter count")
    detections = [r for r in bands if r["detected"]]
    require(all(counts[r["filter"]] > 0 for r in detections), "Detection without usable exposure")
    capped = any(counts[f] == 1 for f in key_filters)
    stage.update(key_color_filters=key_filters, exposure_count_ceiling=capped,
                 evaluation_mode="FULL_SED" if capped else "STANDARD", sed_fit=None)
    if any(counts[f] == 0 for f in key_filters):
        mark(stage, "WARN", "No usable exposure in a key filter.")
    if not capped:
        return
    names = [r["filter"] for r in detections]
    if len(names) < 2 or not template or not set(names) <= template["ab_mag"].keys():
        mark(stage, "WARN", "SED unavailable. Need two detections and complete model coverage. Stop.")
        return
    residual = [r["ab_mag"] - template["ab_mag"][r["filter"]] for r in detections]
    require(all(r["total_err_mag"] > 0 for r in detections), "SED requires positive errors")
    weights = [1 / r["total_err_mag"]**2 for r in detections]
    offset = math.fsum(w*y for w, y in zip(weights, residual)) / math.fsum(weights)
    chi2 = math.fsum(w*(y-offset)**2 for w, y in zip(weights, residual))
    stage["sed_fit"] = dict(model_id=template["model_id"], filters=names, chi2=chi2,
                            dof=len(names)-1, offset_mag=offset)
    if chi2 > template["max_chi2"]:
        mark(stage, "WARN", "All-band SED exceeds the frozen chi-square limit. Stop.")


def audit_block_tests(stage, minimum_draws=8192):
    tests = stage.get("block_null_tests", [])
    for test in tests:
        n, b, active = test["draws"], test["occupied_blocks"], test["active_blocks"]
        exceed, alpha, modes = test["exceedances"], test["alpha"], test["modes"]
        require(0 <= active <= b and 0 <= exceed <= n and n > 0, "Inconsistent block counts")
        exact = b <= 14
        require(test["method"] == ("EXACT" if exact else "MONTE_CARLO")
                and (n == 2**b if exact else n >= minimum_draws), "Incorrect null enumeration")
        floor = min(1., math.ldexp(float(modes), -active))
        p = exceed/n if exact else (exceed+1)/(n+1)
        adjusted = min(1., modes*p)
        outcome = "UNDERPOWERED" if floor >= alpha else "PASS" if adjusted < alpha else "FAIL"
        require(test["minimum_blocks"] == math.floor(math.log2(modes/alpha))+1
                and all(math.isclose(test[key],v) for key,v in
                        (("minimum_adjusted_p",floor),("p",p),("adjusted_p",adjusted)))
                and test["outcome"] == outcome, "Incorrect block-null probabilities or outcome")
    if any(t["outcome"] == "UNDERPOWERED" for t in tests):
        require(stage["status"] != "FAIL", "A powerless null test cannot reject a candidate")
        mark(stage, "UNDERPOWERED", "The attainable adjusted null probability exceeds the acceptance limit.")
    if stage["status"] == "PASS":
        require(tests and all(t["outcome"] == "PASS" for t in tests), "Missing passing block-null tests")


def clean_history_stable(row):
    aliases = row.get("alias_weights", [])
    if not aliases:
        return False
    require(len({r["period_hr"] for r in aliases}) == len(aliases), "Duplicate clean-history alias")
    for key in ("full_weight", "clean_weight"):
        require(all(0 <= a[key] <= 1 for a in aliases)
                and math.isclose(math.fsum(a[key] for a in aliases), 1., abs_tol=1e-6),
                "Unnormalized clean-history alias weights")
    shift = abs(row["clean_amplitude_pp"] - row["full_amplitude_pp"])
    error = row.get("amplitude_difference_se_pp")
    alias_shift = max(abs(a["clean_weight"] - a["full_weight"]) for a in aliases)
    return ((shift <= .05 * row["full_amplitude_pp"] or (error is not None and shift < error))
            and alias_shift <= .02 + 1e-12)


def predecessor_gate(stage, current=False, v4=False):
    history = stage.get("persistence_history")
    if not history:
        mark(stage, "WARN", "Missing predecessor coverage and clean-history sensitivity.")
        return
    expected, verified = history["expected_checks"], history["verified_checks"]
    require(0 <= verified <= expected, "Invalid predecessor counts")
    history["coverage_fraction"] = verified / expected if expected else 0.
    checks = history["clean_history_checks"]
    require(len({r["cohort"] for r in checks}) == len(checks), "Duplicate clean-history cohort")
    tests = [r["block_test"] for r in checks]
    audit_block_tests(dict(status="WARN", block_null_tests=tests), 16384 if current else 8192)
    if v4:
        history["clean_history_passed"] = bool(checks) and all(
            r["block_test"]["outcome"] == "PASS" and r["full_amplitude_pp"] > 0
            and abs(r["clean_amplitude_pp"] - r["full_amplitude_pp"]) <= 2.0 + 1e-12
            for r in checks)
    else:
        history["clean_history_passed"] = bool(checks) and all(
            r["block_test"]["outcome"] == "PASS" and r["full_amplitude_pp"] > 0
            and (clean_history_stable(r) if current else r["clean_amplitude_pp"] >= .90 * r["full_amplitude_pp"])
            for r in checks)
    if history["current_saturation_hits"] or history["current_persistence_hits"]:
        mark(stage, "FAIL", "Current target saturation or persistence.")
    elif v4:
        if (history["prior_saturation_hits"] or history["prior_persistence_hits"]
                or not history["clean_history_passed"] or not expected
                or 10 * verified < 9 * expected):
            mark(stage, "WARN", "Predecessor coverage, prior saturation or clean-history retention needs review.")
    elif (20 * verified < 19 * expected or not expected
          or history["prior_saturation_hits"] or history["prior_persistence_hits"]
          or not history["clean_history_passed"]):
        mark(stage, "WARN", "Predecessor coverage, prior saturation or clean-history retention needs review.")


def morphology_gate(stage, required):
    """Scale model improvements using the single-PSF baseline on the same pixels."""
    audit = stage.get("morphology_scene_scaling")
    if audit is None:
        if required and stage["status"] == "PASS":
            mark(stage, "WARN", "Missing required crowded-scene morphology comparison.")
        return
    models = audit["alternatives"]
    require(sorted(r["model"] for r in models) == ["B", "C"], "Expected one blend and one extended model")
    controls = audit["controls"]
    require(len({r["control_id"] for r in controls}) == len(controls), "Duplicate morphology control")
    n = len(controls)
    audit.update(matched_controls_count=n, min_controls_for_p05=MIN_MORPHOLOGY_CONTROLS,
                 control_power_sufficient=n >= MIN_MORPHOLOGY_CONTROLS)
    for region in ("stamp", "core"):
        baseline = audit[region]
        require(baseline["baseline_chi2"] >= 0 and baseline["residual_dof"] > 0
                and baseline["n_effective"] >= 2, "Invalid morphology baseline")
        baseline["baseline_chi2_nu"] = baseline["baseline_chi2"] / baseline["residual_dof"]
        for row in models:
            metric = row[region]
            require(metric["delta_parameters"] > 0, "Expected a more complex morphology alternative")
            penalty = metric["delta_parameters"] * math.log(baseline["n_effective"])
            delta = metric["raw_delta_chi2"]
            scaled = delta / max(1., baseline["baseline_chi2_nu"])
            metric.update(scaled_delta_chi2_eff=scaled, raw_delta_bic=delta+penalty,
                          scaled_delta_bic_eff=scaled+penalty)
    base = audit["held_out_baseline_core_chi2_nu"]
    require(base >= 0, "Invalid predictive morphology baseline")
    supported = []
    for row in models:
        model = row["model"]
        delta = row["held_out_core_delta_chi2"] / max(1., base)
        scores = []
        for ctrl in controls:
            scale = ctrl["baseline_core_chi2_nu"]
            require(scale >= 0, "Invalid control predictive baseline")
            scores.append(ctrl[f"model_{model}_held_out_core_delta_chi2"] / max(1., scale))
        p = (1 + sum(score <= delta for score in scores)) / (n + 1)
        row.update(scaled_held_out_core_delta_chi2=delta, empirical_tail_p=p,
                   target_control_percentile=100 * sum(score > delta for score in scores) / n if n else None)
        if (audit["control_power_sufficient"] and delta < 0 and p < .05
                and row["core"]["scaled_delta_bic_eff"] < 0 and row["stamp"]["scaled_delta_bic_eff"] < 0
                and all(row[k] for k in ("same_filter_stable", "cross_filter_stable", "alternate_epsf_stable",
                                         "geometry_resolved"))):
            supported.append(model)
    verdict = "INCONCLUSIVE_PSF_LIMITED"
    if len(supported) == 1:
        verdict = "RESOLVED_OR_MARGINAL_BLEND" if supported[0] == "B" else "EXTENDED_NONSTELLAR"
    elif (not supported and audit["control_power_sufficient"] and audit["point_prediction_stable"]
          and all(r["core"]["scaled_delta_bic_eff"] > 0 and r["stamp"]["scaled_delta_bic_eff"] > 0
                  and r["empirical_tail_p"] >= .05 for r in models)):
        verdict = "POINT_SOURCE"
    audit["verdict"] = verdict
    if stage["status"] in {"PASS", "WARN"} and verdict in {"INCONCLUSIVE_PSF_LIMITED", "EXTENDED_NONSTELLAR"}:
        mark(stage, "WARN", "Crowded-scene morphology does not support a stable point-source interpretation.")


def neighbor_leakage_gate(stage, aliases, current=False, budget=0.10):
    if stage["status"] != "PASS" and not current:
        return
    constraints = stage.get("neighbor_constraints", [])
    keys = {(r["neighbor_id"], r["period_hr"]): r for r in constraints}
    require(len(keys) == len(constraints), "Duplicate neighbor and alias")
    for row in constraints:
        coefficient, upper_limit = row["transfer_coeff"], row["neighbor_95pct_ul_pp"]
        row["actual_induced_leakage_pp"] = None if None in (coefficient, upper_limit) else coefficient * upper_limit
    if stage["status"] not in {"PASS", "PASS_SINGLE_EPOCH", "WARN"}:
        return
    neighbors = {n["neighbor_id"] for r in stage.get("per_detector_dia", []) for n in r["neighbor_projections"]}
    required = set(stage.get("required_neighbor_ids", []))
    merges = stage.get("merged_neighbor_ids", {})
    require(set(merges.values()) <= required, "Invalid duplicate neighbor mapping")
    target_amp = stage.get("target_semiamplitude_pp")
    if (not aliases or target_amp is None or target_amp <= 0
            or not (neighbors - merges.keys()) <= required
            or any((n, p) not in keys for n in required for p in aliases)):
        mark(stage, "WARN", "Missing bright-neighbor limits for one or more retained aliases.")
    for r in constraints:
        leakage = r["actual_induced_leakage_pp"]
        if leakage is None or target_amp is None or leakage >= budget * target_amp:
            mark(stage, "WARN", f"{r['neighbor_id']} at {r['period_hr']:.6g} h has insufficient leakage clearance.")


def disclose_aliases(stage, current=False):
    aliases = stage.get("alias_hypotheses", [])
    columns = ["primary_weight", "strict_mask_weight"]
    if any("sensitivity_weight" in r for r in aliases):
        require(all(r.get("sensitivity_weight") is not None for r in aliases),
                "Incomplete sensitivity alias weights")
        columns.append("sensitivity_weight")
    if current:
        columns.extend(name for name in ("clean_history_weight", "subpixel_corrected_weight")
                       if any(r.get(name) is not None for r in aliases))
    require(len({r["period_hr"] for r in aliases}) == len(aliases), "Duplicate alias period")
    result = [r["period_hr"] for r in aliases if
              any(r.get(name) is not None and r[name] >= .10 for name in columns)]
    stage["alias_periods_to_report_hr"] = result
    if stage["status"] in {"PASS", "WARN"}:
        for name in columns:
            weights = [r.get(name) for r in aliases]
            if None in weights:
                mark(stage, "WARN", "Incomplete alias weights.")
            else:
                require(math.isclose(math.fsum(weights), 1., abs_tol=1e-6), "Unnormalized alias weights")
        if not result:
            mark(stage, "WARN", "No alias with reportable conditional weight.")


def v4_localized(row):
    return (not row["points_toward_bright_neighbor"]
            and (row["p_2d"] > 0.01 or row["offset_px"] < 0.10))


def apply_grade(stage, single, full):
    if stage["status"] in {"FAIL", "SKIPPED", "UNDERPOWERED", "UNAVAILABLE"}:
        return
    stage["status"] = "PASS" if full else "PASS_SINGLE_EPOCH" if single else "WARN"
    if stage["status"] == "WARN" and not stage.get("reason"):
        stage["reason"] = "v2026.4 single-epoch or multi-epoch passing bar not met."


def classification_fields(receipt):
    stage = receipt[STAGES[5]]
    classes = list(stage.get("viable_physical_classes") or [])
    if stage["status"] not in PASSING:
        return "UNCLASSIFIED", classes
    if len(classes) == 1:
        return "CLASSIFIED", classes
    if len(classes) >= 2:
        return "OPEN_DEGENERATE", classes
    return "UNCLASSIFIED", classes


def grade_v2026_4(receipt):
    """Rewrite PASS / PASS_SINGLE_EPOCH / WARN from v2026.4 scientific bars."""
    s0 = receipt[STAGES[0]]
    if s0["status"] not in {"FAIL", "SKIPPED", "UNDERPOWERED", "UNAVAILABLE"}:
        mechanical = (s0.get("network_disabled") and s0.get("sqlite_integrity_ok")
                      and s0.get("exposure_disjointness_verified")
                      and s0.get("archived_files_verified")
                      and s0.get("duplicate_exposures_count") == 0)
        apply_grade(s0, mechanical, mechanical and s0.get("precommitted_freeze_verified") is True)

    s1 = receipt[STAGES[1]]
    history = s1.get("persistence_history")
    hygiene = (s1["status"] not in {"FAIL", "SKIPPED", "UNDERPOWERED", "UNAVAILABLE"}
               and s1.get("comparison_stars_shared_power_count") == 0
               and not s1.get("window_function_alias_flagged")
               and not s1.get("saturation_or_persistence_flagged")
               and history
               and history.get("coverage_fraction", 0) >= 0.90
               and not history.get("prior_saturation_hits")
               and not history.get("prior_persistence_hits")
               and not history.get("current_saturation_hits")
               and not history.get("current_persistence_hits")
               and history.get("clean_history_passed"))
    apply_grade(s1, hygiene, hygiene and history.get("coverage_fraction", 0) >= 0.95)

    s2 = receipt[STAGES[2]]
    tests = s2.get("block_null_tests") or []
    holdout = s2.get("split_window_passed") or s2.get("supplemental_holdout") is True
    passing = [t for t in tests if t["outcome"] == "PASS" and t["adjusted_p"] < 0.01]
    single_epoch = (s2["status"] not in {"FAIL", "SKIPPED", "UNDERPOWERED", "UNAVAILABLE"}
                    and s2.get("holdout_exposures", 0) >= 1
                    and holdout
                    and passing
                    and any(t["occupied_blocks"] >= 8 for t in passing)
                    and s2.get("reference_stars_passing", 0) == 0)
    off = s2.get("preregistered_off_epoch") or {}
    multi_epoch = (
        s2.get("independent_epoch_or_detector") is True
        and ((off.get("active_blocks") or 0) >= 7 and (off.get("adjusted_p") or 1) < 0.01
             or any(t.get("active_blocks", 0) >= 7 for t in passing))
    )
    apply_grade(s2, single_epoch, single_epoch and multi_epoch)

    s3 = receipt[STAGES[3]]
    rows = s3.get("per_detector_dia") or []
    tie = s3.get("cross_detector_dia_to_dia")
    amp = s3.get("target_semiamplitude_pp")
    leaks = [r.get("actual_induced_leakage_pp") for r in s3.get("neighbor_constraints") or []]
    required = s3.get("required_neighbor_ids") or []
    leak_ok = (not required and not leaks) or (
        amp is not None and amp > 0 and leaks and None not in leaks and max(leaks) < 0.05 * amp)
    tie_ok = (tie is not None
              and not tie["points_toward_bright_neighbor"]
              and tie["offset_px"] <= 0.10 + 1e-12)
    loc = (s3["status"] not in {"FAIL", "SKIPPED", "UNDERPOWERED", "UNAVAILABLE"}
           and rows and all(v4_localized(r) for r in rows)
           and s3.get("neighbors_favoring_waveform_count") == 0
           and leak_ok
           and (len(rows) <= 1 or tie_ok))
    free_phase = loc and all(
        r.get("jackknife_stable") is True and r.get("artificial_source_max_bias_px") is not None
        for r in rows)
    apply_grade(s3, loc, loc and free_phase and tie_ok)

    s4 = receipt[STAGES[4]]
    aliases = s4.get("alias_hypotheses") or []
    primary = max((r.get("primary_weight") or 0) for r in aliases) if aliases else 0
    timing = (s4["status"] not in {"FAIL", "SKIPPED", "UNDERPOWERED", "UNAVAILABLE"}
              and primary >= 0.95 - 1e-12
              and "binary_2p_odd_even_diff_pp" in s4)
    apply_grade(s4, timing, timing and s4.get("multi_epoch_phase_locked") is True)

    s5 = receipt[STAGES[5]]
    detections = [r for r in s5.get("filter_measurements") or [] if r.get("detected")]
    artifact = s5.get("detector_only_chromatic_artifact") is True
    consistency = s5.get("stellar_photometric_consistency")
    if consistency is None:
        consistency = len(detections) >= 2 and not artifact
    photo = (s5["status"] not in {"FAIL", "SKIPPED", "UNDERPOWERED", "UNAVAILABLE"}
             and consistency and not artifact)
    if photo and s5.get("faint_band_sky_mask_spread"):
        note = "Faint-band sky-mask spread is logged without blocking Tier 2."
        if note not in (s5.get("reason") or ""):
            s5["reason"] = " ".join(filter(None, [s5.get("reason"), note]))
    apply_grade(s5, photo, photo and s5.get("joint_multidither_forced_astrometry") is True)


def assess(i, stage, plan):
    """Derive mechanical gates from signed-off stage metrics, never upgrade a warning."""
    require(stage["status"] in {"PASS", "PASS_SINGLE_EPOCH", "WARN", "UNAVAILABLE", "FAIL", "UNDERPOWERED"},
            "Unexpected stage status")
    current = plan.get("policy_revision") in CURRENT_POLICIES
    v4 = plan.get("policy_revision") == POLICY_REVISION
    if i == 2 and plan.get("schema_version") in {"2026.2", "2026.4"}:
        audit_block_tests(stage, 16384 if current else 8192)
    require(i != 3 or stage["status"] != "FAIL",
            "Supply DIA measurements. Localization vetoes are computed, never supplied.")
    revised = plan.get("policy_revision") in REVISED_POLICIES
    if revised and i == 4:
        disclose_aliases(stage, current)
    if current and i == 3:
        morphology_gate(stage, plan.get("requires_morphology", False))
    if stage["status"] in {"UNAVAILABLE", "FAIL", "UNDERPOWERED"}:
        return
    if i == 0:
        discovery = stage.pop("discovery_visit_ids")
        holdout = stage.pop("holdout_visit_ids")
        require(isinstance(discovery, list) and isinstance(holdout, list), "Expected visit lists")
        visits = discovery + holdout
        require(all(isinstance(v, str) and v for v in visits), "Invalid exposure ID")
        stage["duplicate_exposures_count"] = len(visits) - len(set(visits))
        stage["exposure_disjointness_verified"] = set(discovery).isdisjoint(holdout)
        checks = {"empty discovery list": not discovery, "duplicate or overlapping exposures":
                  stage["duplicate_exposures_count"], "network enabled": not stage["network_disabled"],
                  "SQLite integrity": not stage["sqlite_integrity_ok"],
                  "no verified archives": not stage["archived_files_verified"]}
        if any(checks.values()):
            mark(stage, "FAIL", ", ".join(k for k, failed in checks.items() if failed))
    elif i == 1:
        scatter = stage["detrending_scatter_check"]
        scatter["improved_or_equal"] = scatter["corrected_scatter_pct"] <= scatter["baseline_scatter_pct"]
        if stage["bjd_converted_count"] != stage["total_exposures_count"]:
            mark(stage, "FAIL", "Incomplete BJD_TDB coverage.")
        for k in ("saturation_or_persistence_flagged", "comparison_stars_shared_power_count",
                  "window_function_alias_flagged"):
            if stage[k]:
                mark(stage, "FAIL", k)
        if not scatter["improved_or_equal"]:
            mark(stage, "FAIL", "Selected detrending increases scatter.")
        if revised:
            predecessor_gate(stage, current, v4)
    elif i == 2:
        require(stage["null_test_exceedances"] <= stage["null_test_draws"], "Invalid null counts")
        if (not stage["holdout_exposures"] or
                (plan.get("schema_version") not in {"2026.2", "2026.4"} and stage["null_test_draws"] < 8192)):
            mark(stage, "WARN", "Insufficient holdout or null draws.")
        if not stage["split_window_passed"] and not (v4 and stage.get("supplemental_holdout") is True):
            mark(stage, "FAIL", "Split-window persistence failed.")
        rms = stage["withheld_model_rms_pp"]
        choice = stage["selected_complexity_model"]
        if choice != "single_frequency":
            require(rms.get(choice) is not None and rms[choice] < rms["single_frequency"],
                    "Model extension failed the withheld-RMS test")
    elif i == 3:
        localize(stage, revised, v4)
    elif i == 4 and not revised:
        for name in ("primary_weight", "strict_mask_weight"):
            weights = [r[name] for r in stage["alias_hypotheses"]]
            if None in weights:
                mark(stage, "WARN", "Incomplete alias weights.")
            else:
                require(math.isclose(math.fsum(weights), 1., abs_tol=1e-6), "Unnormalized alias weights")
    elif i == 5:
        multiband(stage, plan["key_color_filters"], plan.get("sed_template"))
    elif i == 6:
        if stage["known_variable_matches_within_association_cone"]:
            mark(stage, "FAIL", "Known variable within association cone.")
        elif stage["period_or_2p_match_in_context_cone"]:
            mark(stage, "WARN", "Context-period match needs association review.")


def decide(receipt, plan):
    commit = plan.get("preregistration_commit_sha")
    lock = plan.get("preregistration_file_sha256")
    if plan.get("policy_revision") == POLICY_REVISION:
        statuses = {k: receipt[k]["status"] for k in STAGES}
        cls, classes = classification_fields(receipt)
        blockers = [k for k, status in statuses.items() if status not in PASSING]
        if any(status == "FAIL" for status in statuses.values()):
            tier, action = "TIER_4_REJECTED", "Archive the rejection and the specific cause."
            ready, scope, blockers = False, None, [k for k, status in statuses.items() if status != "PASS"]
        elif any(statuses[k] in WEAK_CORE for k in CORE_STAGES):
            tier = "UNVERIFIED"
            action = "Park in SQLite until core stages 1–4 have sufficient data."
            ready, scope = False, None
        elif all(status == "PASS" for status in statuses.values()):
            tier = "TIER_1_CONFIRMED"
            action = "Refer the multi-epoch confirmation for human review before external release."
            ready, scope, blockers = True, "MULTI_EPOCH_CONFIRMED", []
        elif (all(status != "FAIL" for status in statuses.values())
              and statuses[STAGES[6]] == "PASS"
              and all(statuses[k] in PASSING for k in STAGES[:6])):
            tier = "TIER_2_VERIFIED"
            action = "Refer the single-epoch verified discovery for human review before external release."
            ready, scope, blockers = True, "SINGLE_EPOCH_VERIFIED", []
        else:
            tier, action = "TIER_3_EXPLORATORY", "Withhold promotion pending missing or unresolved checks."
            ready, scope = False, None
        return dict(tier=tier, publication_ready=ready, publication_scope=scope,
                    classification_status=cls, viable_physical_classes=classes,
                    blocking_gates=blockers, preregistration_commit_sha=commit,
                    preregistration_file_sha256=lock, recommended_next_action=action)

    blockers = [k for k in STAGES if receipt[k]["status"] != "PASS"]
    revised = plan.get("policy_revision") in REVISED_POLICIES
    hard_fail = receipt[STAGES[0]]["status"] == "FAIL" or any(
        receipt[STAGES[i]]["status"] == "FAIL" for i in KILL)
    skipped = any(receipt[k]["status"] == "SKIPPED" for k in STAGES)
    if hard_fail:
        tier, action = "TIER_4_REJECTED", "Archive the rejection and the specific cause."
    elif plan.get("policy_revision") == "2026.2.3" and skipped:
        return dict(tier="UNVERIFIED", publication_ready=False, blocking_gates=blockers,
                    preregistration_commit_sha=commit, preregistration_file_sha256=lock,
                    recommended_next_action="Complete remaining protocol stages before assigning a verification tier.")
    elif (revised and not any(k in CORE_GATES for k in blockers)
          and receipt[STAGES[5]]["status"] in {"PASS", "WARN", "UNAVAILABLE"}):
        classified = not blockers
        tier = "TIER_1B_CLASSIFIED_DISCOVERY" if classified else "TIER_1A_CONFIRMED_VARIABLE"
        # publication_ready is schema-eligibility, not a release trigger. The action still
        # requires human review before any external publication.
        action = ("Refer the discovery for human review before external release." if classified
                  else "Refer the confirmed variability for human review with subtype provisional.")
        return dict(tier=tier, publication_ready=True, classification_ready=classified, blocking_gates=[],
                    preregistration_commit_sha=commit, preregistration_file_sha256=lock,
                    recommended_next_action=action)
    elif not blockers:
        tier, action = "TIER_1_CONFIRMED", "Refer for human review before any external release."
    elif (len(blockers) <= 2 and all(k in STAGES[3:6] for k in blockers)
          and commit and lock and all(receipt[k]["status"] != "FAIL" for k in blockers)):
        tier, action = "TIER_2_PRIORITY_HOLD", "Verify the preregistration before a new epoch."
    else:
        tier, action = "TIER_3_EXPLORATORY", "Withhold promotion pending missing or unresolved checks."
    return dict(tier=tier, publication_ready=not blockers, blocking_gates=blockers,
                preregistration_commit_sha=commit, preregistration_file_sha256=lock,
                recommended_next_action=action)


def read_inputs(root, log):
    """Verify the sealed input snapshot. Never write to the science ledger."""
    hashes = parse_sha256sums((root/"SHA256SUMS").read_text(), single_name=True)
    allowed = {"run.json", "progress.sqlite3", *(key + ".json" for key in STAGES)}
    require(set(hashes) <= allowed, "SHA256SUMS lists a file that is not a verification input")
    if "progress.sqlite3" in hashes:
        require_checkpointed_sqlite(root/"progress.sqlite3")
    sealed_files(root, hashes, single_name=True)

    def checked(name):
        require(name in hashes, f"Missing or changed evidence {name}")
        path = root / name
        require(path.is_file() and not path.is_symlink() and digest(path) == hashes[name],
                f"Missing or changed evidence {name}")
        return path

    plan = decode(checked("run.json").read_text())
    receipt = dict(schema_version=plan.get("schema_version", "2026.1"), candidate_id=plan["candidate_id"],
                   icrs_coords=plan["icrs_coords"])
    # Historical sealed plans predate run IDs. Never retrofit a new identity onto them.
    if "run_id" in plan:
        receipt["run_id"] = plan["run_id"]
    revised = "policy_revision" in plan
    if revised:
        require(plan["policy_revision"] in REVISED_POLICIES, "Unsupported verification policy revision")
        if plan["policy_revision"] == POLICY_REVISION:
            require(receipt["schema_version"] == "2026.4", "v2026.4 runs require schema_version 2026.4")
        else:
            require(receipt["schema_version"] == "2026.2", "Unsupported verification policy revision")
        receipt["policy_revision"] = plan["policy_revision"]
    if plan.get("policy_revision") in CURRENT_POLICIES:
        required = plan.get("requires_morphology", False)
        require(isinstance(required, bool), "requires_morphology must be a frozen boolean")
        receipt["requires_morphology"] = required
    ledger = checked("progress.sqlite3")
    with closing(sqlite3.connect(ledger.as_uri() + "?mode=ro&immutable=1", uri=True)) as db:
        require(db.execute("PRAGMA integrity_check").fetchall() == [("ok",)]
                and not db.execute("PRAGMA foreign_key_check").fetchall(), "Invalid source ledger")
        stop = None
        sizes = None
        for i, key in enumerate(STAGES):
            if stop:
                later = key + ".json"
                require(later not in hashes, f"Do not supply {later} after a hard stop")
                receipt[key] = dict(status="SKIPPED", reason=f"Stopped at {stop}.")
                continue
            name = key + ".json"
            if i > 0 and name not in hashes:
                receipt[key] = dict(status="SKIPPED", reason="Later protocol gates were not supplied.")
                stop = key
                continue
            stage = decode(checked(name).read_text())
            run_id = stage.pop("sqlite_run_id")
            events = db.execute(
                "SELECT e.details FROM events e JOIN runs r ON e.run_id=r.id "
                "WHERE r.id=? AND r.status='succeeded' AND e.stage=? AND e.status='succeeded'",
                (run_id, key))
            digests = [decode(row[0]).get("sha256") for row in events]
            require(digests and all(item == hashes[name] for item in digests),
                    f"Missing ledger digest for {key}")
            stage["evidence"] = dict(artifact_path=name, sha256=hashes[name], sqlite_run_id=run_id)
            if i == 0 and stage["status"] in {"PASS", "WARN"}:
                sizes = len(stage["discovery_visit_ids"]), len(stage["holdout_visit_ids"])
            if i == 2 and stage["status"] in {"PASS", "WARN"}:
                require(sizes == (stage["discovery_exposures"], stage["holdout_exposures"]),
                        "Stage 2 counts differ from the frozen split")
            assess(i, stage, plan)
            receipt[key] = stage
            if not revised or i != 3:
                log(key, "succeeded", outcome=stage["status"], evidence=stage["evidence"])
            if stage["status"] == "FAIL" and (i == 0 or i in KILL):
                stop = key
    if revised and "evidence" in receipt[STAGES[3]]:
        loc = receipt[STAGES[3]]
        neighbor_leakage_gate(loc, receipt[STAGES[4]].get("alias_periods_to_report_hr"),
                              plan.get("policy_revision") in CURRENT_POLICIES,
                              LEAKAGE_BUDGET.get(plan.get("policy_revision"), 0.10))
        log(STAGES[3], "succeeded", outcome=loc["status"], evidence=loc["evidence"])
    if plan.get("policy_revision") == POLICY_REVISION:
        grade_v2026_4(receipt)
    receipt["stage_7_decision"] = decide(receipt, plan)
    return receipt


def summary(receipt):
    decision = receipt["stage_7_decision"]
    extra = []
    if decision.get("classification_status"):
        extra.append(f"Classification {decision['classification_status']}")
        if decision.get("viable_physical_classes"):
            extra.append(", ".join(decision["viable_physical_classes"]))
    if decision.get("publication_scope"):
        extra.append(decision["publication_scope"])
    header = " · ".join(filter(None, [decision["tier"], *extra]))
    lines = [f"# {receipt['candidate_id']} · {header}", "",
             decision["recommended_next_action"], "", "| Gate | Status | Finding |",
             "| --- | --- | --- |"]
    for k in STAGES:
        s = receipt[k]
        reason = s.get("reason", "").replace("|", " / ").replace("\n", " ")
        lines.append(f"| {k} | {s['status']} | {reason} |")
    aliases = receipt[STAGES[4]]
    if aliases.get("alias_periods_to_report_hr"):
        lines.extend(["", "## Aliases with at least 10% conditional GP weight", ""])
        for row in aliases["alias_hypotheses"]:
            if row["period_hr"] in aliases["alias_periods_to_report_hr"]:
                weights = ", ".join(f"{label} {row[key]:.2%}" for key, label in (
                    ("primary_weight", "primary"), ("strict_mask_weight", "strict mask"),
                    ("sensitivity_weight", "sensitivity"), ("clean_history_weight", "clean history"),
                    ("subpixel_corrected_weight", "subpixel corrected")) if row.get(key) is not None)
                lines.append(f"- {row['period_hr']:.8f} h · {weights}")
    loc = receipt[STAGES[3]]
    if audit := loc.get("morphology_scene_scaling"):
        lines.extend(["", "## Crowded-scene morphology", "", audit["verdict"], "",
                      f"Single-point reduced χ² {audit['stamp']['baseline_chi2_nu']:.3f} in the stamp "
                      f"and {audit['core']['baseline_chi2_nu']:.3f} in the core.",
                      f"Matched controls {audit['matched_controls_count']} of at least {audit['min_controls_for_p05']} required.",
                      "", "| Model | Stamp ΔBIC raw / scaled | Core ΔBIC raw / scaled | Scaled held-out core Δχ² | Empirical p |",
                      "| --- | ---: | ---: | ---: | ---: |"])
        for row in audit["alternatives"]:
            stamp, core = row["stamp"], row["core"]
            lines.append(f"| {row['model']} | {stamp['raw_delta_bic']:.3f} / {stamp['scaled_delta_bic_eff']:.3f} | "
                         f"{core['raw_delta_bic']:.3f} / {core['scaled_delta_bic_eff']:.3f} | "
                         f"{row['scaled_held_out_core_delta_chi2']:.3f} | {row['empirical_tail_p']:.4f} |")
    if "per_detector_dia" in loc:
        lines.extend(["", "## Difference centroids", ""])
        for row in loc["per_detector_dia"] + ([loc["cross_detector_dia_to_dia"]]
                                               if loc["cross_detector_dia_to_dia"] else []):
            name = row.get("detector") or f"{row['from_detector']} to {row['to_detector']}"
            lines.append(f"- {name} · r {row['offset_px']:.4g} px · χ² {row['chi2_2d']:.5g} · p {row['p_2d']:.5g}")
            for n in row["neighbor_projections"]:
                lines.append(f"  - {n['neighbor_id']} · {n['parallel_px']:+.4g} ± "
                             f"{n['sigma_parallel_px']:.4g} px · z {n['z']:.4g}")
    multi = receipt[STAGES[5]]
    if "evaluation_mode" in multi:
        lines.extend(["", "## Multiband photometry", "", multi["evaluation_mode"], "",
                      ", ".join(f"{f} × {n}" for f,n in sorted(multi["n_exposures_per_filter"].items()))])
        fit = multi["sed_fit"]
        if fit:
            lines.append(f"\n{fit['model_id']} · χ² {fit['chi2']:.5g} · {fit['dof']} degrees of freedom"
                         f" · {', '.join(fit['filters'])}")
    return "\n".join(lines) + "\n"


def verify(root, out):
    root, out = Path(root).resolve(), Path(out).resolve()
    require(not out.is_relative_to(root), "Use a separate output directory")
    out.mkdir(parents=True, exist_ok=False)
    ledger = out / "progress.sqlite3"
    with progress_run(ledger, "roman-verification") as log:
        log("validator", "started", image=os.getenv("ROMAN_VALIDATOR_DIGEST"),
            code_sha256=digest(Path(__file__)))
        schema = decode(SCHEMA.read_text())
        Draft202012Validator.check_schema(schema)
        validator = Draft202012Validator(schema)
        final = read_inputs(root, log)
        receipt = out / "gate_receipt.json"
        save(receipt, json.dumps(final, sort_keys=True, indent=2, allow_nan=False) + "\n")
        data = decode(receipt.read_text())
        validator.validate(data)  # This must precede any summary rendering.
        log("receipt_validated", "succeeded", candidate_id=data["candidate_id"],
            verification_run_id=data.get("run_id"), sha256=digest(receipt), schema_sha256=digest(SCHEMA),
            plan_sha256=digest(root/"run.json"), source_manifest_sha256=digest(root/"SHA256SUMS"))
        report = out / "summary.md"
        save(report, summary(data))
        log("summary", "succeeded", sha256=digest(report))
    with closing(sqlite3.connect(ledger.as_uri() + "?mode=ro", uri=True)) as db:
        require(db.execute("PRAGMA integrity_check").fetchall() == [("ok",)]
                and not db.execute("PRAGMA foreign_key_check").fetchall(), "Invalid output ledger")
    save(out/"SHA256SUMS", "".join(f"{digest(p)}  {p.name}\n" for p in (receipt, ledger, report)))
    return data


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("input", type=Path)
    parser.add_argument("output", type=Path)
    args = parser.parse_args()
    verify(args.input, args.output)
