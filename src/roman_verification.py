"""Offline finalizer for Roman v2026.1 candidate verification runs."""

import argparse
import hashlib
import json
import math
import os
import sqlite3
from contextlib import closing
from pathlib import Path

from jsonschema import Draft202012Validator

from progress import progress_run


SCHEMA = Path(__file__).resolve().parents[1] / "docs/protocols/gate_schema.json"
STAGES = ("stage_0_provenance", "stage_1_hygiene", "stage_2_persistence",
          "stage_3_localization", "stage_4_timing_gp", "stage_5_multiband_physics",
          "stage_6_catalog_novelty")
KILL = {1, 2, 3, 6}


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


def dia(row):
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
    row.update(offset_px=radius, offset_err_px=projected_error(x/radius, y/radius) if radius else None,
               chi2_2d=chi2, p_2d=p, inconsistent_with_zero=p < 0.0027,
               points_toward_bright_neighbor=toward, passed=p >= 0.0027 and not toward)


def mark(stage, status, reason):
    if stage["status"] == "FAIL":
        return
    stage["status"] = status
    stage["reason"] = " ".join(filter(None, [stage.get("reason"), reason]))


def localize(stage):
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
    elif len(rows) > 1:
        mark(stage, "WARN", "Missing direct variable-centroid tie.")
    for row in rows + ([tie] if tie is not None else []):
        dia(row)
        name = row.get("detector") or f"{row['from_detector']} to {row['to_detector']}"
        flagged = [n["neighbor_id"] for n in row["neighbor_projections"] if n["flagged"]]
        if flagged:
            mark(stage, "FAIL", f"{name} significant displacement toward {', '.join(flagged)}.")
        elif row["inconsistent_with_zero"]:
            mark(stage, "WARN", f"{name} inconsistent with zero. Review localization.")
    if stage["neighbors_favoring_waveform_count"]:
        mark(stage, "FAIL", "Stronger waveform support on a neighbor.")
    if any(r["jackknife_stable"] is not True or r["artificial_source_max_bias_px"] is None for r in rows):
        mark(stage, "WARN", "Unresolved centroid bias or deletion sensitivity.")
    if (any(r["neighbor_projections"] for r in rows)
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


def assess(i, stage, plan):
    """Derive mechanical gates from signed-off stage metrics, never upgrade a warning."""
    require(stage["status"] in {"PASS", "WARN", "UNAVAILABLE", "FAIL"}, "Unexpected stage status")
    require(i != 3 or stage["status"] != "FAIL",
            "Supply DIA measurements. Localization vetoes are computed, never supplied.")
    if stage["status"] in {"UNAVAILABLE", "FAIL"}:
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
    elif i == 2:
        require(stage["null_test_exceedances"] <= stage["null_test_draws"], "Invalid null counts")
        if not stage["holdout_exposures"] or stage["null_test_draws"] < 8192:
            mark(stage, "WARN", "Insufficient holdout or null draws.")
        if not stage["split_window_passed"]:
            mark(stage, "FAIL", "Split-window persistence failed.")
        rms = stage["withheld_model_rms_pp"]
        choice = stage["selected_complexity_model"]
        if choice != "single_frequency":
            require(rms.get(choice) is not None and rms[choice] < rms["single_frequency"],
                    "Model extension failed the withheld-RMS test")
    elif i == 3:
        localize(stage)
    elif i == 4:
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
    blockers = [k for k in STAGES if receipt[k]["status"] != "PASS"]
    commit = plan.get("preregistration_commit_sha")
    lock = plan.get("preregistration_file_sha256")
    if any(receipt[STAGES[i]]["status"] == "FAIL" for i in KILL):
        tier, action = "TIER_4_REJECTED", "Archive the rejection and the specific cause."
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
    hashes = unique_object((name, checksum) for checksum, name in
                           (line.split("  ", 1) for line in (root/"SHA256SUMS").read_text().splitlines()))

    def checked(name):
        path = root / name
        require(path.is_file() and not path.is_symlink() and digest(path) == hashes.get(name),
                f"Missing or changed evidence {name}")
        return path

    plan = decode(checked("run.json").read_text())
    receipt = dict(schema_version="2026.1", candidate_id=plan["candidate_id"],
                   icrs_coords=plan["icrs_coords"])
    ledger = checked("progress.sqlite3")
    require(not (root/"progress.sqlite3-wal").exists(), "Use a checkpointed SQLite snapshot")
    with closing(sqlite3.connect(ledger.as_uri() + "?mode=ro&immutable=1", uri=True)) as db:
        require(db.execute("PRAGMA integrity_check").fetchall() == [("ok",)]
                and not db.execute("PRAGMA foreign_key_check").fetchall(), "Invalid source ledger")
        stop = None
        sizes = None
        for i, key in enumerate(STAGES):
            if stop:
                receipt[key] = dict(status="SKIPPED", reason=f"Stopped at {stop}.")
                continue
            name = key + ".json"
            stage = decode(checked(name).read_text())
            run_id = stage.pop("sqlite_run_id")
            events = db.execute(
                "SELECT e.details FROM events e JOIN runs r ON e.run_id=r.id "
                "WHERE r.id=? AND r.status='succeeded' AND e.stage=? AND e.status='succeeded'",
                (run_id, key))
            require(any(decode(row[0]).get("sha256") == hashes[name] for row in events),
                    f"Missing ledger digest for {key}")
            stage["evidence"] = dict(artifact_path=name, sha256=hashes[name], sqlite_run_id=run_id)
            if i == 0 and stage["status"] in {"PASS", "WARN"}:
                sizes = len(stage["discovery_visit_ids"]), len(stage["holdout_visit_ids"])
            if i == 2 and stage["status"] in {"PASS", "WARN"}:
                require(sizes == (stage["discovery_exposures"], stage["holdout_exposures"]),
                        "Stage 2 counts differ from the frozen split")
            assess(i, stage, plan)
            receipt[key] = stage
            log(key, "succeeded", outcome=stage["status"], evidence=stage["evidence"])
            if (i == 0 and stage["status"] != "PASS") or (i in KILL and stage["status"] == "FAIL"):
                stop = key
    receipt["stage_7_decision"] = decide(receipt, plan)
    return receipt


def summary(receipt):
    decision = receipt["stage_7_decision"]
    lines = [f"# {receipt['candidate_id']} · {decision['tier']}", "",
             decision["recommended_next_action"], "", "| Gate | Status | Finding |",
             "| --- | --- | --- |"]
    for k in STAGES:
        s = receipt[k]
        reason = s.get("reason", "").replace("|", " / ").replace("\n", " ")
        lines.append(f"| {k} | {s['status']} | {reason} |")
    loc = receipt[STAGES[3]]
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
    with progress_run(ledger, "roman-verification-2026.1") as log:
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
        log("receipt_validated", "succeeded", sha256=digest(receipt), schema_sha256=digest(SCHEMA),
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
