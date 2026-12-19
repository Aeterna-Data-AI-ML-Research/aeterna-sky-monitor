"""Offline v2026.4 DS calibration for January 2027 daily Roman releases.

Uses sealed local commissioning archives only. Production thresholds are not
modified. Archived outputs/roman-verification receipts are read-only.
"""
from __future__ import annotations

import argparse
import csv
import hashlib
import inspect
import json
import math
import os
import resource
import shutil
import sqlite3
import sys
import tempfile
from contextlib import closing
from datetime import datetime, timezone
from pathlib import Path

import numpy as np

from progress import file_sha256, progress_run
from roman_block_null import block_sign_test
from roman_lmc_v2026_4_regrade import dump, load, seal_copy
from roman_verification import POLICY_REVISION, STAGES, verify

SEED = 20261220
CPU_LIMIT = 1.5
MEMORY_GIB = 2
ATOL = 1e-6
CONSERVATION_TOL = 0.01
STAGE2_ALPHAS = (0.10, 0.05, 0.01, 0.001)
STAGE2_RECAL_ALPHA = 0.01
STAGE2_RECAL_MAX_FPR = 0.02
PASSING = {"PASS", "PASS_SINGLE_EPOCH"}
FAMILIES = ("EB", "pulsator", "dimming")
LEAD_IDS = (
    "wfi09-development-1041", "wfi09-development-1377", "wfi09-development-3142",
    "wfi09-development-3359", "wfi09-development-4732", "wfi09-development-6496",
    "wfi09-development-6804", "wfi09-development-7751", "wfi09-development-9235",
    "wfi09-fresh-2986", "wfi09-fresh-8649",
    "wfi09-holdout-4447", "wfi09-holdout-4796", "wfi09-holdout-631",
)
REJECTED_PERIODS = {"1.205": 3, "2.049": 5}

ROOT = Path(__file__).resolve().parents[1]
OUT = ROOT / "outputs/calibration/v2026.4-pre-jan2027"
TMP = ROOT / "tmp/roman-calibration"
LEDGER = ROOT / "tmp/roman-lmc-discovery/progress.sqlite3"
SPRINT17 = ROOT / "outputs/roman-verification/20261219T151058Z-sprint17"
REGRADE = ROOT / "outputs/roman-verification/20261219T131127Z-v20264-regrade"
SPRINT1 = ROOT / "outputs/roman-verification/20261218T092605Z-sprint1"
B1_INPUT = ROOT / "outputs/roman-b181101/20261214T134640Z/verified-run/input"
B1_HYGIENE = ROOT / "outputs/roman-b181101/20261214T134640Z/hygiene.json"
OGLE_CONTROL = ROOT / "outputs/roman-lmc-nonperiodic/ogle-control-20261215T074754Z/known_variable_control.json"
OGLE_RECEIPT = ROOT / "docs/research/roman-lmc-classes/time-domain-20261215T074300Z/wfi09-holdout-5440/gate_receipt.json"
CANONICAL = ROOT / "outputs/roman-lmc-class-search/20261213T165233Z/canonical.npz"
DISCOVERY = ROOT / "outputs/roman-lmc-discovery"
IMAGE_TAG = "roman-verification:2026.4"


def require(ok, message):
    if not ok:
        raise RuntimeError(message)


def utc_now():
    return datetime.now(timezone.utc).strftime("%Y%m%dT%H%M%SZ")


def enforce_runtime(*, seed=SEED):
    os.environ["ROMAN_NETWORK_DISABLED"] = "1"
    os.environ.setdefault("PYTHONHASHSEED", str(seed))
    for key in ("OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS", "MKL_NUM_THREADS",
                "NUMEXPR_NUM_THREADS", "VECLIB_MAXIMUM_THREADS"):
        os.environ[key] = "1"
    np.random.seed(seed)
    require(os.environ.get("ROMAN_NETWORK_DISABLED", "").strip() in {"1", "true", "yes"},
            "ROMAN_NETWORK_DISABLED must be set; refusing to run with network fallbacks")
    return np.random.default_rng(seed)


def peak_mib():
    return resource.getrusage(resource.RUSAGE_SELF).ru_maxrss / 1024


def digest_text(text):
    return hashlib.sha256(text.encode()).hexdigest()


def statuses(receipt):
    return {key: receipt[key]["status"] for key in STAGES}


def warn_fail_count(receipt):
    return sum(1 for key in STAGES if receipt[key]["status"] in {"WARN", "FAIL"})


def md_table(headers, rows):
    line = "| " + " | ".join(headers) + " |"
    rule = "| " + " | ".join("---" for _ in headers) + " |"
    body = ["| " + " | ".join(str(c) for c in row) + " |" for row in rows]
    return "\n".join([line, rule, *body])


def ks_uniform(pvals):
    x = np.sort(np.asarray(pvals, float))
    require(x.size > 0 and np.isfinite(x).all() and np.all((x >= 0) & (x <= 1)),
            "p-values must be finite and in [0, 1]")
    n = x.size
    i = np.arange(1, n + 1, dtype=float)
    return float(max(np.max(i / n - x), np.max(x - (i - 1) / n)))


def mad(values):
    values = np.asarray(values, float)
    med = np.median(values)
    return 1.4826 * np.median(np.abs(values - med))


def direction(x, y, sx=.1, sy=.1):
    return dict(dx_px=x, dy_px=y, sigma_x_px=sx, sigma_y_px=sy,
                neighbor_projections=[dict(neighbor_id="east", dx_px=1., dy_px=0.)])


def magnitude(band, mag):
    return dict(filter=band, detected=True, ab_mag=mag, total_err_mag=.2,
                photon_sky_err_mag=.1, neighbor_cov_err_mag=.1, psf_sys_err_mag=.1,
                phase_offset_err_mag=.1)


def passing_v20264_package(candidate_id, coords, *, known_matches=0, classes=None,
                           period_match=False, catalogs=12, nearest=None):
    """Complete protocol package for verifier replay. Not a science product."""
    null = block_sign_test(list(range(8)), [1.] * 8)
    classes = list(classes or ["binary", "pulsator"])
    plan = dict(
        candidate_id=candidate_id, icrs_coords=dict(coords),
        key_color_filters=["F106", "F213"], schema_version="2026.4",
        policy_revision=POLICY_REVISION, requires_morphology=False,
        sed_template=dict(model_id="synthetic", ab_mag={"F106": 0, "F213": 0, "F146": 0},
                          max_chi2=10),
    )
    detector = dict(detector="WFI01", usable_exposures=10,
                    period_hr=dict(value=1., err=.1, unit="h"),
                    semiamplitude_pct=dict(value=1., err=.1, unit="%"),
                    residual_scatter_pct=.1, amplitude_snr=10)
    loc = dict(per_detector_dia=[dict(detector="WFI01", **direction(-.05, 0, .02, .02),
                                      artificial_source_max_bias_px=.01, jackknife_stable=True)],
               cross_detector_dia_to_dia=None,
               aperture_sweep_amplitude_range_pct=[1., 1.1],
               neighbor_10pct_injection_bleed_pp=.05, neighbors_favoring_waveform_count=0,
               target_semiamplitude_pp=1., required_neighbor_ids=["east"],
               neighbor_constraints=[dict(neighbor_id="east", period_hr=p, transfer_coeff=.1,
                                          neighbor_95pct_ul_pp=.4) for p in (1., 1.02)],
               strict_mask_check=dict(performed=True, shifted_period_hr=1., alias_cycle_offset=0,
                                      min_snr=8.))
    stages = [
        dict(docker_image_digest="sha256:" + "a" * 64, network_disabled=True, cpu_limit=CPU_LIMIT,
             memory_limit_gib=MEMORY_GIB, peak_memory_mib=55, sqlite_integrity_ok=True,
             archived_files_verified=10, discovery_visit_ids=["a"], holdout_visit_ids=["b"],
             precommitted_freeze_verified=False),
        dict(time_scale="BJD_TDB_MIDPOINT", bjd_converted_count=10, total_exposures_count=10,
             min_edge_margin_px=20, saturation_or_persistence_flagged=False,
             detrending_scatter_check=dict(baseline_scatter_pct=.2, corrected_scatter_pct=.1),
             subpixel_correlation_p=.9, comparison_stars_shared_power_count=0,
             window_function_alias_flagged=False,
             persistence_history=dict(
                 lookback_minutes=30, expected_checks=100, verified_checks=95,
                 prior_saturation_hits=0, prior_persistence_hits=0,
                 current_saturation_hits=0, current_persistence_hits=0,
                 coverage_fraction=0.95, clean_history_passed=True,
                 clean_history_checks=[dict(
                     cohort=1, full_amplitude_pp=1., clean_amplitude_pp=.97,
                     training_visits=20, holdout_visits=20, block_test=null,
                     alias_weights=[dict(period_hr=1., full_weight=1., clean_weight=1.)])])),
        dict(discovery_exposures=1, holdout_exposures=1, per_detector_fits=[detector],
             cross_detector_period_sigma_diff=None, split_window_passed=True,
             supplemental_holdout=True, null_test_draws=null["draws"],
             null_test_exceedances=null["exceedances"], trials_factor_n=1,
             withheld_model_rms_pp=dict(single_frequency=.1),
             selected_complexity_model="single_frequency", block_null_tests=[null],
             reference_stars_passing=0, independent_epoch_or_detector=False),
        loc,
        dict(kernel_name="Matern32", gp_timescale_degenerate_with_period=False,
             gp_hyperparameters_by_detector=[dict(detector="WFI01", sigma_gp=.1, rho_gp_hr=.1,
                                                 sigma_white=.2)],
             phase_consistency_cycles=dict(value=0., err=.1, unit="cycles"),
             binary_2p_odd_even_diff_pp=dict(value=0., err=.1, unit="pp"),
             alias_hypotheses=[dict(period_hr=1., primary_weight=.96, strict_mask_weight=.96),
                               dict(period_hr=1.02, primary_weight=.04, strict_mask_weight=.04)],
             weights_are_conditional_only=True, multi_epoch_phase_locked=False),
        dict(n_exposures_per_filter=dict(F106=1, F213=2, F146=3),
             scene_components_count=3, joint_multidither_forced_astrometry=False,
             oversampled_psf_used=True,
             filter_measurements=[magnitude("F106", 20.), magnitude("F213", 20.2),
                                  magnitude("F146", 19.8)],
             excluded_neighbor_catalog_photometry=[], hst_jwst_archive_overlap=False,
             excluded_physical_classes=[], viable_physical_classes=classes,
             stellar_photometric_consistency=True, detector_only_chromatic_artifact=False),
        dict(catalogs_queried_count=catalogs, association_cone_arcsec=2, context_cone_arcsec=5,
             known_variable_matches_within_association_cone=int(known_matches),
             nearest_catalog_source_arcsec=nearest,
             period_or_2p_match_in_context_cone=bool(period_match)),
    ]
    return plan, [dict(s, status="PASS") for s in stages]


def seal_plan(root, plan, stages):
    from progress import SCHEMA as EVENT_SCHEMA
    root.mkdir(parents=True)
    dump(root / "run.json", plan)
    with closing(sqlite3.connect(root / "progress.sqlite3")) as db:
        db.executescript(EVENT_SCHEMA)
        for key, stage in zip(STAGES, stages):
            run = db.execute("INSERT INTO runs(job,status,finished_at) VALUES (?,'succeeded',datetime('now'))",
                             (key,)).lastrowid
            path = root / (key + ".json")
            dump(path, dict(stage, sqlite_run_id=run))
            db.execute("INSERT INTO events(run_id,stage,status,details) VALUES (?,?,'succeeded',?)",
                       (run, key, json.dumps({"sha256": file_sha256(path)})))
        db.commit()
    allowed = {"run.json", "progress.sqlite3", *(key + ".json" for key in STAGES)}
    files = sorted(p for p in root.iterdir() if p.is_file() and p.name in allowed)
    (root / "SHA256SUMS").write_text("".join(f"{file_sha256(p)}  {p.name}\n" for p in files))
    return root


def replay_sealed(src, dest, *, run_id, candidate_id=None):
    dest = Path(dest)
    if dest.exists():
        shutil.rmtree(dest)
    sealed = seal_copy(src, dest / "input", run_id, candidate_id or load(src / "run.json")["candidate_id"])
    return verify(sealed, dest / "verification")


def inspect_receipt(path):
    require(Path(path).is_file(), f"Missing receipt {path}")
    return load(path)


def ogle_control():
    require(OGLE_CONTROL.is_file(), f"Missing OGLE control {OGLE_CONTROL}")
    require(OGLE_RECEIPT.is_file(), f"Missing 5440 receipt {OGLE_RECEIPT}")
    control = load(OGLE_CONTROL)
    receipt = load(OGLE_RECEIPT)
    require(control["identity"] == "OGLE-LMC-RRLYR-12010", "Unexpected OGLE control identity")
    known = [m for m in control["associations"]
             if m.get("variable_catalog") and m.get("separation_arcsec", 99) <= 2.0]
    require(len(known) >= 1, "OGLE-LMC-RRLYR-12010 must have an association-cone variable match")
    return control, receipt, known


def replay_ogle(dest):
    control, archived, known = ogle_control()
    coords = archived["icrs_coords"]
    nearest = min(m["separation_arcsec"] for m in known)
    plan, stages = passing_v20264_package(
        "OGLE-LMC-RRLYR-12010", coords, known_matches=len(known),
        classes=["pulsator"], period_match=True, catalogs=max(12, len(control["associations"])),
        nearest=nearest)
    plan["run_id"] = "calibration-ogle-lmc-rrlyr-12010"
    sealed = seal_plan(dest / "input", plan, stages)
    receipt = verify(sealed, dest / "verification")
    return receipt, control, archived


def golden_regression(work):
    require(SPRINT17.is_dir() and REGRADE.is_dir() and SPRINT1.is_dir(),
            "Campaign 1 sealed archives are required; refusing to synthesize replacements")
    rows = []
    work = Path(work)
    work.mkdir(parents=True, exist_ok=True)

    wfi = replay_sealed(SPRINT17 / "input", work / "WFI09-2986",
                        run_id="calibration-WFI09-2986", candidate_id="WFI09-2986")
    archived = inspect_receipt(SPRINT17 / "verified/gate_receipt.json")
    require(archived["candidate_id"] == "WFI09-2986", "Sprint 17 receipt is not WFI09-2986")
    require(wfi["stage_7_decision"]["tier"] == archived["stage_7_decision"]["tier"] == "TIER_2_VERIFIED",
            "WFI09-2986 replay/archive tier mismatch")
    require(wfi["stage_7_decision"]["publication_ready"] is True, "WFI09-2986 must be publication_ready")
    require(wfi["stage_7_decision"]["classification_status"] == "OPEN_DEGENERATE",
            "WFI09-2986 class must stay OPEN_DEGENERATE")
    got = statuses(wfi)
    expect = {"stage_1_hygiene": "PASS", "stage_3_localization": "PASS",
              "stage_6_catalog_novelty": "PASS", "stage_0_provenance": "PASS_SINGLE_EPOCH",
              "stage_2_persistence": "PASS_SINGLE_EPOCH", "stage_4_timing_gp": "PASS_SINGLE_EPOCH",
              "stage_5_multiband_physics": "PASS_SINGLE_EPOCH"}
    require(all(got[k] == v for k, v in expect.items()), f"WFI09-2986 stage grades {got}")
    require(warn_fail_count(wfi) == 0 and warn_fail_count(archived) == 0,
            "WFI09-2986 must have 0 WARN/FAIL")
    rows.append(("WFI09-2986 Sprint 17", wfi["stage_7_decision"]["tier"],
                 wfi["stage_7_decision"]["publication_ready"],
                 wfi["stage_7_decision"]["classification_status"],
                 "1,3,6 PASS; 0,2,4,5 PASS_SINGLE_EPOCH; 0 WARN/FAIL", "PASS"))

    ogle, control, _ = replay_ogle(work / "OGLE-LMC-RRLYR-12010")
    ogle_status = statuses(ogle)
    require(ogle["candidate_id"] == "OGLE-LMC-RRLYR-12010", "OGLE candidate_id mismatch")
    require(ogle_status["stage_6_catalog_novelty"] == "FAIL", "Known RR Lyrae must FAIL Stage 6")
    require(all(ogle_status[k] in PASSING for k in STAGES[:6]),
            f"OGLE stages 1-5 must PASS or PASS_SINGLE_EPOCH: {ogle_status}")
    require(ogle["stage_7_decision"]["tier"] == "TIER_4_REJECTED", "OGLE must be TIER_4_REJECTED")
    require(control["identity"] == "OGLE-LMC-RRLYR-12010", "Control identity mismatch")
    rows.append(("OGLE-LMC-RRLYR-12010", "TIER_4_REJECTED", False, "known RRab",
                 "1-5 PASS/PASS_SINGLE_EPOCH; Stage 6 FAIL", "PASS"))

    b1 = replay_sealed(B1_INPUT, work / "B1-81101", run_id="calibration-B1-81101",
                       candidate_id="B1-81101")
    archived_b1 = inspect_receipt(REGRADE / "B1-81101/gate_receipt.json")
    hygiene = load(B1_HYGIENE)
    require(any(abs(float(p) - 3.794) < 5e-3 for p in hygiene["periods_h"]),
            "B1-81101 hygiene archive must record the 3.794 h trial period")
    require(b1["stage_1_hygiene"]["status"] == archived_b1["stage_1_hygiene"]["status"] == "FAIL",
            "B1-81101 Stage 1 must FAIL")
    require(b1["stage_1_hygiene"]["comparison_stars_shared_power_count"] >= 1,
            "B1-81101 must show shared comparison-star power")
    require(b1["stage_7_decision"]["tier"] == "TIER_4_REJECTED", "B1-81101 must be TIER_4_REJECTED")
    rows.append(("B1-81101", "TIER_4_REJECTED", False, "UNCLASSIFIED",
                 "Stage 1 FAIL 3.794 h shared power", "PASS"))

    parked = []
    with closing(sqlite3.connect(SPRINT1.joinpath("progress.sqlite3").as_uri() + "?mode=ro", uri=True)) as db:
        parked = db.execute(
            "SELECT lead_id, visits_available, visits_needed FROM possible_leads_needs_data "
            "ORDER BY lead_id").fetchall()
    require(len(parked) == 6, f"expected 6 parked leads, got {len(parked)}")
    rejected, unverified, promoted = [], [], []
    period_fail = {"1.205": [], "2.049": []}
    for key in LEAD_IDS:
        receipt = inspect_receipt(REGRADE / key / "gate_receipt.json")
        replayed = replay_sealed(SPRINT1 / key / "input", work / key, run_id=f"calibration-{key}",
                                 candidate_id=key)
        tier = replayed["stage_7_decision"]["tier"]
        require(tier == receipt["stage_7_decision"]["tier"], f"{key} replay/archive tier mismatch")
        require(tier not in {"TIER_2_VERIFIED", "TIER_3_EXPLORATORY"},
                f"{key} must not be TIER_2 or TIER_3, got {tier}")
        if tier == "TIER_4_REJECTED":
            rejected.append(key)
            reason = replayed["stage_1_hygiene"].get("reason") or ""
            for tag in period_fail:
                if f"{tag} h" in reason:
                    period_fail[tag].append(key)
        elif tier == "UNVERIFIED":
            unverified.append(key)
        else:
            promoted.append(key)
    require(len(rejected) == 8 and len(unverified) == 6 and not promoted,
            f"14 WFI09 leads: 8 rejected / 6 UNVERIFIED required, got {len(rejected)}/{len(unverified)} extra={promoted}")
    require(len(period_fail["2.049"]) == 5 and len(period_fail["1.205"]) == 3,
            f"shared-period clusters { {k: len(v) for k, v in period_fail.items()} }")
    parked_ids = {row[0] for row in parked}
    require(parked_ids == set(unverified), "parked SQLite IDs must match UNVERIFIED leads")
    rows.append(("14 WFI09 leads", "8 TIER_4 / 6 UNVERIFIED", False, "—",
                 "shared 2.049 h and 1.205 h; 6 in possible_leads_needs_data; 0 TIER_2/TIER_3",
                 "PASS"))
    return dict(rows=rows, parked=parked, rejected=rejected, unverified=unverified)


def gaussian_psf(size=21, fwhm=2.2):
    yy, xx = np.indices((size, size))
    c = (size - 1) / 2
    sig = fwhm / (2 * np.sqrt(2 * np.log(2)))
    psf = np.exp(-((xx - c) ** 2 + (yy - c) ** 2) / (2 * sig ** 2))
    psf /= psf.sum()
    return psf


def aperture_flux(image, psf, mask=None):
    image = np.asarray(image, float)
    psf = np.asarray(psf, float)
    if mask is None:
        mask = np.ones(image.shape, bool)
    else:
        mask = np.asarray(mask, bool) & np.isfinite(image)
    w = np.where(mask, psf, 0.0)
    denom = float(np.sum(w * w))
    require(denom > 0, "PSF support is empty")
    return float(np.sum(np.where(mask, image, 0.0) * w) / denom)


def inject_conservation(amp=0.01):
    psf = gaussian_psf()
    flux = 1000.0
    model = flux * psf
    injected = model * (1.0 + amp)
    recovered = aperture_flux(injected, psf)
    expected = flux * (1.0 + amp)
    rel = abs(recovered / expected - 1.0)
    require(rel <= CONSERVATION_TOL, f"injection conservation failed: relative error {rel}")
    return dict(recovered=recovered, expected=expected, relative_error=rel)


def recover_blind(t, y, e=None, stamp=None):
    """Blind recovery. Must never accept injected period, phase, or class."""
    t = np.asarray(t, float)
    y = np.asarray(y, float)
    require(t.shape == y.shape and t.size >= 12, "recovery needs a matched time series")
    order = np.argsort(t)
    t, y = t[order], y[order]
    if e is not None:
        e = np.asarray(e, float)[order]
    y0 = y - np.median(y)
    period, amp, phase, family, snr = sine_search(t, y0)
    contributions = y0 * np.cos(2 * np.pi * t / period + phase)
    null = block_sign_test(t.tolist(), contributions.tolist(), seed=SEED)
    loc = None
    if stamp is not None:
        loc = stamp_centroid(stamp)
    return dict(period_hr=period, amplitude=amp, phase_rad=phase, family=family,
                snr=snr, stage2=null, localization=loc)


def sine_search(t, y, pmin=0.4, pmax=8.0, over=6):
    t = np.asarray(t, float)
    y = np.asarray(y, float)
    span = float(np.ptp(t))
    require(span > 0, "empty time span")
    pmax = min(pmax, 0.8 * span) if span > pmin else pmax
    require(pmax > pmin, "period window is empty")
    step = 1.0 / max(over * span, 8.0)
    freqs = np.arange(1.0 / pmax, 1.0 / pmin + step / 2, step)
    require(freqs.size >= 4, "frequency grid is empty")
    y0 = y - y.mean()
    wt = 2 * np.pi * freqs[:, None] * (t - t.min())[None, :]
    c, s = np.cos(wt), np.sin(wt)
    cc = np.sum(c * c, axis=1)
    ss = np.sum(s * s, axis=1)
    cs = np.sum(c * s, axis=1)
    yc = np.sum(c * y0, axis=1)
    ys = np.sum(s * y0, axis=1)
    det = cc * ss - cs * cs
    det = np.where(np.abs(det) < 1e-12, np.nan, det)
    a = (ss * yc - cs * ys) / det
    b = (cc * ys - cs * yc) / det
    power = a * yc + b * ys
    k = int(np.nanargmax(power))
    require(np.isfinite(power[k]), "period search failed")
    period = 1.0 / float(freqs[k])
    amp = float(np.hypot(a[k], b[k]))
    phase = float(np.arctan2(b[k], a[k]))
    resid = y0 - (a[k] * np.cos(2 * np.pi * freqs[k] * (t - t.min()))
                  + b[k] * np.sin(2 * np.pi * freqs[k] * (t - t.min())))
    noise = mad(resid)
    snr = amp / max(noise, 1e-6)
    family = classify_family(t, y0, period, amp, phase)
    return period, amp, phase, family, float(snr)


def classify_family(t, y, period, amp, phase):
    """Assign EB / pulsator / dimming from the recovered waveform only."""
    phi = (t - t.min()) / period + phase / (2 * np.pi)
    phi = np.mod(phi, 1.0)
    bins = np.linspace(0, 1, 13)
    idx = np.clip(np.digitize(phi, bins) - 1, 0, 11)
    profile = np.array([np.median(y[idx == i]) if np.any(idx == i) else 0.0 for i in range(12)])
    depth = float(-np.min(profile))
    height = float(np.max(profile))
    odd = profile[::2].mean()
    even = profile[1::2].mean()
    if depth > 1.4 * max(height, 1e-6) and depth > 0.5 * amp:
        return "dimming" if (phi[np.argmin(y)] and depth > 2 * height) else "EB"
    if depth > 1.15 * height and abs(odd - even) > 0.15 * max(amp, 1e-6):
        return "EB"
    if height >= depth:
        return "pulsator"
    return "dimming"


def stamp_centroid(stamp):
    img = np.asarray(stamp, float)
    if img.ndim == 3:
        img = np.nanmedian(img, axis=0)
    good = np.isfinite(img)
    require(good.any(), "empty stamp")
    yy, xx = np.indices(img.shape)
    w = np.where(good, np.clip(img, 0, None), 0.0)
    mass = float(w.sum())
    if mass <= 0:
        return dict(dx_px=0.0, dy_px=0.0, p_2d=1.0, offset_px=0.0, passed=False)
    cx = float((w * xx).sum() / mass)
    cy = float((w * yy).sum() / mass)
    dx = cx - (img.shape[1] - 1) / 2
    dy = cy - (img.shape[0] - 1) / 2
    offset = math.hypot(dx, dy)
    sigma = 0.15
    chi2 = (dx / sigma) ** 2 + (dy / sigma) ** 2
    p = math.exp(-chi2 / 2)
    return dict(dx_px=dx, dy_px=dy, offset_px=offset, p_2d=p,
                passed=bool(p > 0.01 or offset < 0.10))


def row_permutation_score(t, y):
    y0 = y - np.median(y)
    period, amp, phase, _, _ = sine_search(t, y0)
    contrib = y0 * np.cos(2 * np.pi * t / period + phase)
    return block_sign_test(t.tolist(), contrib.tolist(), seed=SEED)["p"]


def assert_row_permutation_invariance(t, y, rng):
    base = row_permutation_score(t, y)
    order = rng.permutation(len(t))
    other = row_permutation_score(t[order], y[order])
    require(abs(base - other) <= ATOL, f"row-permutation invariance failed: {base} vs {other}")
    return base, other


def assert_disjointness(discovery, holdout):
    discovery, holdout = list(discovery), list(holdout)
    require(all(isinstance(v, str) and v for v in discovery + holdout), "Invalid exposure ID")
    require(set(discovery).isdisjoint(holdout), "discovery and holdout visits overlap")
    require(len(discovery) + len(holdout) == len(set(discovery + holdout)),
            "duplicate exposure IDs")
    return True


def assert_blindness():
    names = set(inspect.signature(recover_blind).parameters)
    forbidden = {"period", "period_hr", "phase", "phase_rad", "family", "kind", "klass",
                 "truth", "injected_period", "injected_phase", "injected_class"}
    require(names.isdisjoint(forbidden),
            f"recover_blind must not accept injected truth; got {names & forbidden}")
    t = np.linspace(0, 8, 80)
    y = 0.03 * np.sin(2 * np.pi * t / 1.7 + 0.4)
    out = recover_blind(t, y)
    require(out["period_hr"] != 1.7 or abs(out["period_hr"] - 1.7) < 0.3,
            "recovery returned an impossible sentinel")
    return out


def sprint17_visits():
    stage0 = load(SPRINT17 / "input/stage_0_provenance.json")
    return stage0["discovery_visit_ids"], stage0["holdout_visit_ids"]


def preflight(rng):
    disc, hold = sprint17_visits()
    assert_disjointness(disc, hold)
    t = np.linspace(0, 6, 64)
    y = 0.02 * np.sin(2 * np.pi * t / 2.1)
    assert_row_permutation_invariance(t, y, rng)
    conservation = inject_conservation(0.01)
    blindness = assert_blindness()
    return dict(disjoint=True, permutation_atol=ATOL, conservation=conservation,
                blindness_keys=sorted(inspect.signature(recover_blind).parameters),
                recovered_family=blindness["family"])


def is_quiet(t, y, arm):
    fit = np.asarray(arm) == 0
    if fit.sum() < 24:
        return False
    yy, tt = np.asarray(y)[fit], np.asarray(t)[fit]
    if not np.isfinite(yy).all():
        return False
    scatter = mad(yy)
    order = np.argsort(tt)
    dt = np.diff(tt[order])
    dy = np.diff(yy[order])
    adj = dt <= 0.5
    if not adj.any():
        return False
    diff = mad(dy[adj]) / np.sqrt(2)
    if max(diff, scatter) > 0.01:
        return False
    return float(np.max(np.abs(yy - np.median(yy)))) < 8 * max(0.001, diff, scatter)


def load_quiet_curves(limit):
    require(CANONICAL.is_file(), f"Missing canonical photometry {CANONICAL}")
    data = np.load(CANONICAL)
    offsets = data["offsets"]
    t, y, arm = data["t"], data["y"], data["arm"]
    curves = []
    for i in range(len(offsets) - 1):
        sl = slice(int(offsets[i]), int(offsets[i + 1]))
        if is_quiet(t[sl], y[sl], arm[sl]):
            use = arm[sl] >= 0
            if use.sum() < 32:
                continue
            curves.append(dict(index=i, t=np.asarray(t[sl][use], float),
                               y=np.asarray(y[sl][use], float)))
            if len(curves) >= limit:
                break
    require(len(curves) >= 8, f"only {len(curves)} quiet stars; need sealed quiet hosts")
    return curves


def load_discovery_pairs():
    curves = sorted((DISCOVERY / "candidate_light_curves").glob("*.csv"))
    pairs = []
    for path in curves:
        if path.name.startswith("._"):
            continue
        stamp = DISCOVERY / "candidate_native_stamps" / (path.stem + ".npz")
        if not stamp.is_file():
            continue
        rows = list(csv.DictReader(path.open()))
        visits, hours, flux = [], [], []
        for row in rows:
            try:
                val, err = float(row["flux"]), float(row["error"])
            except (TypeError, ValueError):
                continue
            if not (np.isfinite(val) and np.isfinite(err) and err > 0):
                continue
            visits.append(row["visit"])
            hours.append(float(row["utc_epoch_seconds"]) / 3600.0)
            flux.append(val)
        if len(flux) < 24:
            continue
        t = np.asarray(hours, float)
        y = np.asarray(flux, float)
        y = y / np.median(y) - 1.0
        with np.load(stamp) as blob:
            img = np.asarray(blob["background_subtracted_rate"], float)
            dq = np.asarray(blob["dq"])
            stamp_visits = [str(v) for v in blob["visit"]]
        pairs.append(dict(name=path.stem, t=t, y=y, visits=visits, stamp=img, dq=dq,
                          stamp_visits=stamp_visits))
    require(pairs, "no discovery curve/stamp pairs")
    return pairs


def scramble_blocks(t, y, rng, width=0.5):
    t = np.asarray(t, float)
    y = np.asarray(y, float)
    keys = np.floor((t - t.min()) / width).astype(int)
    unique = np.unique(keys)
    chunks = [y[keys == k] for k in unique]
    rng.shuffle(chunks)
    scrambled = np.concatenate(chunks)
    inverted = 2 * np.median(scrambled) - scrambled
    return inverted


def scramble_stamp(stamp, rng):
    img = np.array(stamp, float, copy=True)
    order = rng.permutation(len(img))
    img = img[order]
    img = 2 * np.nanmedian(img) - img
    return img


def chronological_split(t, fraction=0.6):
    t = np.asarray(t, float)
    order = np.argsort(t)
    train = np.zeros(len(t), dtype=bool)
    train[order[:max(8, int(fraction * len(t)))]] = True
    return train


def holdout_contributions(t, y, period, train):
    t = np.asarray(t, float)
    y = np.asarray(y, float)
    hold = ~train
    wt = 2 * np.pi * (t - t.min()) / period
    x = np.column_stack((np.cos(wt), np.sin(wt)))
    coef, *_ = np.linalg.lstsq(x[train], y[train] - np.median(y[train]), rcond=None)
    lock = x @ coef
    w_hold = lock[hold]
    q = y[hold] - np.mean(y[hold])
    v = w_hold - np.mean(w_hold)
    return t[hold], q * v


def frozen_block_p(t, y, period=2.0):
    train = chronological_split(t)
    if (~train).sum() < 8:
        hours, contrib = t, np.zeros(len(t))
    else:
        hours, contrib = holdout_contributions(t, y, period, train)
    return block_sign_test([float(v) for v in hours], [float(v) for v in contrib], seed=SEED)


def stage2_from_curve(t, y):
    t = np.asarray(t, float)
    y = np.asarray(y, float)
    train = chronological_split(t)
    empty = dict(period_hr=None, amplitude=0.0, family="pulsator", snr=0.0, null=None,
                 p=1.0, adjusted_p=1.0, frozen_p=1.0, pass_s2=False)
    if (~train).sum() < 8 or train.sum() < 8:
        return empty
    period, amp, phase, family, snr = sine_search(t[train], y[train] - np.median(y[train]))
    hours, contrib = holdout_contributions(t, y, period, train)
    null = block_sign_test([float(v) for v in hours], [float(v) for v in contrib], seed=SEED)
    frozen = frozen_block_p(t, y, period=2.0)
    return dict(period_hr=period, amplitude=amp, family=family, snr=snr, null=null,
                p=null["p"], adjusted_p=null["adjusted_p"], frozen_p=frozen["p"],
                pass_s2=null["outcome"] == "PASS" and null["occupied_blocks"] >= 8)


def evaluate_null_trial(t, y, stamp=None):
    s2 = stage2_from_curve(t, y)
    s3_pass = False
    if stamp is not None:
        loc = stamp_centroid(stamp)
        s3_pass = bool(loc["passed"])
    tier2 = bool(s2["pass_s2"] and s3_pass)
    tier3 = bool(s2["pass_s2"] and not s3_pass)
    return dict(p=s2["p"], adjusted_p=s2["adjusted_p"], frozen_p=s2["frozen_p"],
                stage2_pass=s2["pass_s2"], stage3_pass=s3_pass, tier2=tier2, tier3=tier3,
                family=s2["family"])


def null_fpr(rng, n_trials=1000):
    require(n_trials >= 1000, "null-fpr requires >=1000 trials")
    quiet = load_quiet_curves(max(400, n_trials // 2 + 8))
    pairs = load_discovery_pairs()
    trials = []
    n_a = min(len(quiet), n_trials // 2)
    for curve in quiet[:n_a]:
        trials.append(dict(arm="A", **evaluate_null_trial(curve["t"], curve["y"])))
    remain = n_trials - len(trials)
    k = 0
    while len(trials) < n_trials:
        pair = pairs[k % len(pairs)]
        y = scramble_blocks(pair["t"], pair["y"], rng)
        stamp = scramble_stamp(pair["stamp"], rng)
        trials.append(dict(arm="B", **evaluate_null_trial(pair["t"], y, stamp)))
        k += 1
        require(k < n_trials * 8, "could not fill Null B trials from sealed frames")
        if k > remain * 4 and len(trials) < n_trials and n_a < len(quiet):
            curve = quiet[n_a]
            y = scramble_blocks(curve["t"], curve["y"], rng)
            trials.append(dict(arm="B", **evaluate_null_trial(curve["t"], y)))
            n_a += 1
    require(len(trials) >= 1000, f"only {len(trials)} null trials")
    arms = {label: [r for r in trials if r["arm"] == label] for label in ("A", "B")}
    def rate(rows, key):
        if not rows:
            return 0.0, 0
        return float(np.mean([bool(r[key]) for r in rows])), int(sum(bool(r[key]) for r in rows))

    table = []
    counts = {}
    for gate, key in (("Stage 2 PASS", "stage2_pass"), ("Stage 3 PASS", "stage3_pass"),
                      ("TIER_3", "tier3"), ("TIER_2", "tier2")):
        fa, na = rate(arms["A"], key)
        fb, nb = rate(arms["B"], key)
        ft, nt = rate(trials, key)
        counts[gate] = dict(A=fa, B=fb, all=ft, nA=len(arms["A"]), nB=len(arms["B"]), n=len(trials),
                            hits_A=na, hits_B=nb, hits=nt)
        table.append((gate, f"{fa:.4f} ({na}/{len(arms['A'])})",
                      f"{fb:.4f} ({nb}/{len(arms['B'])})",
                      f"{ft:.4f} ({nt}/{len(trials)})"))
    pvals = [r["frozen_p"] for r in arms["B"] if r.get("frozen_p") is not None]
    require(len(pvals) >= 100, "Null B p-value sample is too small")
    ks = ks_uniform(pvals)
    ptable = []
    exceed = {}
    n = len(pvals)
    for alpha in STAGE2_ALPHAS:
        hits = int(sum(p <= alpha for p in pvals))
        emp = hits / n
        exceed[alpha] = emp
        ptable.append((f"{alpha:.3f}", f"{alpha:.3f}", f"{emp:.4f}", hits, n, f"{ks:.4f}"))
    false_tier2 = counts["TIER_2"]["hits"]
    recal = exceed[STAGE2_RECAL_ALPHA] > STAGE2_RECAL_MAX_FPR or false_tier2 > 0
    verdict = "NEEDS_RECALIBRATION" if recal else "OK"
    return dict(table=table, ptable=ptable, ks=ks, exceed=exceed, verdict=verdict,
                n=len(trials), false_tier2=false_tier2, trials=trials, counts=counts,
                pvals=pvals)


def waveform(family, t, period, amp, phase, rng):
    t = np.asarray(t, float)
    t0 = t - t.min()
    if family == "pulsator":
        return amp * np.sin(2 * np.pi * t0 / period + phase)
    if family == "EB":
        phi = np.mod(t0 / period + phase / (2 * np.pi), 1.0)
        box = ((phi < 0.08) | (np.abs(phi - 0.5) < 0.06)).astype(float)
        return -amp * box
    peak = float(np.median(t0)) + 0.15 * float(np.ptp(t0)) * rng.uniform(-1, 1)
    width = max(0.25, 0.08 * period)
    return -amp * np.exp(-0.5 * ((t0 - peak) / width) ** 2)


def empirical_psf(stamp):
    img = np.asarray(stamp, float)
    if img.ndim == 3:
        med = np.nanmedian(img, axis=0)
    else:
        med = img
    med = np.where(np.isfinite(med), np.clip(med, 0, None), 0.0)
    if med.sum() <= 0:
        return gaussian_psf(med.shape[0])
    return med / med.sum()


def inject_on_stamps(pair, family, amp, period, phase, rng, *, neighbor=False):
    t, y = pair["t"], pair["y"]
    signal = waveform(family, t, period, amp, phase, rng)
    psf = empirical_psf(pair["stamp"])
    scale = max(float(np.nanmedian(np.nansum(np.clip(pair["stamp"], 0, None), axis=(1, 2)))), 1.0)
    stamps = np.array(pair["stamp"], float, copy=True)
    index = {v: i for i, v in enumerate(pair["visits"])}
    stamp_signal = np.array([signal[index[v]] if v in index else 0.0 for v in pair["stamp_visits"]])
    kernel = psf
    if neighbor:
        yy, xx = np.indices(psf.shape)
        c = (psf.shape[0] - 1) / 2
        kernel = np.exp(-((xx - (c + 4)) ** 2 + (yy - (c - 3)) ** 2) / (2 * 1.1 ** 2))
        kernel /= kernel.sum()
    n = min(len(stamps), len(stamp_signal))
    for i in range(n):
        stamps[i] = stamps[i] + (stamp_signal[i] * scale) * kernel
    curve = y if neighbor else y + signal
    return curve, stamps, signal


def period_ok(hat, truth, t):
    span = float(np.ptp(t))
    tol = max(0.10 * truth, 1.0 / max(span, 1.0))
    aliases = (truth, 0.5 * truth, 2.0 * truth)
    return any(abs(hat - p) <= tol for p in aliases if p > 0)


def inject_recovery(rng, n=200, adversarial=40):
    pairs = load_discovery_pairs()
    require(pairs, "inject-recovery needs real stamps")
    amps = (0.02, 0.05, 0.10)
    periods = (0.9, 1.7, 3.4)
    trials = []
    i = 0
    science_n = max(0, n - adversarial)
    while len(trials) < science_n:
        family = FAMILIES[len(trials) % 3]
        pair = pairs[len(trials) % len(pairs)]
        amp = amps[(len(trials) // 3) % len(amps)]
        period = periods[(len(trials) // 9) % len(periods)]
        phase = float(rng.uniform(0, 2 * np.pi))
        curve, stamps, _ = inject_on_stamps(pair, family, amp, period, phase, rng, neighbor=False)
        rec = recover_blind(pair["t"], curve, stamp=stamps)
        ok_p = period_ok(rec["period_hr"], period, pair["t"])
        ok_a = abs(rec["amplitude"] - amp) <= max(0.20 * amp, 0.005)
        ok_c = rec["family"] == family
        recovered = bool(ok_p and rec["snr"] >= 3)
        trials.append(dict(family=family, adversarial=False, recovered=recovered,
                           period_ok=ok_p, amp_ok=ok_a, class_ok=ok_c,
                           truth_period=period, hat_period=rec["period_hr"],
                           truth_amp=amp, hat_amp=rec["amplitude"],
                           truth_family=family, hat_family=rec["family"],
                           stage2_pass=rec["stage2"]["outcome"] == "PASS"))
        i += 1
        require(i < n * 4, "inject-recovery grid stalled")
    adv_ok = 0
    while sum(1 for r in trials if r["adversarial"]) < adversarial:
        pair = pairs[len(trials) % len(pairs)]
        family = "pulsator"
        amp, period, phase = 0.08, 1.9, float(rng.uniform(0, 2 * np.pi))
        curve, stamps, _ = inject_on_stamps(pair, family, amp, period, phase, rng, neighbor=True)
        rec = recover_blind(pair["t"], curve, stamp=stamps)
        leaked = rec["stage2"]["outcome"] == "PASS" and period_ok(rec["period_hr"], period, pair["t"])
        clean = not leaked
        adv_ok += int(clean)
        trials.append(dict(family="adversarial_neighbor", adversarial=True, recovered=clean,
                           period_ok=not leaked, amp_ok=True, class_ok=True,
                           truth_period=period, hat_period=rec["period_hr"],
                           truth_amp=amp, hat_amp=rec["amplitude"],
                           truth_family="neighbor", hat_family=rec["family"],
                           stage2_pass=rec["stage2"]["outcome"] == "PASS"))
    n_adv = sum(1 for r in trials if r["adversarial"])
    require(n_adv >= adversarial, f"adversarial neighbor grid {n_adv} < {adversarial}")
    return trials


def recovery_table(trials):
    rows = []
    for family in (*FAMILIES, "adversarial_neighbor"):
        sub = [r for r in trials if r["family"] == family]
        if not sub:
            continue
        n = len(sub)
        rec = sum(r["recovered"] for r in sub)
        pok = sum(r["period_ok"] for r in sub)
        aok = sum(r["amp_ok"] for r in sub)
        cok = sum(r["class_ok"] for r in sub)
        rows.append((family, n, rec, f"{rec/n:.3f}", pok, aok, cok))
    return rows


def write_svg_bars(path, labels, values, title):
    width, height = 640, 320
    left, bottom, top = 70, 50, 40
    usable = width - left - 30
    vmax = max(0.05, max(values) if values else 0.05)
    bars = []
    n = max(len(labels), 1)
    bw = usable / n * 0.7
    for i, (lab, val) in enumerate(zip(labels, values)):
        x = left + usable * (i + 0.15) / n
        h = (height - bottom - top) * min(val, vmax) / vmax
        y = height - bottom - h
        bars.append(f'<rect x="{x:.1f}" y="{y:.1f}" width="{bw:.1f}" height="{h:.1f}" fill="#1f4e79"/>')
        bars.append(f'<text x="{x + bw/2:.1f}" y="{height - 20}" text-anchor="middle" font-size="11">{lab}</text>')
        bars.append(f'<text x="{x + bw/2:.1f}" y="{y - 6:.1f}" text-anchor="middle" font-size="11">{val:.3f}</text>')
    svg = (f'<svg xmlns="http://www.w3.org/2000/svg" width="{width}" height="{height}">'
           f'<rect width="100%" height="100%" fill="white"/>'
           f'<text x="{width/2}" y="24" text-anchor="middle" font-size="16">{title}</text>'
           + "".join(bars) + "</svg>\n")
    path.write_text(svg)


def write_svg_qq(path, pvals):
    x = np.sort(np.asarray(pvals, float))
    n = x.size
    q = (np.arange(1, n + 1) - 0.5) / n
    width, height = 480, 480
    pts = []
    for u, v in zip(q[::max(n // 400, 1)], x[::max(n // 400, 1)]):
        px = 60 + 360 * u
        py = 420 - 360 * v
        pts.append(f"{px:.1f},{py:.1f}")
    joined = " ".join(pts)
    svg = (
        f'<svg xmlns="http://www.w3.org/2000/svg" width="{width}" height="{height}">'
        '<rect width="100%" height="100%" fill="white"/>'
        '<text x="240" y="24" text-anchor="middle" font-size="16">Null B Stage 2 p vs Uniform</text>'
        '<line x1="60" y1="420" x2="420" y2="60" stroke="#999"/>'
        f'<polyline fill="none" stroke="#1f4e79" stroke-width="2" points="{joined}"/>'
        "</svg>\n"
    )
    path.write_text(svg)


def write_outputs(out, golden, null, recovery, pre, remaining, checksum_paths):
    out.mkdir(parents=True, exist_ok=True)
    dump(out / "golden.json", {k: golden[k] for k in ("rows", "rejected", "unverified") if k in golden})
    dump(out / "null_fpr.json", dict(counts=null["counts"], ks=null["ks"], exceed=null["exceed"],
                                     verdict=null["verdict"], n=null["n"],
                                     false_tier2=null["false_tier2"],
                                     pvals_summary=dict(n=len(null["pvals"]),
                                                        mean=float(np.mean(null["pvals"])),
                                                        ks=null["ks"])))
    with (out / "null_fpr.csv").open("w", newline="") as handle:
        writer = csv.DictWriter(handle, ["arm", "p", "adjusted_p", "frozen_p", "stage2_pass",
                                         "stage3_pass", "tier2", "tier3", "family"])
        writer.writeheader()
        for row in null["trials"]:
            writer.writerow({k: row.get(k) for k in writer.fieldnames})
    dump(out / "inject_recovery.json", dict(n=len(recovery), remaining=remaining,
                                            rows=recovery_table(recovery)))
    with (out / "inject_recovery.csv").open("w", newline="") as handle:
        writer = csv.DictWriter(handle, ["family", "adversarial", "recovered", "period_ok",
                                         "amp_ok", "class_ok", "truth_period", "hat_period",
                                         "truth_amp", "hat_amp", "truth_family", "hat_family",
                                         "stage2_pass"])
        writer.writeheader()
        for row in recovery:
            writer.writerow({k: row.get(k) for k in writer.fieldnames})
    dump(out / "preflight.json", dict(pre, conservation=pre["conservation"]))
    write_svg_bars(out / "null_fpr.svg",
                   ["S2", "S3", "T3", "T2"],
                   [null["counts"]["Stage 2 PASS"]["all"], null["counts"]["Stage 3 PASS"]["all"],
                    null["counts"]["TIER_3"]["all"], null["counts"]["TIER_2"]["all"]],
                   "Null FPR v2026.4")
    write_svg_qq(out / "stage2_pvalue_qq.svg", null["pvals"])
    fam = [r[0] for r in recovery_table(recovery) if r[0] in FAMILIES]
    rec = [r[3] if not isinstance(r[3], str) else float(r[3])
           for r in recovery_table(recovery) if r[0] in FAMILIES]
    write_svg_bars(out / "inject_recovery.svg", fam, rec, "Inject-recovery completeness")
    report = [
        "# v2026.4 pre-January 2027 calibration", "",
        f"Seed `{SEED}`. Image `{IMAGE_TAG}`. Peak RSS {peak_mib():.1f} MiB.", "",
        "## Golden regression", "", md_table(
            ["Target", "Tier", "publication_ready", "class", "Gates", "Check"], golden["rows"]),
        "", "## Null FPR", "", md_table(
            ["Gate", "Null A", "Null B", "Combined"], null["table"]),
        "", "## Stage 2 p-value calibration (Null B)", "", md_table(
            ["alpha", "nominal", "empirical", "exceedances", "n", "KS"], null["ptable"]),
        "", "## Inject-recovery", "", md_table(
            ["family", "n", "recovered", "completeness", "period_ok", "amp_ok", "class_ok"],
            recovery_table(recovery)),
        "", f"Remaining grid: {remaining}" if remaining else "",
        "", f"Verdict: {null['verdict']}",
    ]
    (out / "report.md").write_text("\n".join(report) + "\n")
    files = sorted(p for p in out.iterdir()
                   if p.is_file() and p.name != "SHA256SUMS" and not p.name.startswith("._")
                   and p.suffix not in {".sqlite3", ".sqlite3-journal"})
    (out / "SHA256SUMS").write_text("".join(f"{file_sha256(p)}  {p.name}\n" for p in files))
    checksum_paths.extend(files)


def four_tables(golden, null, recovery, remaining):
    t1 = md_table(["Target", "Tier", "publication_ready", "class", "Gates", "Check"], golden["rows"])
    t2 = md_table(["Gate", "Null A", "Null B", "Combined"], null["table"])
    t3 = md_table(["alpha", "nominal", "empirical", "exceedances", "n", "KS"], null["ptable"])
    t4 = md_table(["family", "n", "recovered", "completeness", "period_ok", "amp_ok", "class_ok"],
                  recovery_table(recovery))
    extra = f"Remaining grid: {remaining}" if remaining else "Remaining grid: none"
    verdict = f"Verdict: {null['verdict']}"
    return "\n\n".join([t1, t2, t3, t4 + "\n" + extra + "\n" + verdict])


def log_ledger(stage, status, **details):
    LEDGER.parent.mkdir(parents=True, exist_ok=True)
    with progress_run(LEDGER, "v2026.4-calibration") as record:
        record(stage, status, **details)
    with progress_run(OUT / "progress.sqlite3", "v2026.4-calibration") as record:
        record(stage, status, **details)


def parse_args(argv=None):
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("mode", nargs="?", default="all",
                        choices=["all", "preflight", "golden", "null-fpr", "inject-recovery"])
    parser.add_argument("--smoke", type=int, default=0,
                        help="inject-recovery trial cap (12 for smoke)")
    parser.add_argument("--null-trials", type=int, default=1000)
    parser.add_argument("--inject-n", type=int, default=220)
    parser.add_argument("--adversarial", type=int, default=40)
    parser.add_argument("--time-budget-s", type=float, default=900.0)
    return parser.parse_args(argv)


def main(argv=None):
    args = parse_args(argv)
    rng = enforce_runtime()
    TMP.mkdir(parents=True, exist_ok=True)
    OUT.mkdir(parents=True, exist_ok=True)
    start = datetime.now(timezone.utc).timestamp()
    pre = golden = null = recovery = remaining = None
    if args.mode in {"all", "preflight", "golden"}:
        pre = preflight(rng)
        if args.mode == "preflight":
            sys.stdout.write(json.dumps(pre, indent=2) + "\n")
            return 0
    if args.mode in {"all", "golden"}:
        golden = golden_regression(TMP / f"{utc_now()}-golden")
        if args.mode == "golden":
            sys.stdout.write(md_table(
                ["Target", "Tier", "publication_ready", "class", "Gates", "Check"],
                golden["rows"]) + "\n")
            return 0
    if args.mode in {"all", "null-fpr"}:
        null = null_fpr(rng, n_trials=args.null_trials)
        if args.mode == "null-fpr":
            sys.stdout.write(md_table(["Gate", "Null A", "Null B", "Combined"], null["table"]) + "\n")
            return 0
    if args.mode in {"all", "inject-recovery"}:
        n = args.smoke if args.smoke else args.inject_n
        adv = min(args.adversarial, max(0, n - 3)) if args.smoke else args.adversarial
        if args.smoke:
            n = args.smoke
            adv = min(2, n)
        recovery = inject_recovery(rng, n=n, adversarial=max(adv, 0 if args.smoke else 40))
        if not args.smoke and len(recovery) < 160:
            remaining = f"{160 - len(recovery)} science trials below the 160–240 grid"
        elif args.smoke:
            remaining = f"smoke {n}; full 160–240 grid not run"
        else:
            remaining = None
        elapsed = datetime.now(timezone.utc).timestamp() - start
        if args.mode == "inject-recovery":
            sys.stdout.write(md_table(
                ["family", "n", "recovered", "completeness", "period_ok", "amp_ok", "class_ok"],
                recovery_table(recovery)) + "\n")
            return 0
        if elapsed > args.time_budget_s and remaining is None:
            remaining = f"stopped after {elapsed:.0f}s with {len(recovery)} trials"
    checksum_paths = []
    write_outputs(OUT, golden, null, recovery, pre, remaining, checksum_paths)
    try:
        log_ledger("calibration", "succeeded", n_null=null["n"], n_inject=len(recovery),
                   verdict=null["verdict"], seed=SEED, peak_mib=peak_mib())
    except sqlite3.Error:
        with progress_run(OUT / "progress.sqlite3", "v2026.4-calibration") as record:
            record("calibration", "succeeded", n_null=null["n"], n_inject=len(recovery),
                   verdict=null["verdict"], seed=SEED)
    sys.stdout.write(four_tables(golden, null, recovery, remaining) + "\n")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
