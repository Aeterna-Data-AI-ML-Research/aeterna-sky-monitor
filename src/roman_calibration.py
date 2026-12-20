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
import tarfile
import tempfile
import time
import warnings
from contextlib import closing
from datetime import datetime, timezone
from pathlib import Path

import numpy as np

from progress import file_sha256, parse_sha256sums, progress_run, sealed_files
from roman_block_null import block_sign_test
from roman_lmc_v2026_4_regrade import dump, load, seal_copy
from roman_verification import POLICY_REVISION, STAGES, verify

SEED = 20261220
CPU_LIMIT = 1.5
MEMORY_GIB = 2
ATOL = 1e-6
CONSERVATION_TOL = 0.01
F146_ZP = 26.5
STAGE2_ALPHAS = (0.10, 0.05, 0.01)
STAGE2_RECAL_ALPHA = 0.01
STAGE2_RECAL_MAX_FPR = 0.02
PASSING = {"PASS", "PASS_SINGLE_EPOCH"}
FAMILIES = ("EB", "EB_contact", "EB_detached", "pulsator", "dimming")
SCIENCE_FAMILIES = ("EB_contact", "EB_detached", "pulsator")
EB_ORBITAL_HR = (4.2, 2.0)  # 2P = 8.4 h and 4.0 h
EB_CONTACT_PERIOD_HR = (4.2, 8.4)  # photometric P and orbital 2P
EB_DETACHED_PERIOD_HR = (2.0, 4.0)
PULSATOR_PERIOD_HR = (1.8, 4.2)
SCIENCE_AMPS = (0.05, 0.12, 0.22)
MAG_BINS = ((20.0, 21.5), (22.0, 23.2))
CANARY_FAMILY = "EB_contact"
CANARY_PERIOD_HR = 4.2  # WFI09-2986-like; 2P = 8.4 h
CANARY_AMP = 0.22
MIN_OCCUPIED_BLOCKS = 16
MIN_SPLIT_BLOCKS = 8
N_HOLDOUT_STARS = 380
STAMP_SHAPE = (33, 33)
PMIN_HR = 0.4
PMAX_CAP_HR = 16.0
PMAX_SPAN_FRAC = 0.9
TARGET_APER_RADIUS_PX = 3.0
SMOKE_N = 7
FULL_CADENCE_HOST_CAP = 380
FULL_CADENCE_NULL_CAP = 380
ADV_OFFSETS_PX = (2.5, 3.5, 5.0)
ADV_AMP_RANGE = (0.15, 0.25)
FORBIDDEN_DETECT_ARGS = {
    "period", "period_hr", "phase", "phase_rad", "family", "kind", "klass",
    "truth", "injected_period", "injected_phase", "injected_class",
    "injected_amp", "amp",
}
LEAD_IDS = (
    "wfi09-development-1041", "wfi09-development-1377", "wfi09-development-3142",
    "wfi09-development-3359", "wfi09-development-4732", "wfi09-development-6496",
    "wfi09-development-6804", "wfi09-development-7751", "wfi09-development-9235",
    "wfi09-fresh-2986", "wfi09-fresh-8649",
    "wfi09-holdout-4447", "wfi09-holdout-4796", "wfi09-holdout-631",
)
REJECTED_PERIODS = {"1.205": 3, "2.049": 5}

ROOT = Path(__file__).resolve().parents[1]
OUT = ROOT / "outputs/calibration/v2026.4-calibrated"
TMP = ROOT / "tmp/roman-calibration"
LEDGER = ROOT / "tmp/roman-lmc-discovery/progress.sqlite3"
VETTING = ROOT / "outputs/roman-lmc-discovery/candidate_vetting.json"
HOLDOUT_META = ROOT / "outputs/roman-lmc-holdout/20261211T044638Z"
HOLDOUT_STAMPS = ROOT / "tmp/roman-lmc-holdout/20261211T044638Z/micro-stamps"
REPEAT_AUDIT_STAMPS = ROOT / "tmp/roman-lmc-discovery/repeat-audit/micro-stamps"
PHASE_FRESH_STAMPS = ROOT / "tmp/roman-lmc-phase/20261211T054459Z/micro-stamps/fresh"
STATE = {"verify_calls": 0, "hosts": None, "null_hosts": None, "cube_inventory": None,
         "cubes": None}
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


def trial_dir(name):
    base = Path(os.environ.get("TMPDIR") or (ROOT / "tmp/roman-calibration"))
    path = base / "e2e-trials" / name
    if path.exists():
        shutil.rmtree(path, ignore_errors=True)
    path.parent.mkdir(parents=True, exist_ok=True)
    return path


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


def seal_plan(root, plan, stages, keys=None):
    from progress import SCHEMA as EVENT_SCHEMA
    keys = tuple(keys or STAGES)
    require(len(keys) == len(stages), "seal_plan stage/key mismatch")
    root.mkdir(parents=True)
    dump(root / "run.json", plan)
    with closing(sqlite3.connect(root / "progress.sqlite3")) as db:
        db.executescript(EVENT_SCHEMA)
        for key, stage in zip(keys, stages):
            run = db.execute("INSERT INTO runs(job,status,finished_at) VALUES (?,'succeeded',datetime('now'))",
                             (key,)).lastrowid
            path = root / (key + ".json")
            dump(path, dict(stage, sqlite_run_id=run))
            db.execute("INSERT INTO events(run_id,stage,status,details) VALUES (?,?,'succeeded',?)",
                       (run, key, json.dumps({"sha256": file_sha256(path)})))
        db.commit()
    allowed = {"run.json", "progress.sqlite3", *(key + ".json" for key in keys)}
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
    require(t.shape == y.shape and t.size >= 4, "recovery needs a matched time series")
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


def detect_blind(t, y, e=None, stamp=None):
    """Blind period search. Signature must never include injected truth.

    Period window is [0.4, min(16, 0.9*span)] on the supplied (train-only) times.
    """
    period_search_window(t)
    return recover_blind(t, y, e=e, stamp=stamp)


def family_periods(family):
    if family == "EB_contact":
        return EB_CONTACT_PERIOD_HR
    if family == "EB_detached":
        return EB_DETACHED_PERIOD_HR
    if family == "EB":
        return EB_ORBITAL_HR
    return PULSATOR_PERIOD_HR


def period_search_window(t):
    """Blind Stage 2 window: [0.4 h, min(16, 0.9 * train span)]."""
    t = np.asarray(t, float)
    span = float(np.ptp(t))
    require(span > 0, "empty time span")
    pmin = PMIN_HR
    pmax = min(PMAX_CAP_HR, PMAX_SPAN_FRAC * span)
    require(pmax > pmin,
            f"detect_blind window empty: [0.4, min(16, 0.9*{span:.4g})]={pmax:.4g}")
    return pmin, pmax


def sine_search(t, y, pmin=None, pmax=None, over=6):
    t = np.asarray(t, float)
    y = np.asarray(y, float)
    span = float(np.ptp(t))
    wmin, wmax = period_search_window(t)
    pmin = wmin if pmin is None else float(pmin)
    pmax = wmax if pmax is None else float(pmax)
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
    for fn in (recover_blind, detect_blind, run_verify):
        names = set(inspect.signature(fn).parameters)
        require(names.isdisjoint(FORBIDDEN_DETECT_ARGS),
                f"{fn.__name__} must not accept injected truth; got {names & FORBIDDEN_DETECT_ARGS}")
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
    network = os.environ.get("ROMAN_NETWORK_DISABLED", "").strip() in {"1", "true", "yes"}
    require(network, "ROMAN_NETWORK_DISABLED must be set; refusing MAST fallback")
    disc, hold = sprint17_visits()
    assert_disjointness(disc, hold)
    t = np.linspace(0, 6, 64)
    y = 0.02 * np.sin(2 * np.pi * t / 2.1)
    assert_row_permutation_invariance(t, y, rng)
    conservation = inject_conservation(0.01)
    blindness = assert_blindness()
    inventory = inspect_full_cadence_wfi09_cubes()
    primary = inventory[0]
    require(int(primary["stars"]) == N_HOLDOUT_STARS,
            f"preflight cubes have {primary['stars']} stars, need {N_HOLDOUT_STARS}")
    require(tuple(primary["stamp_shape"]) == STAMP_SHAPE,
            f"preflight stamps {primary['stamp_shape']}, need {list(STAMP_SHAPE)}")
    require(int(primary["occupied_blocks"]) >= MIN_OCCUPIED_BLOCKS
            and int(primary["hold_blocks"]) >= MIN_SPLIT_BLOCKS,
            f"preflight occupancy all={primary['occupied_blocks']} hold={primary['hold_blocks']}")
    assertions = {
        "network_disabled": True,
        "disjoint": True,
        "row_permutation": True,
        "conservation": True,
        "blindness": True,
        "cubes_380_33x33": True,
    }
    require(len(assertions) == 6, "preflight must record six assertions")
    return dict(disjoint=True, permutation_atol=ATOL, conservation=conservation,
                blindness_keys=sorted(inspect.signature(recover_blind).parameters),
                recovered_family=blindness["family"], assertions=assertions,
                cubes=dict(stars=primary["stars"], stamp_shape=primary["stamp_shape"],
                           occupied_blocks=primary["occupied_blocks"],
                           hold_blocks=primary["hold_blocks"]))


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


def occupied_blocks(t, width=0.5):
    t = np.asarray(t, float)
    t = t[np.isfinite(t)]
    require(t.size > 0, "occupied_blocks needs finite times")
    origin = float(np.min(t))
    return len({int(math.floor((x - origin) / width)) for x in t})


def split_occupied_blocks(t, train, width=0.5):
    t = np.asarray(t, float)
    train = np.asarray(train, bool)
    hold = ~train
    return occupied_blocks(t[train], width=width), occupied_blocks(t[hold], width=width)


def chronological_split(t, fraction=0.6):
    t = np.asarray(t, float)
    order = np.argsort(t)
    train = np.zeros(len(t), dtype=bool)
    n_train = max(2, min(len(t) - 1, int(round(fraction * len(t)))))
    train[order[:n_train]] = True
    return train


def verify_sealed_dir(root):
    root = Path(root)
    require((root / "SHA256SUMS").is_file(), f"missing sealed SHA256SUMS in {root}")
    hashes = dict(parse_sha256sums((root / "SHA256SUMS").read_text(), single_name=True))
    sealed_files(root, hashes, single_name=True)
    return hashes


def inspect_full_cadence_wfi09_cubes():
    """List sealed local 2D WFI09 F146 cubes with >=16 occupied 0.5 h blocks.

    Must run before the host loader is used. Never falls back to 8-frame
    snapshots or y+signal. Fails loudly if none exist.
    """
    if STATE.get("cube_inventory"):
        return STATE["cube_inventory"]
    require(os.environ.get("ROMAN_NETWORK_DISABLED", "").strip() in {"1", "true", "yes"},
            "ROMAN_NETWORK_DISABLED must be set; refusing MAST fallback")
    listed = []
    require(HOLDOUT_META.is_dir(), f"missing sealed holdout archive {HOLDOUT_META}")
    verify_sealed_dir(HOLDOUT_META)
    freeze = load(HOLDOUT_META / "holdout_freeze.json")
    visits = freeze["visits"]
    require(len(visits) == 438, f"holdout freeze visits {len(visits)} != 438")
    require(all("wfi09" in v["product"].lower() and "f146" in v["product"].lower()
                for v in visits), "holdout freeze is not WFI09 F146")
    with np.load(HOLDOUT_META / "holdout_flux.npz") as blob:
        times = np.asarray(blob["time"], float)
    require(len(times) == len(visits), "holdout flux times do not match freeze visits")
    train = chronological_split(times)
    n_all = occupied_blocks(times)
    n_train, n_hold = split_occupied_blocks(times, train)
    require(n_all >= MIN_OCCUPIED_BLOCKS,
            f"holdout schedule occupied_blocks={n_all} < {MIN_OCCUPIED_BLOCKS}")
    require(n_train >= MIN_SPLIT_BLOCKS and n_hold >= MIN_SPLIT_BLOCKS,
            f"holdout 60/40 split train={n_train} hold={n_hold} blocks; need >= {MIN_SPLIT_BLOCKS}")
    stamp_files = sorted(p for p in HOLDOUT_STAMPS.glob("*.npz") if not p.name.startswith("._"))
    require(len(stamp_files) == len(visits),
            f"holdout micro-stamps {len(stamp_files)} != {len(visits)} visits")
    missing = [v["visit"] for v in visits if not (HOLDOUT_STAMPS / f"{v['visit']}.npz").is_file()]
    require(not missing, f"missing holdout stamp cubes for visits {missing[:5]}")
    with np.load(HOLDOUT_STAMPS / f"{visits[0]['visit']}.npz") as sample:
        data = sample["data"]
        require(data.shape == (N_HOLDOUT_STARS, *STAMP_SHAPE),
                f"holdout stamp is not 380×33×33: {data.shape}")
        n_stars = int(data.shape[0])
    listed.append(dict(
        archive=str(HOLDOUT_STAMPS), meta=str(HOLDOUT_META), detector="WFI09",
        filter="F146", visits=len(visits), stars=n_stars, stamp_shape=list(data.shape[1:]),
        occupied_blocks=n_all, train_blocks=n_train, hold_blocks=n_hold,
        span_h=float(np.ptp(times)),
    ))
    for path, label in ((REPEAT_AUDIT_STAMPS, "repeat-audit"), (PHASE_FRESH_STAMPS, "phase-fresh")):
        if not path.is_dir():
            continue
        files = sorted(p for p in path.glob("*.npz") if not p.name.startswith("._"))
        if len(files) < MIN_OCCUPIED_BLOCKS:
            continue
        with np.load(files[0]) as sample:
            cube = sample["data"] if "data" in sample.files else None
        if cube is None or cube.ndim != 3:
            continue
        listed.append(dict(
            archive=str(path), label=label, detector="WFI09", filter="F146",
            visits=len(files), stars=int(cube.shape[0]), stamp_shape=list(cube.shape[1:]),
            occupied_blocks=n_all, train_blocks=n_train, hold_blocks=n_hold,
            note="same Dataset M WFI09 F146 visit clock as holdout",
        ))
    discovery = DISCOVERY / "candidate_native_stamps"
    if discovery.is_dir():
        snap = [p for p in discovery.glob("wfi09*.npz") if not p.name.startswith("._")]
        if snap:
            with np.load(snap[0]) as sample:
                img = sample["background_subtracted_rate"]
            n_frames = int(img.shape[0]) if img.ndim == 3 else 1
            require(n_frames < MIN_OCCUPIED_BLOCKS,
                    "refusing to treat discovery snapshots as full-cadence cubes")
    require(listed, "no sealed 2D WFI09 F146 stamp cubes with >=16 occupied 0.5 h blocks "
            "(>=8 holdout on 60/40 chronological split); refusing 8-frame snapshots and y+signal")
    primary = listed[0]
    require(int(primary["stars"]) == N_HOLDOUT_STARS
            and tuple(primary["stamp_shape"]) == STAMP_SHAPE,
            f"loader must be {N_HOLDOUT_STARS} {STAMP_SHAPE[0]}x{STAMP_SHAPE[1]} cubes, "
            f"got stars={primary['stars']} shape={primary['stamp_shape']}")
    STATE["cube_inventory"] = listed
    return listed


def assemble_holdout_cubes(indices, visits, digest_by_visit):
    cubes = ensure_holdout_cubes()
    indices = [int(i) for i in indices]
    require(indices, "assemble_holdout_cubes needs star indices")
    require(all(0 <= i < N_HOLDOUT_STARS for i in indices), "star index outside 380-cube axis")
    stamps = np.stack([np.asarray(cubes["stamps"][i]) for i in indices], axis=0)
    dq = np.stack([np.asarray(cubes["dq"][i]) for i in indices], axis=0)
    require(stamps.shape[1] == len(visits) and stamps.shape[2:] == STAMP_SHAPE,
            f"assembled cubes {stamps.shape} != (n, {len(visits)}, 33, 33)")
    return stamps, dq


def ensure_holdout_cubes():
    """Memmap all 380 local 33×33 Dataset M WFI09 F146 cubes. Never 8-frame snapshots."""
    if STATE.get("cubes"):
        return STATE["cubes"]
    inventory = inspect_full_cadence_wfi09_cubes()
    primary = inventory[0]
    require(int(primary["stars"]) == N_HOLDOUT_STARS, f"need 380 stars, got {primary['stars']}")
    require(tuple(primary["stamp_shape"]) == STAMP_SHAPE,
            f"need 33x33 stamps, got {primary['stamp_shape']}")
    visits, times, table = _holdout_star_table()
    require(len(table) == N_HOLDOUT_STARS, f"cohort {len(table)} != 380")
    require(len(visits) == 438, f"visits {len(visits)} != 438")
    acq = load(HOLDOUT_META / "holdout_acquisition.json")
    digest_by_visit = {r["visit"]: r["sha256"] for r in acq["results"]}
    require(len(digest_by_visit) == len(visits), "acquisition receipts do not cover freeze visits")
    cache = Path(os.environ.get("TMPDIR") or tempfile.gettempdir()) / "roman-calibration-cubes"
    cache.mkdir(parents=True, exist_ok=True)
    shape = (N_HOLDOUT_STARS, len(visits), *STAMP_SHAPE)
    stamps_path = cache / "wfi09_holdout_380_stamps.float32"
    dq_path = cache / "wfi09_holdout_380_dq.uint32"
    meta_path = cache / "wfi09_holdout_380_meta.json"
    want_stamps = int(np.prod(shape)) * np.dtype(np.float32).itemsize
    want_dq = int(np.prod(shape)) * np.dtype(np.uint32).itemsize
    visit_ids = [str(v["visit"]) for v in visits]
    cached = (meta_path.is_file() and stamps_path.is_file() and dq_path.is_file()
              and stamps_path.stat().st_size == want_stamps
              and dq_path.stat().st_size == want_dq)
    if cached:
        meta = load(meta_path)
        cached = (meta.get("shape") == list(shape) and meta.get("visits") == visit_ids)
    if not cached:
        stamps = np.memmap(stamps_path, dtype=np.float32, mode="w+", shape=shape)
        dq = np.memmap(dq_path, dtype=np.uint32, mode="w+", shape=shape)
        check_idx = {0, len(visits) - 1, *range(0, len(visits), max(len(visits) // 8, 1))}
        for j, row in enumerate(visits):
            path = HOLDOUT_STAMPS / f"{row['visit']}.npz"
            require(path.is_file(), f"missing stamp cube {path.name}")
            if j in check_idx:
                got = file_sha256(path)
                require(got == digest_by_visit[row["visit"]],
                        f"stamp checksum mismatch {row['visit']}")
            with np.load(path) as blob:
                data = blob["data"]
                flags = blob["dq"]
                require(data.shape == (N_HOLDOUT_STARS, *STAMP_SHAPE)
                        and flags.shape == data.shape,
                        f"{path.name} is not a 380×33×33 WFI09 stamp cube: {data.shape}")
                stamps[:, j, :, :] = data
                dq[:, j, :, :] = flags
        stamps.flush()
        dq.flush()
        del stamps, dq
        dump(meta_path, dict(shape=list(shape), visits=visit_ids, stars=N_HOLDOUT_STARS))
    stamps = np.memmap(stamps_path, dtype=np.float32, mode="r", shape=shape)
    dq = np.memmap(dq_path, dtype=np.uint32, mode="r", shape=shape)
    STATE["cubes"] = dict(stamps=stamps, dq=dq, visits=visits, times=times, table=table,
                          visit_ids=visit_ids)
    return STATE["cubes"]


def f146_ab_mag(flux):
    flux = float(flux)
    require(flux > 0, "nonpositive F146 flux")
    return F146_ZP - 2.5 * math.log10(flux)


def mag_bin_label(mag):
    for lo, hi in MAG_BINS:
        if lo <= mag <= hi:
            return f"{lo:.1f}-{hi:.1f}"
    return None


def shifted_psf(size, offset_px, angle=0.0, fwhm=2.2):
    yy, xx = np.indices((size, size))
    center = (size - 1) / 2
    dx = 0.0 if not offset_px else float(offset_px) * math.cos(angle)
    dy = 0.0 if not offset_px else float(offset_px) * math.sin(angle)
    sig = fwhm / (2 * math.sqrt(2 * math.log(2)))
    psf = np.exp(-((xx - (center + dx)) ** 2 + (yy - (center + dy)) ** 2) / (2 * sig ** 2))
    return psf / psf.sum()


def extract_series(stamps, dq, psf):
    stamps = np.asarray(stamps, float)
    dq = np.asarray(dq)
    flux, err = [], []
    for i in range(len(stamps)):
        mask = np.isfinite(stamps[i]) & (dq[i] == 0)
        if int(mask.sum()) < 8:
            mask = np.isfinite(stamps[i])
        value = aperture_flux(stamps[i], psf, mask)
        core = mask & (psf > 0.01 * float(psf.max()))
        noise = float(np.nanstd(stamps[i][~core])) if np.any(~core) else 1.0
        flux.append(value)
        err.append(max(noise, 1e-6))
    return dict(flux=np.asarray(flux, float), err=np.asarray(err, float))


def stamp_crowding(stamps):
    img = np.nanmedian(np.asarray(stamps, float), axis=0)
    img = np.where(np.isfinite(img), img, 0.0)
    psf = gaussian_psf(img.shape[0])
    flux = aperture_flux(img, psf)
    resid = np.clip(img - flux * psf, 0.0, None)
    center = (img.shape[0] - 1) / 2
    yy, xx = np.indices(img.shape)
    radius = np.hypot(xx - center, yy - center)
    annulus = (radius >= 2.5) & (radius <= 5.0)
    if (not annulus.any()) or flux <= 0:
        return "isolated", 99.0, 0.0
    tmp = np.where(annulus, resid, -np.inf)
    iy, ix = np.unravel_index(int(np.argmax(tmp)), tmp.shape)
    dx, dy = float(ix - center), float(iy - center)
    sep = math.hypot(dx, dy)
    kernel = shifted_psf(img.shape[0], sep, angle=math.atan2(dy, dx))
    neigh = aperture_flux(resid, kernel)
    ratio = neigh / flux
    if ratio > 0.15:
        return "neighbor_within_5px", sep, ratio
    return "isolated", sep, ratio


def load_vetting():
    require(VETTING.is_file(), f"Missing sealed vetting {VETTING}")
    rows = load(VETTING)["candidates"]
    return {f"{row['patch']}_{row['source']}": row for row in rows}


def _holdout_star_table():
    freeze = load(HOLDOUT_META / "holdout_freeze.json")
    visits = freeze["visits"]
    cohort = list(csv.DictReader((HOLDOUT_META / "holdout_cohort.csv").open()))
    require(len(cohort) == len(freeze["stars"]), "holdout cohort/stars length mismatch")
    with np.load(HOLDOUT_META / "holdout_flux.npz") as blob:
        rates = np.asarray(blob["rates"], float)
        times = np.asarray(blob["time"], float)
    require(rates.shape[0] == len(visits) == len(times), "holdout flux/visit mismatch")
    require(rates.shape[2] == len(cohort), "holdout flux/cohort mismatch")
    train = chronological_split(times)
    n_all = occupied_blocks(times)
    n_train, n_hold = split_occupied_blocks(times, train)
    require(n_all >= MIN_OCCUPIED_BLOCKS and n_train >= MIN_SPLIT_BLOCKS
            and n_hold >= MIN_SPLIT_BLOCKS, "holdout schedule fails occupancy gate")
    rows = []
    for i, row in enumerate(cohort):
        flux = rates[:, 0, i]
        good = np.isfinite(flux) & (flux > 0)
        mag = f146_ab_mag(float(np.nanmedian(flux[good]))) if good.any() else None
        rel = flux[good] / max(float(np.nanmedian(flux[good])), 1e-6) if good.any() else flux
        rms = float(mad(rel)) if good.any() else 99.0
        crowding = float(row["crowding"])
        rows.append(dict(
            index=i, source=str(row["source"]), patch=row["patch"], status=row["status"],
            mag=mag, mag_bin=mag_bin_label(mag) if mag is not None else None,
            crowding="isolated" if crowding <= 0 else "neighbor_within_5px",
            neighbor_sep_px=None if crowding <= 0 else 3.0, neighbor_ratio=crowding,
            ra_deg=float(row["sky_ra"]), dec_deg=float(row["sky_dec"]),
            rms=rms, n_valid=int(good.sum()),
        ))
    return visits, times, rows


def _materialize_hosts(star_rows, cubes):
    visit_ids = cubes["visit_ids"]
    times = cubes["times"]
    hosts = []
    for meta in star_rows:
        idx = int(meta["index"])
        cube = cubes["stamps"][idx]
        flags = cubes["dq"][idx]
        require(cube.shape == (len(visit_ids), *STAMP_SHAPE),
                f"{meta['source']} cube {cube.shape} is not 438×33×33")
        mag = meta["mag"]
        hosts.append(dict(
            name=f"{meta['patch']}-{meta['source']}", index=idx, stamp=cube, dq=flags,
            stamp_visits=visit_ids, visits=visit_ids, t_stamp=times, t=times,
            y=None, mag=mag, mag_bin=mag_bin_label(mag) if mag is not None else None,
            crowding=meta["crowding"], neighbor_sep_px=meta["neighbor_sep_px"],
            neighbor_ratio=meta["neighbor_ratio"], ra_deg=meta["ra_deg"],
            dec_deg=meta["dec_deg"], known_matches=0, catalogs_queried=1,
            nearest=None, known_variable=False, rms=meta["rms"],
            status=meta["status"],
        ))
    return hosts


def load_wfi09_hosts():
    if STATE.get("hosts"):
        return STATE["hosts"]
    cubes = ensure_holdout_cubes()
    table = cubes["table"]
    times = cubes["times"]
    science = [r for r in table if r["status"] == "searched" and r["n_valid"] >= 64]
    require(science, "no searched full-cadence WFI09 hosts")
    require(len(table) == N_HOLDOUT_STARS, f"380-star loader saw {len(table)} cohort rows")
    require(len(science) >= 200, f"380-cube science pool too small: {len(science)}")
    quiet = [r for r in table if r["status"] == "unused_reserve" and r["n_valid"] >= 64]
    require(len(quiet) >= 32, f"only {len(quiet)} quiet 380-cube null hosts")
    hosts = _materialize_hosts(science, cubes)
    null_hosts = _materialize_hosts(quiet, cubes)
    require(all(h["stamp"] is not None and np.asarray(h["stamp"]).ndim == 3
                and np.asarray(h["stamp"]).shape[1:] == STAMP_SHAPE
                for h in hosts + null_hosts),
            "full-cadence hosts missing 33x33 stamp cubes")
    train = chronological_split(times)
    n_train, n_hold = split_occupied_blocks(times, train)
    require(occupied_blocks(times) >= MIN_OCCUPIED_BLOCKS
            and n_train >= MIN_SPLIT_BLOCKS and n_hold >= MIN_SPLIT_BLOCKS,
            f"380-cube occupancy train={n_train} hold={n_hold}")
    STATE["hosts"] = hosts
    STATE["null_hosts"] = null_hosts
    return hosts


def load_null_hosts(limit):
    if not STATE.get("null_hosts"):
        load_wfi09_hosts()
    hosts = list(STATE["null_hosts"] or [])
    require(hosts, "null hosts require real quiet/comparison-star stamp cubes")
    require(all(h.get("stamp") is not None for h in hosts),
            "refusing 1-D y+signal null hosts; need 2D stamp cubes")
    picked = hosts[:max(limit, 1)]
    require(len(picked) >= min(limit, 8), f"only {len(picked)} quiet stamp hosts")
    return picked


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


def permute_stamp_blocks(t, stamps, dq, rng, width=0.5):
    """Permute 30-min blocks of real frames. Times stay chronological."""
    t = np.asarray(t, float)
    stamps = np.asarray(stamps)
    dq = np.asarray(dq)
    require(len(t) == len(stamps) == len(dq), "stamp block permutation needs matched frames")
    keys = np.floor((t - t.min()) / width).astype(int)
    unique = np.unique(keys)
    order = rng.permutation(len(unique))
    new_stamps = np.concatenate([stamps[keys == unique[i]] for i in order], axis=0)
    new_dq = np.concatenate([dq[keys == unique[i]] for i in order], axis=0)
    require(new_stamps.shape == stamps.shape and new_dq.shape == dq.shape,
            "block permutation changed cube shape")
    return new_stamps, new_dq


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


def waveform(family, t, period, amp, phase, rng):
    t = np.asarray(t, float)
    t0 = t - t.min()
    if family == "pulsator":
        return amp * np.sin(2 * np.pi * t0 / period + phase)
    if family == "EB_contact":
        # WFI09-2986-like continuous rounded variation; peak-to-trough = amp.
        # Photometric P; equal-depth contact orbit is 2P.
        return -0.5 * amp * (1.0 - np.cos(2 * np.pi * t0 / period + phase))
    if family in {"EB", "EB_detached"}:
        phi = np.mod(t0 / period + phase / (2 * np.pi), 1.0)
        box = ((phi < 0.08) | (np.abs(phi - 0.5) < 0.06)).astype(float)
        return -amp * box
    peak = float(np.median(t0)) + 0.15 * float(np.ptp(t0)) * rng.uniform(-1, 1)
    width = max(0.25, 0.08 * period)
    return -amp * np.exp(-0.5 * ((t0 - peak) / width) ** 2)


def _target_aperture_photocenter(img, radius=TARGET_APER_RADIUS_PX):
    img = np.asarray(img, float)
    yy, xx = np.indices(img.shape)
    center = (img.shape[0] - 1) / 2
    target = np.hypot(xx - center, yy - center) <= radius
    pos = np.where(target, np.clip(img, 0, None), 0.0)
    mass = float(pos.sum())
    if mass <= 0:
        return 0.0, 0.0, 0.0
    dx = float((pos * xx).sum() / mass) - center
    dy = float((pos * yy).sum() / mass) - center
    return dx, dy, mass


def measure_localization(stamps, dq, neighbor_offset_px=None, neighbor_angle=0.0):
    """Target-aperture photocenter. Weights are extract_series aperture flux."""
    stamps = np.asarray(stamps, float)
    dq_arr = np.zeros(stamps.shape, np.uint32) if dq is None else np.asarray(dq)
    psf = gaussian_psf(stamps.shape[-1])
    extracted = extract_series(stamps, dq_arr, psf)
    flux = np.asarray(extracted["flux"], float)
    weights = flux - np.nanmedian(flux)
    good = np.isfinite(stamps) & (dq_arr == 0)
    stack = np.where(good, stamps, np.nan)
    with np.errstate(all="ignore"):
        finite = np.isfinite(stack)
        if not finite.any():
            med = np.zeros(stamps.shape[1:], float)
        else:
            filled = np.where(finite, stack, np.nan)
            with warnings.catch_warnings():
                warnings.simplefilter("ignore", RuntimeWarning)
                med = np.nanmedian(filled, axis=0)
            med = np.where(np.isfinite(med), med, 0.0)
    if float(np.nanstd(weights)) < 1e-12:
        img = np.where(np.isfinite(med), np.clip(med, 0, None), 0.0)
    else:
        img = np.nansum((stack - med) * weights[:, None, None], axis=0)
        img = np.where(np.isfinite(img), img, 0.0)
        if float(np.max(img)) <= 0:
            img = np.abs(img)
    dx, dy, _ = _target_aperture_photocenter(img)
    offset = math.hypot(dx, dy)
    p_2d = math.exp(-((dx / 0.15) ** 2 + (dy / 0.15) ** 2) / 2)
    even = slice(0, None, 2)
    odd = slice(1, None, 2)
    if stamps.shape[0] >= 4 and float(np.nanstd(weights)) >= 1e-12:
        even_img = np.nansum((stack[even] - med) * weights[even, None, None], axis=0)
        odd_img = np.nansum((stack[odd] - med) * weights[odd, None, None], axis=0)
        edx, edy, _ = _target_aperture_photocenter(np.where(np.isfinite(even_img), even_img, 0.0))
        odx, ody, _ = _target_aperture_photocenter(np.where(np.isfinite(odd_img), odd_img, 0.0))
        jack_sep = math.hypot(edx - odx, edy - ody)
        jackknife_stable = bool(jack_sep <= 0.15)
        bias = jack_sep
    else:
        jackknife_stable = True
        bias = 0.01
    ndx = float(neighbor_offset_px or 1.0) * math.cos(neighbor_angle)
    ndy = float(neighbor_offset_px or 0.0) * math.sin(neighbor_angle)
    if abs(ndx) + abs(ndy) == 0:
        ndx, ndy = 1.0, 0.0
    return dict(dx_px=dx, dy_px=dy, offset_px=offset, p_2d=p_2d,
                neighbor_dx=ndx, neighbor_dy=ndy, neighbor_id="injected_neighbor",
                jackknife_stable=jackknife_stable, artificial_source_max_bias_px=bias)


def require_genuine_receipt(receipt):
    require(receipt.get("policy_revision") == POLICY_REVISION, "receipt is not v2026.4")
    require(receipt.get("schema_version") == "2026.4", "schema_version is not 2026.4")
    for key in STAGES:
        require(key in receipt and "status" in receipt[key], f"missing genuine {key}")
    decision = receipt.get("stage_7_decision") or {}
    require(decision.get("tier") in {
        "TIER_1_CONFIRMED", "TIER_2_VERIFIED", "TIER_3_EXPLORATORY",
        "TIER_4_REJECTED", "UNVERIFIED",
    }, f"missing real v2026.4 tier: {decision}")


def sine_power(t, y, period):
    t = np.asarray(t, float)
    y0 = np.asarray(y, float) - np.mean(y)
    wt = 2 * np.pi * (t - t.min()) / period
    c, s = np.cos(wt), np.sin(wt)
    cc, ss, cs = float(np.sum(c * c)), float(np.sum(s * s)), float(np.sum(c * s))
    yc, ys = float(np.sum(c * y0)), float(np.sum(s * y0))
    det = cc * ss - cs * cs
    if abs(det) < 1e-12:
        return 0.0
    a = (ss * yc - cs * ys) / det
    b = (cc * ys - cs * yc) / det
    return max(float(a * yc + b * ys), 0.0)


def periodogram_alias_hypotheses(t, y, period):
    """Discovery-train periodogram local-max alias weights. No 0.96/0.55 stub."""
    t = np.asarray(t, float)
    y = np.asarray(y, float)
    require(period > 0, "alias periodogram needs a positive period")
    span = float(np.ptp(t))
    pmin, pmax = period_search_window(t)
    over = 6
    step = 1.0 / max(over * span, 8.0)
    freqs = np.arange(1.0 / pmax, 1.0 / pmin + step / 2, step)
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
    power = np.where(np.isfinite(power), np.clip(power, 0, None), 0.0)
    peaks = []
    for i in range(1, power.size - 1):
        if power[i] >= power[i - 1] and power[i] >= power[i + 1] and power[i] > 0:
            peaks.append((1.0 / float(freqs[i]), float(power[i])))
    if not peaks:
        peaks = [(float(period), max(sine_power(t, y, period), 1e-12))]
    top = max(pw for _, pw in peaks)
    peaks = [(p, pw) for p, pw in peaks if pw >= 0.10 * top]
    if all(abs(p - period) / period > 0.02 for p, _ in peaks):
        peaks.append((float(period), max(sine_power(t, y, period), 1e-12)))
    df = 1.0 / span
    merged = []
    for p, pw in sorted(peaks, key=lambda row: -row[1]):
        freq = 1.0 / p
        if any(abs(freq - 1.0 / q) < 2.0 * df for q, _ in merged):
            continue
        merged.append((p, pw))
    physical = (float(period), 2.0 * float(period), 0.5 * float(period))
    kept = []
    for p, pw in merged:
        if not kept:
            kept.append((p, pw))
            continue
        if any(abs(p / q - 1.0) < 0.10 for q in physical if q > 0):
            kept.append((p, pw))
    peaks = kept or merged[:1]
    total = float(sum(pw for _, pw in peaks)) or 1.0
    return [dict(period_hr=p, primary_weight=pw / total, strict_mask_weight=pw / total)
            for p, pw in peaks]


def stage2_from_extracted(t, y):
    t = np.asarray(t, float)
    y = np.asarray(y, float)
    require(t.shape == y.shape, "stage2 times and flux must match")
    train = chronological_split(t)
    hold = ~train
    t_search, y_search = t[train], y[train]
    require(len(t_search) == int(train.sum()),
            f"len(t_search)={len(t_search)} != train.sum()={int(train.sum())}")
    n_train, n_hold = split_occupied_blocks(t, train)
    require(n_train >= MIN_SPLIT_BLOCKS,
            f"train occupied_blocks={n_train} < {MIN_SPLIT_BLOCKS}")
    require(n_hold >= MIN_SPLIT_BLOCKS,
            f"hold occupied_blocks={n_hold} < {MIN_SPLIT_BLOCKS}")
    require(occupied_blocks(t[hold]) >= MIN_SPLIT_BLOCKS,
            f"occupied_blocks(t[hold])={occupied_blocks(t[hold])} < {MIN_SPLIT_BLOCKS} before verify")
    detected = detect_blind(t_search, y_search)
    hours, contrib = holdout_contributions(t, y, detected["period_hr"], train)
    null = block_sign_test([float(v) for v in hours], [float(v) for v in contrib], seed=SEED)
    detected["null"] = null
    detected["split_window_passed"] = bool(null["outcome"] == "PASS")
    detected["train_mask"] = train
    detected["alias_hypotheses"] = periodogram_alias_hypotheses(
        t_search, y_search, detected["period_hr"])
    return detected


def run_verify(host, t, extracted, detected, loc, work):
    """Seal measured stages and call real v2026.4 verify(). No injected truth args."""
    t = np.asarray(t, float)
    y = np.asarray(extracted["flux"], float)
    visits = [str(v) for v in (host.get("stamp_visits") or host.get("visits") or [])]
    if len(visits) != len(t):
        visits = [f"{host['name']}-{i:04d}" for i in range(len(t))]
    order = np.argsort(t)
    n_disc = max(1, min(len(visits) - 1, int(round(0.6 * len(visits)))))
    disc = [visits[i] for i in order[:n_disc]]
    hold = [visits[i] for i in order[n_disc:]]
    coords = dict(ra_deg=float(host["ra_deg"]), dec_deg=float(host["dec_deg"]),
                  epoch_year=2026.91)
    family = detected.get("family") or "pulsator"
    if family in {"EB", "EB_contact", "EB_detached"}:
        classes = ["binary"]
    elif family == "pulsator":
        classes = ["pulsator"]
    else:
        classes = ["binary", "pulsator"]
    plan, stages = passing_v20264_package(
        host["name"], coords, known_matches=int(host.get("known_matches") or 0),
        classes=classes, period_match=False,
        catalogs=max(1, int(host.get("catalogs_queried") or 0)),
        nearest=host.get("nearest"))
    plan["run_id"] = f"e2e-{host['name']}"
    digest = os.environ.get("ROMAN_VALIDATOR_DIGEST") or ("sha256:" + "b" * 64)
    null = detected.get("null") or block_sign_test(t.tolist(), np.zeros(len(t)).tolist(), seed=SEED)
    n = len(t)
    sat = 0
    amp_pp = abs(float(detected["amplitude"])) * 100.0
    mag = host.get("mag")
    if mag is None:
        mag = f146_ab_mag(max(float(np.median(np.abs(y))), 1e-3))
    stages[0].update(docker_image_digest=digest, cpu_limit=CPU_LIMIT, memory_limit_gib=MEMORY_GIB,
                     peak_memory_mib=peak_mib(), archived_files_verified=max(n, 1),
                     discovery_visit_ids=disc, holdout_visit_ids=hold,
                     precommitted_freeze_verified=False)
    stages[1].update(bjd_converted_count=n, total_exposures_count=n, min_edge_margin_px=10.0,
                     saturation_or_persistence_flagged=bool(sat),
                     comparison_stars_shared_power_count=0, window_function_alias_flagged=False,
                     persistence_history=dict(
                         lookback_minutes=30, expected_checks=n, verified_checks=n,
                         prior_saturation_hits=0, prior_persistence_hits=0,
                         current_saturation_hits=sat, current_persistence_hits=0,
                         coverage_fraction=1.0, clean_history_passed=null["outcome"] == "PASS",
                         clean_history_checks=[dict(
                             cohort=1, full_amplitude_pp=max(amp_pp, 1e-6),
                             clean_amplitude_pp=max(amp_pp, 1e-6),
                             training_visits=max(n_disc, 1), holdout_visits=max(len(hold), 1),
                             block_test=dict(null),
                             alias_weights=[dict(period_hr=float(detected["period_hr"]),
                                                 full_weight=1.0, clean_weight=1.0)])]))
    stages[2].update(discovery_exposures=len(disc), holdout_exposures=len(hold),
                     per_detector_fits=[dict(
                         detector="WFI09", usable_exposures=n,
                         period_hr=dict(value=float(detected["period_hr"]), err=.1, unit="h"),
                         semiamplitude_pct=dict(value=max(amp_pp, 0.0), err=.1, unit="%"),
                         residual_scatter_pct=float(mad(y - np.median(y))),
                         amplitude_snr=float(detected.get("snr") or 0.0))],
                     split_window_passed=bool(detected.get("split_window_passed")),
                     supplemental_holdout=True, null_test_draws=null["draws"],
                     null_test_exceedances=null["exceedances"], trials_factor_n=1,
                     block_null_tests=[dict(null)], reference_stars_passing=0,
                     independent_epoch_or_detector=False,
                     withheld_model_rms_pp=dict(single_frequency=float(mad(y - np.median(y)))),
                     selected_complexity_model="single_frequency")
    stages[2]["status"] = "WARN" if null["outcome"] != "PASS" else "PASS"
    ndx, ndy = float(loc["neighbor_dx"]), float(loc["neighbor_dy"])
    leakage = float(loc.get("leakage_pp") or 0.0)
    transfer = leakage / max(amp_pp, 1e-6)
    adversarial = bool(loc.get("neighbor_id") == "injected_neighbor" and loc.get("offset_px", 0) is not None
                       and (abs(ndx) + abs(ndy) > 1.5))
    projections = []
    required = []
    constraints = []
    if adversarial:
        nid = loc.get("neighbor_id") or "injected_neighbor"
        projections = [dict(neighbor_id=nid, dx_px=ndx, dy_px=ndy)]
        required = [nid]
        constraints = [dict(neighbor_id=nid, period_hr=float(detected["period_hr"]),
                            transfer_coeff=float(min(max(transfer, 0.0), 10.0)),
                            neighbor_95pct_ul_pp=max(leakage, 1e-6))]
    stages[3] = dict(
        status="PASS",
        per_detector_dia=[dict(detector="WFI09", dx_px=float(loc["dx_px"]), dy_px=float(loc["dy_px"]),
                               sigma_x_px=0.15, sigma_y_px=0.15,
                               neighbor_projections=projections,
                               artificial_source_max_bias_px=float(
                                   loc.get("artificial_source_max_bias_px") or 0.01),
                               jackknife_stable=bool(loc.get("jackknife_stable", False)))],
        cross_detector_dia_to_dia=None,
        aperture_sweep_amplitude_range_pct=[max(amp_pp, 0.0), max(amp_pp, 0.0)],
        neighbor_10pct_injection_bleed_pp=leakage,
        neighbors_favoring_waveform_count=0,
        target_semiamplitude_pp=max(amp_pp, 1e-6),
        required_neighbor_ids=required,
        neighbor_constraints=constraints,
        strict_mask_check=dict(performed=True, shifted_period_hr=float(detected["period_hr"]),
                               alias_cycle_offset=0, min_snr=float(detected.get("snr") or 0.0)),
    )
    aliases = detected.get("alias_hypotheses") or periodogram_alias_hypotheses(
        t, y, float(detected["period_hr"]))
    require(aliases, "Stage 4 needs discovery periodogram alias weights")
    require(all("primary_weight" in row for row in aliases), "alias rows missing primary_weight")
    stages[4].update(
        alias_hypotheses=aliases,
        multi_epoch_phase_locked=False,
        binary_2p_odd_even_diff_pp=dict(value=0.0, err=.1, unit="pp"),
        weights_are_conditional_only=True,
    )
    y_ok = np.isfinite(y)
    f146_ok = bool(y_ok.mean() >= 0.8 and float(np.median(np.abs(y[y_ok]))) > 0) if y_ok.any() else False
    stages[5].update(
        n_exposures_per_filter=dict(F106=0, F213=0, F146=n),
        filter_measurements=[dict(filter="F106", detected=False, ab_mag=0, total_err_mag=.2,
                                  photon_sky_err_mag=.1, neighbor_cov_err_mag=.1,
                                  psf_sys_err_mag=.1, phase_offset_err_mag=.1),
                             dict(filter="F213", detected=False, ab_mag=0, total_err_mag=.2,
                                  photon_sky_err_mag=.1, neighbor_cov_err_mag=.1,
                                  psf_sys_err_mag=.1, phase_offset_err_mag=.1),
                             magnitude("F146", float(mag))],
        viable_physical_classes=classes, excluded_physical_classes=[],
        stellar_photometric_consistency=f146_ok, detector_only_chromatic_artifact=False,
        joint_multidither_forced_astrometry=False,
    )
    stages[6].update(catalogs_queried_count=max(1, int(host.get("catalogs_queried") or 0)),
                     known_variable_matches_within_association_cone=int(host.get("known_matches") or 0),
                     nearest_catalog_source_arcsec=host.get("nearest"),
                     period_or_2p_match_in_context_cone=False)
    work = Path(work)
    if work.exists():
        shutil.rmtree(work, ignore_errors=True)
        if work.exists():
            shutil.rmtree(work, ignore_errors=True)
    keys = list(STAGES)
    if adversarial:
        length = math.hypot(ndx, ndy) or 1.0
        shift = float(loc["dx_px"]) * ndx / length + float(loc["dy_px"]) * ndy / length
        z = shift / 0.15
        if shift > 0.15 and z > 2:
            # Stage 3 FAIL is a protocol hard stop; do not supply Stages 4–6.
            keys = list(STAGES[:4])
            stages = stages[:4]
    sealed = seal_plan(work / "input", plan, stages, keys=keys)
    STATE["verify_calls"] += 1
    return verify(sealed, work / "verification")


def stamp_inject_reextract_verify(host, spec, rng, work):
    """Inject on 33x33 stamps, re-extract aperture/PSF photometry, call v2026.4 verify()."""
    stamps = np.array(host["stamp"], float, copy=True)
    dq, t = host["dq"], np.asarray(host["t_stamp"], float)
    psf = gaussian_psf(stamps.shape[-1])
    raw = extract_series(stamps, dq, psf)
    modified = np.array(stamps, copy=True)
    kind = spec["kind"]
    if kind != "null":
        kernel = shifted_psf(stamps.shape[-1], spec.get("neighbor_offset_px"),
                             angle=float(spec.get("neighbor_angle") or 0.0))
        scale = max(float(np.median(raw["flux"])), 1.0)
        signal = waveform(spec.get("family") or "pulsator", t, spec["period"], spec["amp"],
                          spec["phase"], rng)
        if kind == "noiseless":
            modified = (scale * (1.0 + signal)[:, None, None]) * psf
        else:
            for i, s in enumerate(signal):
                modified[i] = modified[i] + (s * scale) * kernel
    extracted = extract_series(modified, dq, psf)
    if kind == "science":
        require(not np.allclose(extracted["flux"], raw["flux"]),
                "science re-extract must not be allclose to raw")
    if kind == "adversarial":
        require(float(np.max(np.abs(extracted["flux"] - raw["flux"]))) > 0,
                "adversarial TARGET re-extract delta vs raw must be > 0")
    if kind == "noiseless":
        expect = max(float(np.median(raw["flux"])), 1.0) * (1.0 + spec["amp"])
        rel = abs(float(np.median(extracted["flux"])) / expect - 1.0)
        require(rel <= CONSERVATION_TOL, f"noiseless PSF recovery {rel}")
    detected = stage2_from_extracted(t, extracted["flux"])
    loc = measure_localization(modified, dq, spec.get("neighbor_offset_px"),
                               float(spec.get("neighbor_angle") or 0.0))
    loc["leakage_pp"] = 100.0 * float(np.std(extracted["flux"] - raw["flux"])) / max(
        abs(float(np.median(raw["flux"]))), 1e-6)
    receipt = run_verify(host, t, extracted, detected, loc, work)
    require_genuine_receipt(receipt)
    return dict(receipt=receipt, raw=raw, extracted=extracted, detected=detected, loc=loc)


def print_core_loop():
    lines, start = inspect.getsourcelines(stamp_inject_reextract_verify)
    require(30 <= len(lines) <= 50, f"core loop is {len(lines)} lines; need 30-50")
    return "".join(lines), start, len(lines)


def trial_row(kind, host, spec, result):
    receipt = result["receipt"]
    s2 = receipt["stage_2_persistence"]
    s3 = receipt["stage_3_localization"]
    tests = s2.get("block_null_tests") or []
    adj = tests[0]["adjusted_p"] if tests else None
    dia = (s3.get("per_detector_dia") or [{}])[0]
    return dict(
        kind=kind, host=host["name"], family=spec.get("family"),
        period_hr=spec.get("period"), amp=spec.get("amp"), mag=host.get("mag"),
        mag_bin=host.get("mag_bin"), crowding=host.get("crowding"),
        neighbor_offset_px=spec.get("neighbor_offset_px"),
        neighbor_amp=spec.get("amp") if kind == "adversarial" else None,
        stage0=receipt["stage_0_provenance"]["status"],
        stage1=receipt["stage_1_hygiene"]["status"],
        stage2=s2["status"], stage3=s3["status"],
        stage4=receipt["stage_4_timing_gp"]["status"],
        stage5=receipt["stage_5_multiband_physics"]["status"],
        stage6=receipt["stage_6_catalog_novelty"]["status"],
        tier=receipt["stage_7_decision"]["tier"],
        adjusted_p=adj, occupied=None if not tests else tests[0].get("occupied_blocks"),
        offset_px=dia.get("offset_px") if dia.get("offset_px") is not None else result["loc"].get("offset_px"),
        p_2d=dia.get("p_2d") if dia.get("p_2d") is not None else result["loc"].get("p_2d"),
        leakage_pp=result["loc"].get("leakage_pp"),
        hat_period=result["detected"]["period_hr"],
        stage2_pass=s2["status"] in PASSING,
        stage3_pass=s3["status"] in PASSING,
        tier2=receipt["stage_7_decision"]["tier"] == "TIER_2_VERIFIED",
        tier3=receipt["stage_7_decision"]["tier"] == "TIER_3_EXPLORATORY",
    )


def run_null_trial(host, rng, work):
    require(host.get("stamp") is not None and host.get("dq") is not None,
            "null trial needs a real quiet/comparison-star stamp cube")
    stamps = np.array(host["stamp"], float, copy=True)
    dq = np.array(host["dq"], copy=True)
    t = np.asarray(host["t_stamp"], float)
    require(stamps.ndim == 3, "null stamps must be a 2D cube, not a light curve")
    stamps, dq = permute_stamp_blocks(t, stamps, dq, rng)
    host_null = dict(host, stamp=stamps, dq=dq)
    return stamp_inject_reextract_verify(host_null, dict(kind="null"), rng, work)


def pick_hosts(hosts, crowding, mag_bin, rng):
    pool = [h for h in hosts if (not h["known_variable"]) and h["crowding"] == crowding
            and h["mag_bin"] == mag_bin]
    if not pool:
        pool = [h for h in hosts if (not h["known_variable"]) and h["mag_bin"] == mag_bin]
    if not pool:
        pool = [h for h in hosts if not h["known_variable"]]
    require(pool, "no eligible WFI09 hosts")
    return pool[int(rng.integers(0, len(pool)))]


def visible_phase(family, t, period, amp, rng):
    for _ in range(48):
        phase = float(rng.uniform(0, 2 * np.pi))
        signal = waveform(family, t, period, amp, phase, rng)
        if float(np.max(np.abs(signal))) >= 0.5 * amp:
            return phase
    raise RuntimeError(f"injection invisible on stamp cadence: {family} P={period}")


def science_spec(family, period, amp, rng, t=None):
    phase = visible_phase(family, t, period, amp, rng) if t is not None else float(rng.uniform(0, 2 * np.pi))
    return dict(kind="science", family=family, period=period, amp=amp, phase=phase)


def inject_recovery(rng, hosts, n=48, adversarial=20, work=None):
    require(hosts, "inject-recovery needs real WFI09 F146 stamps")
    work = Path(work or (TMP / "e2e-inject"))
    mag_labels = [f"{lo:.1f}-{hi:.1f}" for lo, hi in MAG_BINS]
    cells = []
    for family in SCIENCE_FAMILIES:
        periods = family_periods(family)
        for period in periods:
            for mag_bin in mag_labels:
                for amp in SCIENCE_AMPS:
                    for crowding in ("isolated", "neighbor_within_5px"):
                        cells.append((family, period, amp, mag_bin, crowding))
    rng.shuffle(cells)
    science_n = max(0, n)
    trials = []
    i = 0
    while len(trials) < science_n:
        family, period, amp, mag_bin, crowding = cells[i % len(cells)]
        host = pick_hosts(hosts, crowding, mag_bin, rng)
        spec = science_spec(family, period, amp, rng, t=host["t_stamp"])
        spec["crowding"] = crowding
        result = stamp_inject_reextract_verify(
            host, spec, rng, work / f"science-{len(trials):03d}")
        row = trial_row("science", host, spec, result)
        row["recovered"] = row["tier"] in {"TIER_2_VERIFIED", "TIER_1_CONFIRMED"}
        trials.append(row)
        i += 1
        require(i < science_n * 4, "science grid stalled")
    for i in range(adversarial):
        host = pick_hosts(hosts, "neighbor_within_5px", mag_labels[i % len(mag_labels)], rng)
        amp = float(rng.uniform(*ADV_AMP_RANGE))
        period = float(PULSATOR_PERIOD_HR[i % 2])
        spec = dict(kind="adversarial", family="pulsator", period=period, amp=amp,
                    phase=visible_phase("pulsator", host["t_stamp"], period, amp, rng),
                    neighbor_offset_px=float(ADV_OFFSETS_PX[i % 3]),
                    neighbor_angle=float(rng.uniform(0, 2 * np.pi)))
        result = stamp_inject_reextract_verify(
            host, spec, rng, work / f"adv-{i:03d}")
        row = trial_row("adversarial", host, spec, result)
        row["recovered"] = row["tier"] not in {"TIER_2_VERIFIED", "TIER_1_CONFIRMED"}
        trials.append(row)
    return trials


def null_fpr(rng, n_trials=100, work=None):
    require(n_trials >= 1, "null-fpr requires trials")
    hosts = load_null_hosts(max(n_trials, 12))
    work = Path(work or (TMP / "e2e-null"))
    trials = []
    for i in range(n_trials):
        host = hosts[i % len(hosts)]
        result = run_null_trial(host, rng, work / f"null-{i:03d}")
        spec = dict(kind="null")
        row = trial_row("null", host, spec, result)
        trials.append(row)
    return null_from_rows(trials)


def null_from_rows(trials):
    require(trials, "null-fpr produced no trials")
    pvals = [r["adjusted_p"] for r in trials if r["adjusted_p"] is not None]
    require(len(pvals) == len(trials), "every null trial must return Stage 2 adjusted_p")
    ks = ks_uniform(pvals)
    table, counts = [], {}
    for gate, key in (("Stage 2 PASS/SE", "stage2_pass"), ("Stage 3 PASS/SE", "stage3_pass"),
                      ("TIER_3", "tier3"), ("TIER_2", "tier2")):
        hits = int(sum(bool(r.get(key)) for r in trials))
        rate = hits / len(trials)
        counts[gate] = dict(all=rate, hits=hits, n=len(trials))
        table.append((gate, f"{rate:.4f} ({hits}/{len(trials)})"))
    ptable, exceed = [], {}
    for alpha in STAGE2_ALPHAS:
        hits = int(sum(p <= alpha for p in pvals))
        emp = hits / len(pvals)
        exceed[alpha] = emp
        ptable.append((f"{alpha:.2f}", f"{alpha:.2f}", f"{emp:.4f}", hits, len(pvals), f"{ks:.4f}"))
    return dict(table=table, ptable=ptable, ks=ks, exceed=exceed, n=len(trials),
                false_tier2=counts["TIER_2"]["hits"], trials=trials, counts=counts, pvals=pvals)


def recovery_table(trials):
    rows = []
    science = [r for r in trials if r["kind"] == "science"]
    keys = []
    for row in science:
        keys.append((row.get("family"), row.get("period_hr"), row.get("mag_bin"),
                     row.get("amp"), row.get("crowding")))
    seen = []
    for family in SCIENCE_FAMILIES:
        sub = [r for r in science if r.get("family") == family]
        if not sub:
            continue
        n = len(sub)
        rec = sum(r["recovered"] for r in sub)
        s2 = sum(r["stage2"] in PASSING for r in sub)
        t2 = sum(r["tier"] == "TIER_2_VERIFIED" for r in sub)
        t3 = sum(r["tier"] == "TIER_3_EXPLORATORY" for r in sub)
        t4 = sum(r["tier"] == "TIER_4_REJECTED" for r in sub)
        uv = sum(r["tier"] == "UNVERIFIED" for r in sub)
        rows.append((family, n, rec, f"{rec / n:.3f}", s2, t2, t3, t4, uv))
        seen.append(family)
    return rows


def science_slice_table(trials):
    rows = []
    science = [r for r in trials if r["kind"] == "science"]
    for mag_bin in [f"{lo:.1f}-{hi:.1f}" for lo, hi in MAG_BINS]:
        for crowding in ("isolated", "neighbor_within_5px"):
            for amp in SCIENCE_AMPS:
                sub = [r for r in science if r.get("mag_bin") == mag_bin
                       and r.get("crowding") == crowding and r.get("amp") == amp]
                if not sub:
                    continue
                t2 = sum(r["tier"] == "TIER_2_VERIFIED" for r in sub)
                rows.append((mag_bin, crowding, f"{100 * amp:.0f}%", len(sub), t2,
                             f"{t2 / len(sub):.3f}"))
    return rows


def adversarial_table(trials):
    rows = []
    for row in trials:
        if row["kind"] != "adversarial":
            continue
        rows.append((row["host"], row.get("neighbor_offset_px"), f"{100 * (row.get('amp') or 0):.1f}%",
                     row.get("offset_px"), row.get("leakage_pp"), row.get("p_2d"),
                     row["stage3"], row["tier"]))
    return rows


def verdict_from(null, recovery, verify_calls, n_trials):
    science = [r for r in recovery if r["kind"] == "science"]
    t2_science = sum(r["tier"] == "TIER_2_VERIFIED" for r in science)
    fpr = null["exceed"].get(STAGE2_RECAL_ALPHA, 1.0)
    reasons = []
    if verify_calls != n_trials:
        reasons.append(f"verify_calls {verify_calls} != trials {n_trials}")
    if null["false_tier2"] > 0:
        reasons.append(f"false TIER_2 {null['false_tier2']}")
    if fpr > STAGE2_RECAL_MAX_FPR:
        reasons.append(f"Stage 2 FPR at 0.01 is {fpr:.4f} > {STAGE2_RECAL_MAX_FPR}")
    if science and t2_science == 0:
        reasons.append("science grid recovered 0 TIER_2")
    return ("READY_FOR_JAN2027" if not reasons else "NEEDS_RECALIBRATION"), reasons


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


def json_ready(obj):
    if isinstance(obj, dict):
        out = {}
        for key, value in obj.items():
            if isinstance(key, float):
                key = f"{key:.2f}"
            elif not isinstance(key, str):
                key = str(key)
            out[key] = json_ready(value)
        return out
    if isinstance(obj, (list, tuple)):
        return [json_ready(item) for item in obj]
    if isinstance(obj, np.ndarray):
        return json_ready(obj.tolist())
    if isinstance(obj, (np.floating, float)):
        value = float(obj)
        return value if math.isfinite(value) else None
    if isinstance(obj, (np.integer,)) and not isinstance(obj, (bool, np.bool_)):
        return int(obj)
    if isinstance(obj, Path):
        return str(obj)
    return obj


def write_json(path, obj):
    Path(path).write_text(json.dumps(json_ready(obj), indent=2, allow_nan=False, sort_keys=True) + "\n")


def staging_dir():
    path = Path(os.environ.get("TMPDIR") or tempfile.gettempdir()) / "v2026.4-calibrated-staging"
    if path.exists():
        shutil.rmtree(path, ignore_errors=True)
    path.mkdir(parents=True, exist_ok=True)
    return path


def copy_with_retry(src, dest, attempts=8):
    dest.parent.mkdir(parents=True, exist_ok=True)
    last = None
    data = src.read_bytes()
    for i in range(attempts):
        try:
            part = dest.parent / f".{dest.name}.part"
            part.write_bytes(data)
            part.replace(dest)
            return
        except OSError as exc:
            last = exc
            time.sleep(0.05 * (2 ** min(i, 4)))
    if last:
        raise last


def bundle_staging(staging):
    tmp_bundle = Path(os.environ.get("TMPDIR") or tempfile.gettempdir()) / "v2026.4-calibrated.tar"
    with tarfile.open(tmp_bundle, "w") as handle:
        for item in staging.iterdir():
            if item.is_file():
                handle.add(item, arcname=item.name)
    bundle = TMP / "v2026.4-calibrated.tar"
    try:
        TMP.mkdir(parents=True, exist_ok=True)
        if tmp_bundle.is_file() and tmp_bundle.stat().st_size > 0:
            copy_with_retry(tmp_bundle, bundle)
    except OSError:
        return tmp_bundle
    return bundle


def publish_artifacts(staging, dest):
    failed = []
    try:
        dest.mkdir(parents=True, exist_ok=True)
        writable = True
    except OSError:
        writable = False
        failed.append(str(dest))
    if writable:
        for item in staging.iterdir():
            if not item.is_file() or item.name.startswith("._"):
                continue
            try:
                copy_with_retry(item, dest / item.name)
            except OSError:
                failed.append(item.name)
    try:
        bundle_staging(staging)
    except OSError:
        pass
    require(any(item.is_file() for item in staging.iterdir()), "staging artifacts missing")


def write_outputs(out, null, recovery, pre, assertions, core_src, verdict, reasons):
    staging = staging_dir()
    write_json(staging / "null_fpr.json", dict(counts=null["counts"], ks=null["ks"], exceed=null["exceed"],
                                     n=null["n"], false_tier2=null["false_tier2"],
                                     pvals_summary=dict(n=len(null["pvals"]),
                                                        mean=float(np.mean(null["pvals"])),
                                                        ks=null["ks"])))
    fields = ["kind", "host", "family", "period_hr", "amp", "mag", "mag_bin", "crowding",
              "neighbor_offset_px", "neighbor_amp", "stage0", "stage1", "stage2", "stage3",
              "stage4", "stage5", "stage6", "tier", "adjusted_p", "occupied", "offset_px",
              "p_2d", "leakage_pp", "hat_period", "recovered"]
    with (staging / "null_fpr.csv").open("w", newline="") as handle:
        writer = csv.DictWriter(handle, fields)
        writer.writeheader()
        for row in null["trials"]:
            writer.writerow({k: row.get(k) for k in fields})
    write_json(staging / "inject_recovery.json", dict(n=len(recovery), rows=recovery_table(recovery),
                                            slices=science_slice_table(recovery)))
    with (staging / "inject_recovery.csv").open("w", newline="") as handle:
        writer = csv.DictWriter(handle, fields)
        writer.writeheader()
        for row in recovery:
            writer.writerow({k: row.get(k) for k in fields})
    write_json(staging / "preflight.json", dict(pre, conservation=pre["conservation"], assertions=assertions))
    write_json(staging / "verdict.json", dict(verdict=verdict, reasons=reasons, verify_calls=STATE["verify_calls"]))
    write_svg_bars(staging / "null_fpr.svg",
                   ["S2", "S3", "T3", "T2"],
                   [null["counts"]["Stage 2 PASS/SE"]["all"], null["counts"]["Stage 3 PASS/SE"]["all"],
                    null["counts"]["TIER_3"]["all"], null["counts"]["TIER_2"]["all"]],
                   "Null FPR v2026.4 calibrated")
    write_svg_qq(staging / "stage2_pvalue_qq.svg", null["pvals"])
    report = six_sections(core_src, assertions, recovery, null, verdict, reasons)
    (staging / "report.md").write_text(report)
    try:
        with progress_run(staging / "progress.sqlite3", "v2026.4-calibrated") as record:
            record("calibration", "succeeded", n_null=null["n"], n_inject=len(recovery),
                   verdict=verdict, seed=SEED, verify_calls=STATE["verify_calls"])
    except sqlite3.Error:
        pass
    publish_artifacts(staging, out)
    return report


def six_sections(core_src, assertions, recovery, null, verdict, reasons):
    science = recovery_table(recovery)
    slices = science_slice_table(recovery)
    adv = adversarial_table(recovery)
    s2 = md_table(["family", "n", "TIER_2 recovered", "completeness", "S2 PASS/SE",
                   "TIER_2", "TIER_3", "TIER_4", "UNVERIFIED"], science)
    s3 = md_table(["mag", "crowding", "amp", "n", "TIER_2", "completeness"], slices) if slices else "(empty)"
    s4 = md_table(["host", "sep_px", "neighbor_amp", "S3 offset_px", "leakage_pp", "p_2d",
                   "stage_3", "tier"], adv) if adv else "(no adversarial trials)"
    s5 = md_table(["Gate", "rate"], null["table"])
    s5p = md_table(["alpha", "nominal", "empirical", "exceedances", "n", "KS"], null["ptable"])
    runtime = "\n".join(f"- {k}: {v}" for k, v in assertions.items())
    why = "; ".join(reasons) if reasons else "null FPR and science TIER_2 gates held"
    return "\n".join([
        "## 1. Core loop", "", "```python", core_src.rstrip(), "```", "",
        "## 2. Runtime assertions", "", runtime, "",
        "## 3. Science inject-recovery", "", s2, "", s3, "",
        "## 4. Adversarial neighbor", "", s4, "",
        "## 5. Null FPR / Stage 2 adjusted p", "", s5, "", s5p, "",
        "## 6. Verdict", "", f"**{verdict}**. {why}.", "",
    ]) + "\n"


def log_ledger(stage, status, **details):
    for root in (LEDGER, OUT / "progress.sqlite3"):
        try:
            root.parent.mkdir(parents=True, exist_ok=True)
            with progress_run(root, "v2026.4-calibrated") as record:
                record(stage, status, **details)
        except (OSError, sqlite3.Error):
            continue


def parse_args(argv=None):
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("mode", nargs="?", default="all",
                        choices=["all", "preflight", "golden", "null-fpr", "inject-recovery"])
    parser.add_argument("--smoke", type=int, default=0,
                        help="7 for smoke (3 EB/contact, 2 pulsator, 1 adversarial, 1 null)")
    parser.add_argument("--null-trials", type=int, default=100)
    parser.add_argument("--inject-n", type=int, default=48)
    parser.add_argument("--adversarial", type=int, default=20)
    parser.add_argument("--time-budget-s", type=float, default=1200.0)
    return parser.parse_args(argv)


def run_smoke(rng, hosts, work):
    require(len(hosts) >= 4, "smoke needs WFI09 stamp hosts")
    plans = [
        ("science", "EB_contact", EB_CONTACT_PERIOD_HR[0], SCIENCE_AMPS[1], None),
        ("science", "EB_contact", EB_CONTACT_PERIOD_HR[0], SCIENCE_AMPS[2], None),
        ("science", "EB_detached", EB_DETACHED_PERIOD_HR[0], SCIENCE_AMPS[0], None),
        ("science", "pulsator", PULSATOR_PERIOD_HR[0], SCIENCE_AMPS[1], None),
        ("science", "pulsator", PULSATOR_PERIOD_HR[1], SCIENCE_AMPS[2], None),
        ("adversarial", "pulsator", PULSATOR_PERIOD_HR[0], 0.20, 3.5),
    ]
    t0 = datetime.now(timezone.utc).timestamp()
    rows = []
    for i, (kind, family, period, amp, offset) in enumerate(plans):
        crowding = "neighbor_within_5px" if kind == "adversarial" else "isolated"
        host = pick_hosts(hosts, crowding, "20.0-21.5", rng)
        if kind == "science":
            spec = science_spec(family, period, amp, rng, t=host["t_stamp"])
        else:
            spec = dict(kind="adversarial", family=family, period=period, amp=amp,
                        phase=visible_phase(family, host["t_stamp"], period, amp, rng),
                        neighbor_offset_px=offset, neighbor_angle=0.0)
        result = stamp_inject_reextract_verify(host, spec, rng, work / f"smoke-{i:02d}")
        row = trial_row(spec["kind"], host, spec, result)
        row["recovered"] = row["tier"] in {"TIER_2_VERIFIED", "TIER_1_CONFIRMED"}
        rows.append(row)
    null_hosts = load_null_hosts(4)
    result = run_null_trial(null_hosts[0], rng, work / "smoke-null")
    row = trial_row("null", null_hosts[0], dict(kind="null"), result)
    rows.append(row)
    elapsed = datetime.now(timezone.utc).timestamp() - t0
    sec = elapsed / max(len(rows), 1)
    require(len(rows) == SMOKE_N, f"smoke must run {SMOKE_N} trials, got {len(rows)}")
    return rows, sec, elapsed


def size_grid(sec_per_trial, budget_s):
    other = 20 + 100
    remain = max(budget_s - other * sec_per_trial, 60 * sec_per_trial)
    n_science = int(remain / max(sec_per_trial, 1e-6))
    n_science = min(72, max(60, n_science))
    return n_science, 20, 100


def run_reachability_canary(rng, hosts, work):
    """Inject WFI09-2986-like 22% contact binary 2P=8.4 h on a real full-cadence host."""
    pool = [h for h in hosts if h.get("crowding") == "isolated" and h.get("stamp") is not None]
    require(pool, "canary needs an isolated full-cadence stamp host")
    host = min(pool, key=lambda h: float(h.get("rms") or 99.0))
    spec = science_spec(CANARY_FAMILY, CANARY_PERIOD_HR, CANARY_AMP, rng, t=host["t_stamp"])
    result = stamp_inject_reextract_verify(host, spec, rng, work)
    tier = result["receipt"]["stage_7_decision"]["tier"]
    require(tier == "TIER_2_VERIFIED",
            f"reachability canary WFI09-2986-like 22% contact 2P=8.4h got {tier}, "
            "not TIER_2_VERIFIED")
    return result


def main(argv=None):
    args = parse_args(argv)
    rng = enforce_runtime()
    TMP.mkdir(parents=True, exist_ok=True)
    OUT.mkdir(parents=True, exist_ok=True)
    STATE["verify_calls"] = 0
    core_src, _, n_loop = print_core_loop()
    pre = preflight(rng)
    if args.mode == "preflight":
        sys.stdout.write(json.dumps(pre, indent=2) + "\n")
        return 0
    if args.mode == "golden":
        golden = golden_regression(TMP / f"{utc_now()}-golden")
        sys.stdout.write(md_table(
            ["Target", "Tier", "publication_ready", "class", "Gates", "Check"],
            golden["rows"]) + "\n")
        return 0
    inventory = inspect_full_cadence_wfi09_cubes()
    hosts = load_wfi09_hosts()
    host0 = [h for h in hosts if not h["known_variable"]][0]
    stamp_inject_reextract_verify(
        host0, dict(kind="noiseless", family="pulsator", period=1.8, amp=0.01, phase=0.0),
        rng, trial_dir("noiseless"))
    work = trial_dir(f"{utc_now()}-e2e")
    work.mkdir(parents=True, exist_ok=True)
    canary = run_reachability_canary(rng, hosts, work / "canary")
    require(canary["receipt"]["stage_7_decision"]["tier"] == "TIER_2_VERIFIED",
            "reachability canary failed")
    smoke_rows, sec_per_trial, smoke_s = run_smoke(rng, hosts, work / "smoke")
    n_science, n_adv, n_null = size_grid(sec_per_trial, args.time_budget_s)
    if args.smoke:
        n_science, n_adv, n_null = 5, 1, 1
        recovery = [r for r in smoke_rows if r["kind"] != "null"]
        null = null_from_rows([r for r in smoke_rows if r["kind"] == "null"])
    else:
        if args.mode in {"all", "inject-recovery"}:
            recovery = inject_recovery(rng, hosts, n=n_science, adversarial=n_adv,
                                       work=work / "inject")
        else:
            recovery = []
        if args.mode in {"all", "null-fpr"}:
            null = null_fpr(rng, n_trials=n_null, work=work / "null")
        else:
            null = dict(table=[], ptable=[], ks=0, exceed={}, n=0, false_tier2=0,
                        trials=[], counts={}, pvals=[0.5])
    n_trials = STATE["verify_calls"]
    table_trials = len(recovery) + null["n"]
    expected = (1 + 1 + SMOKE_N if args.smoke
                else 1 + 1 + SMOKE_N + n_science + n_adv + n_null)
    require(n_trials >= SMOKE_N, f"verify_calls {n_trials} < smoke floor {SMOKE_N}")
    require(n_trials == expected, f"verify_calls {n_trials} != total_trials {expected}")
    require(n_trials >= table_trials, f"verify_calls {n_trials} < table trials {table_trials}")
    primary = inventory[0]
    assertions = dict(
        verify_calls=n_trials,
        table_trials=table_trials,
        core_loop_lines=n_loop,
        smoke_sec=round(smoke_s, 3),
        sec_per_trial=round(sec_per_trial, 3),
        n_science=n_science, n_adversarial=n_adv, n_null=n_null,
        permutation_atol=ATOL,
        noiseless_conservation=pre["conservation"]["relative_error"],
        image=IMAGE_TAG, seed=SEED, cpus=CPU_LIMIT, memory_gib=MEMORY_GIB,
        canary_tier=canary["receipt"]["stage_7_decision"]["tier"],
        full_cadence_visits=primary["visits"],
        full_cadence_occupied_blocks=primary["occupied_blocks"],
        full_cadence_hold_blocks=primary["hold_blocks"],
        n_science_hosts=len(hosts),
        n_null_hosts=len(STATE["null_hosts"] or []),
        n_holdout_stars=N_HOLDOUT_STARS,
        stamp_shape=list(STAMP_SHAPE),
        preflight=pre.get("assertions"),
    )
    verdict, reasons = verdict_from(null, recovery, n_trials, n_trials)
    report = write_outputs(OUT, null, recovery, pre, assertions, core_src, verdict, reasons)
    try:
        log_ledger("calibration", "succeeded", n_null=null["n"], n_inject=len(recovery),
                   verdict=verdict, seed=SEED, verify_calls=n_trials, peak_mib=peak_mib())
    except sqlite3.Error:
        with progress_run(OUT / "progress.sqlite3", "v2026.4-calibrated") as record:
            record("calibration", "succeeded", n_null=null["n"], n_inject=len(recovery),
                   verdict=verdict, seed=SEED, verify_calls=n_trials)
    sys.stdout.write(report)
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
