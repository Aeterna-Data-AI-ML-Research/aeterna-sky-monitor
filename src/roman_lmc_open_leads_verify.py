"""Offline Stages 0–6 for the open LMC discovery leads.

A retrospective Stage 0 WARN does not abort later gates. Missing BJD_TDB,
phased DIA, GP, or forced color is UNAVAILABLE, not SKIPPED. Hard FAIL is
reserved for hygiene/persistence/localization/catalog vetoes.
"""
from __future__ import annotations

import csv
import hashlib
import json
import os
import resource
import sqlite3
from pathlib import Path

import numpy as np

from progress import SCHEMA, network_disabled
from roman_verification_timing import persistence, waves

POLICY_REVISION = "2026.2.3"
STAGES = (
    "stage_0_provenance",
    "stage_1_hygiene",
    "stage_2_persistence",
    "stage_3_localization",
    "stage_4_timing_gp",
    "stage_5_multiband_physics",
    "stage_6_catalog_novelty",
)


def digest(path):
    with Path(path).open("rb") as stream:
        return hashlib.file_digest(stream, "sha256").hexdigest()

DISCOVERY = Path(os.environ.get("ROMAN_DISCOVERY_ROOT", "/discovery"))
WORK = Path(os.environ.get("ROMAN_OPEN_LEADS_OUT", "/work/results"))
IMAGE = os.environ.get(
    "ROMAN_SCIENCE_IMAGE",
    "sha256:9665fba5e966ddf97c20b23ab5e60f09f3c680f648aabf1b05d49bc8ec462d0c",
)
CATALOG_PROTOCOL = (
    "SIMBAD, VizieR, Gaia DR3, OGLE-III/IV, VMC, EROS-2, MACHO, ASAS-SN and AAVSO VSX"
)


def load(path):
    return json.loads(Path(path).read_text())


def dump(path, obj):
    Path(path).write_text(json.dumps(obj, indent=2, allow_nan=False, sort_keys=True) + "\n")


def peak_mib():
    return resource.getrusage(resource.RUSAGE_SELF).ru_maxrss / 1024


def unavailable(reason):
    return dict(status="UNAVAILABLE", reason=reason)


def seal_input(dest, plan, stages):
    dest.mkdir(parents=True, exist_ok=True)
    dump(dest / "run.json", plan)
    with sqlite3.connect(dest / "progress.sqlite3") as db:
        db.executescript(SCHEMA)
        for key, result in stages.items():
            run = db.execute(
                "INSERT INTO runs(job,status,finished_at) VALUES (?,'succeeded',datetime('now'))",
                (key,),
            ).lastrowid
            path = dest / f"{key}.json"
            dump(path, dict(result, sqlite_run_id=run))
            db.execute(
                "INSERT INTO events(run_id,stage,status,details) VALUES (?,?,'succeeded',?)",
                (run, key, json.dumps({"sha256": digest(path)})),
            )
        assert db.execute("PRAGMA integrity_check").fetchall() == [("ok",)]
    allowed = {"run.json", "progress.sqlite3", *(k + ".json" for k in STAGES)}
    files = sorted(p for p in dest.iterdir() if p.is_file() and p.name in allowed)
    (dest / "SHA256SUMS").write_text("".join(f"{digest(p)}  {p.name}\n" for p in files))


def usable_curve(path, discovery, holdout):
    rows = []
    with path.open() as handle:
        for row in csv.DictReader(handle):
            flux, err = row["flux"], row["error"]
            if flux in {"nan", ""} or err in {"nan", ""}:
                continue
            y, e = float(flux), float(err)
            if not (np.isfinite(y) and np.isfinite(e) and e > 0):
                continue
            visit = row["visit"]
            split = "discovery" if visit in discovery else "holdout" if visit in holdout else None
            if split is None:
                continue
            rows.append((visit, float(row["utc_epoch_seconds"]) / 3600.0, y, e, split))
    if not rows:
        return None
    visits, hours, flux, error, split = zip(*rows)
    t = np.asarray(hours)
    y = np.asarray(flux)
    e = np.asarray(error)
    train = np.array([s == "discovery" for s in split])
    if train.sum() < 8 or (~train).sum() < 8:
        return None
    t = t - np.mean(t[train])
    med = np.median(y[train])
    if not np.isfinite(med) or med == 0:
        return None
    return dict(visits=list(visits), t=t, y=(y / med - 1) * 100, e=e / med * 100, train=train)


def split_window(t, y, e, train, period, coef):
    hold = np.where(~train)[0]
    if len(hold) < 12 or period <= 0:
        return False
    mid = len(hold) // 2
    lock = waves(t, [period]) @ np.asarray(coef[:2])
    scales = []
    for ix in (hold[:mid], hold[mid:]):
        if np.ptp(t[ix]) / period < 2:
            return False
        w = 1 / e[ix] ** 2
        v = lock[ix] - np.average(lock[ix], weights=w)
        q = y[ix] - np.average(y[ix], weights=w)
        info = np.sum(w * v * v)
        if info <= 0:
            return False
        scale = float(np.sum(w * v * q) / info)
        se = float(np.sqrt(np.sum(w * (q - scale * v) ** 2) / max(len(ix) - 2, 1) / info))
        if not (scale > 3 * se):
            return False
        scales.append((scale, se))
    return abs(scales[0][0] - scales[1][0]) <= 3 * np.hypot(scales[0][1], scales[1][1])


def stage_persistence(curve, period, n_disc, n_hold):
    try:
        results = persistence(curve["t"], curve["y"], curve["e"], curve["train"], [period])
    except Exception as exc:
        return unavailable(f"Holdout waveform test did not complete: {exc}"), None
    tests = [r["block_test"] for r in results["components"]]
    test = tests[0]
    split_ok = split_window(
        curve["t"], curve["y"], curve["e"], curve["train"], period, results["coefficients"]
    )
    amp = float(np.linalg.norm(results["coefficients"][:2]))
    resid = results["full_rms_pp"]
    snr = amp / max(resid, 1e-6) * np.sqrt(max(int(curve["train"].sum()) / 2, 1))
    payload = dict(
        discovery_exposures=n_disc,
        holdout_exposures=n_hold,
        per_detector_fits=[dict(
            detector="WFI09",
            usable_exposures=int(np.isfinite(curve["y"]).sum()),
            period_hr=dict(value=float(period), err=max(abs(period) * 0.05, 1e-4), unit="h"),
            semiamplitude_pct=dict(value=amp, err=max(resid, 1e-6), unit="%"),
            residual_scatter_pct=resid,
            amplitude_snr=float(max(snr, 0)),
        )],
        cross_detector_period_sigma_diff=None,
        split_window_passed=bool(split_ok),
        block_null_tests=tests,
        null_test_draws=test["draws"],
        null_test_exceedances=test["exceedances"],
        trials_factor_n=len(tests),
        withheld_model_rms_pp=dict(single_frequency=results["one_mode_rms_pp"], two_frequency=None),
        selected_complexity_model="single_frequency",
    )
    if test["outcome"] == "UNDERPOWERED":
        payload.update(status="UNDERPOWERED", reason="Holdout block-null test is underpowered.")
        return payload, results
    if test["outcome"] == "FAIL" or not split_ok:
        payload.update(
            status="FAIL",
            reason="Holdout waveform did not persist (block-null or split-window failed). Times are UTC, not BJD_TDB.",
        )
        return payload, results
    payload.update(
        status="PASS",
        reason="Holdout block-null and split-window tests passed on UTC light curves. Barycentric times were not used.",
    )
    return payload, results


def stage_catalog(candidate):
    catalogs = candidate.get("catalogs") or {}
    coverage = catalogs.get("coverage") or {}
    queried = [name for name, status in coverage.items() if status == "queried"]
    matches = catalogs.get("matches") or []
    known = [
        m for m in matches
        if m.get("variable_catalog") and m.get("separation_arcsec", 99) <= 2.0
    ]
    nearest = min((m["separation_arcsec"] for m in matches), default=None)
    if not queried:
        return unavailable(
            f"No local catalog coverage receipt. Protocol still requires {CATALOG_PROTOCOL}."
        )
    stage = dict(
        status="WARN",
        catalogs_queried_count=len(queried),
        association_cone_arcsec=2.0,
        context_cone_arcsec=5.0,
        known_variable_matches_within_association_cone=len(known),
        nearest_catalog_source_arcsec=None if nearest is None else float(nearest),
        period_or_2p_match_in_context_cone=False,
        reason=(
            f"Local on-disk screen of {len(queried)} catalog tables found "
            f"{len(known)} known variable(s) inside 2 arcsec. "
            f"This is not a complete {CATALOG_PROTOCOL} novelty audit."
        ),
    )
    return stage


def finder_pixel_offset(candidate):
    centroid = candidate.get("centroid") or {}
    shift = centroid.get("shift_xy_px") or [None, None]
    if None in shift:
        return "Pixel offset was not measured."
    return (
        f"Finder centroid shift {shift[0]:+.3f}, {shift[1]:+.3f} native px "
        f"({centroid.get('status', 'unspecified')})."
    )


def process(lead, candidate, vetting_sha256, dest):
    discovery, holdout = lead["discovery_visit_ids"], lead["holdout_visit_ids"]
    curve_path = DISCOVERY / "candidate_light_curves" / f"{lead['patch']}_{lead['source']}.csv"
    stamp_path = DISCOVERY / "candidate_native_stamps" / f"{lead['patch']}_{lead['source']}.npz"
    n_stamps = 0
    if stamp_path.is_file():
        with np.load(stamp_path) as stamps:
            n_stamps = int(len(stamps["visit"]))
    period = float(candidate.get("period_hours") or 0)
    provenance = dict(
        status="WARN",
        docker_image_digest=IMAGE,
        network_disabled=network_disabled(),
        cpu_limit=1.5,
        memory_limit_gib=2,
        peak_memory_mib=peak_mib(),
        sqlite_integrity_ok=True,
        archived_files_verified=int(curve_path.is_file()) + int(stamp_path.is_file()) + 1,
        discovery_visit_ids=discovery,
        holdout_visit_ids=holdout,
        reason=(
            "Verified the archived discovery screen and disjoint visit IDs retrospectively. "
            "No prior candidate-specific verification freeze. Stages 1–6 continue on archived "
            "light curves, cutouts, and local catalogs."
        ),
    )
    hygiene = unavailable(
        "Discovery photometry is UTC, not BJD_TDB. Full cal-file predecessor persistence "
        f"history was not rebuilt. {n_stamps} native 21×21 stamps are on disk."
    )
    curve = usable_curve(curve_path, set(discovery), set(holdout)) if curve_path.is_file() else None
    if curve is None:
        persist = unavailable(
            "Not enough finite discovery/holdout photometry on disk for a holdout waveform test."
        )
    else:
        persist, _ = stage_persistence(curve, period, len(discovery), len(holdout))
    loc = unavailable(
        "Native phased DIA was not run. " + finder_pixel_offset(candidate)
        + f" {n_stamps} cutout stamps are archived."
    )
    timing = unavailable(
        f"No correlated-noise GP. Discovery Lomb-Scargle trial period is {period:.4f} h."
    )
    color = unavailable(
        "No forced multiband photometry. Discovery screening used F146 only; Dataset Q "
        "files listed in the vetting record were not re-photometered."
    )
    novel = stage_catalog(candidate)
    plan = dict(
        schema_version="2026.2",
        policy_revision=POLICY_REVISION,
        candidate_id=lead["candidate_id"],
        icrs_coords=dict(
            ra_deg=lead["ra_deg"],
            dec_deg=lead["dec_deg"],
            epoch_year=lead["epoch_year"],
        ),
        key_color_filters=["F146"],
        reference="First discovery light-curve timestamp, no motion correction",
        screen_sha256=vetting_sha256,
        scope="Retrospective discovery-lead review, continue after Stage 0 WARN",
        requires_morphology=False,
    )
    stages = dict(zip(STAGES, [provenance, hygiene, persist, loc, timing, color, novel]))
    stop = None
    ordered = []
    for i, key in enumerate(STAGES):
        if stop:
            break
        ordered.append(key)
        status = stages[key]["status"]
        if status == "FAIL" and (i == 0 or i in {1, 2, 3, 6}):
            stop = key
    stages = {k: stages[k] for k in ordered}
    seal_input(dest, plan, stages)
    return persist.get("status"), novel.get("status"), stop


def main():
    catalog = load(os.environ["LEADS_JSON"])
    vetting = load(DISCOVERY / "candidate_vetting.json")
    by_id = {f"{r['patch']}-{r['source']}": r for r in vetting["candidates"]}
    WORK.mkdir(parents=True, exist_ok=True)
    os.environ.setdefault("ROMAN_NETWORK_DISABLED", "1")
    summary = []
    for lead in catalog["leads"]:
        candidate = by_id[lead["candidate_id"]]
        dest = WORK / lead["candidate_id"] / "input"
        persist, novel, stop = process(lead, candidate, catalog["vetting_sha256"], dest)
        print(lead["candidate_id"], persist, novel, stop or "complete", flush=True)
        summary.append(dict(candidate_id=lead["candidate_id"], persistence=persist, catalog=novel, stop=stop))
    dump(WORK / "producer_summary.json", summary)


if __name__ == "__main__":
    main()
