"""Offline local screening of open LMC discovery leads.

Run every check whose inputs are already on disk. Stars that share a patch
period are rejected. Stars without enough independent holdout epochs are
parked in SQLite and are never listed as leads. Protocol receipts still
record missing BJD_TDB, phased DIA, GP, or forced color; the human report
does not print those codes.
"""
from __future__ import annotations

import csv
import hashlib
import json
import os
import resource
import sqlite3
from collections import defaultdict
from contextlib import closing
from datetime import datetime, timezone
from pathlib import Path

import numpy as np

from progress import PARK_SCHEMA, RECEIPTS_SCHEMA, SCHEMA, network_disabled, parse_sha256sums, sealed_files
from roman_lmc_receipts import check_db, identify, require, validate_final

POLICY_REVISION = "2026.4"
HOLD_BLOCKS_NEEDED = 7
PIXEL_RADIUS_PX = 0.15
PERIOD_DECIMALS = 3
BLOCK_WIDTH_H = 0.5
STAGES = (
    "stage_0_provenance",
    "stage_1_hygiene",
    "stage_2_persistence",
    "stage_3_localization",
    "stage_4_timing_gp",
    "stage_5_multiband_physics",
    "stage_6_catalog_novelty",
)
CATALOG_PROTOCOL = (
    "SIMBAD, VizieR, Gaia DR3, OGLE-III/IV, VMC, EROS-2, MACHO, ASAS-SN and AAVSO VSX"
)

DISCOVERY = Path(os.environ.get("ROMAN_DISCOVERY_ROOT", "/discovery"))
WORK = Path(os.environ.get("ROMAN_OPEN_LEADS_OUT", "/work/results"))
IMAGE = os.environ.get(
    "ROMAN_SCIENCE_IMAGE",
    "sha256:9665fba5e966ddf97c20b23ab5e60f09f3c680f648aabf1b05d49bc8ec462d0c",
)


def digest(path):
    with Path(path).open("rb") as stream:
        return hashlib.file_digest(stream, "sha256").hexdigest()


def load(path):
    return json.loads(Path(path).read_text())


def dump(path, obj):
    Path(path).write_text(json.dumps(obj, indent=2, allow_nan=False, sort_keys=True) + "\n")


def peak_mib():
    return resource.getrusage(resource.RUSAGE_SELF).ru_maxrss / 1024


def unavailable(reason):
    return dict(status="UNAVAILABLE", reason=reason)


def utc_now():
    return datetime.now(timezone.utc).strftime("%Y-%m-%dT%H:%M:%SZ")


def period_key(hours):
    return round(float(hours), PERIOD_DECIMALS)


def format_period(hours):
    return f"{period_key(hours):.3f} h"


def shared_period_clusters(leads):
    groups = defaultdict(list)
    for lead in leads:
        groups[(lead["patch"], period_key(lead["period_hours"]))].append(lead["candidate_id"])
    return {key: ids for key, ids in groups.items() if len(ids) >= 2}


def seal_input(dest, plan, stages):
    dest.mkdir(parents=True, exist_ok=True)
    dump(dest / "run.json", plan)
    with closing(sqlite3.connect(dest / "progress.sqlite3")) as db, db:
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
        check_db(db)
    allowed = {"run.json", "progress.sqlite3", *(k + ".json" for k in STAGES)}
    files = sorted(p for p in dest.iterdir() if p.is_file() and p.name in allowed)
    sums = dest / "SHA256SUMS"
    sums.write_text("".join(f"{digest(p)}  {p.name}\n" for p in files))


def park_rows(path, rows):
    path = Path(path)
    path.parent.mkdir(parents=True, exist_ok=True)
    with closing(sqlite3.connect(path)) as db, db:
        db.executescript(PARK_SCHEMA)
        db.executemany(
            "INSERT INTO possible_leads_needs_data"
            "(lead_id, ra_deg, dec_deg, visits_available, visits_needed, updated_utc) "
            "VALUES (?,?,?,?,?,?)",
            [
                (
                    row["lead_id"],
                    row["ra_deg"],
                    row["dec_deg"],
                    int(row["visits_available"]),
                    int(row["visits_needed"]),
                    row["updated_utc"],
                )
                for row in rows
            ],
        )
        db.commit()
    return path


def write_receipts(path, rows):
    path = Path(path)
    path.parent.mkdir(parents=True, exist_ok=True)
    with closing(sqlite3.connect(path)) as db, db:
        db.executescript(RECEIPTS_SCHEMA)
        db.executemany(
            "INSERT INTO receipts"
            "(lead_id, run_id, receipt_path, receipt_sha256) VALUES (?,?,?,?)",
            [
                (row["lead_id"], row["run_id"], row["receipt_path"], row["receipt_sha256"])
                for row in rows
            ],
        )
        db.commit()
    return path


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
    return dict(
        visits=list(visits),
        t=t,
        y=y,
        e=e,
        train=train,
        n_usable=len(rows),
        n_discovery=int(train.sum()),
        n_holdout=int((~train).sum()),
    )


def holdout_blocks(curve, width=BLOCK_WIDTH_H):
    hold = curve["t"][~curve["train"]]
    if hold.size == 0:
        return 0
    origin = float(np.min(hold))
    return len({int(np.floor((float(t) - origin) / width)) for t in hold})


def normalize_curve(curve):
    train = curve["train"]
    if train.sum() < 8 or (~train).sum() < 8:
        return None
    t = curve["t"] - np.mean(curve["t"][train])
    med = np.median(curve["y"][train])
    if not np.isfinite(med) or med == 0:
        return None
    return dict(curve, t=t, y=(curve["y"] / med - 1) * 100, e=curve["e"] / med * 100)


def split_window(t, y, e, train, period, coef):
    from roman_verification_timing import waves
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
    from roman_verification_timing import persistence
    try:
        results = persistence(curve["t"], curve["y"], curve["e"], curve["train"], [period])
    except Exception as exc:
        return unavailable(f"Holdout waveform test did not complete: {exc}"), None
    tests = [r["block_test"] for r in results["components"]]
    test = tests[0]
    split_ok = split_window(
        curve["t"], curve["y"], curve["e"], curve["train"], period, results["coefficients"]
    )
    payload = dict(
        discovery_exposures=n_disc,
        holdout_exposures=n_hold,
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
        status="UNAVAILABLE",
        reason="UTC block-null and split-window checks passed. Independent period errors and BJD_TDB are unavailable.",
    )
    return payload, results


def stamp_offset_px(path):
    with np.load(path) as stamps:
        img = np.asarray(stamps["background_subtracted_rate"], dtype=float)
        dq = np.asarray(stamps["dq"])
        n_stamps = int(len(stamps["visit"]))
    good = np.isfinite(img) & (dq == 0)
    stack = np.where(good, img, np.nan)
    with np.errstate(all="ignore"):
        counts = np.sum(np.isfinite(stack), axis=0)
        summed = np.nansum(stack, axis=0)
        mean = np.divide(summed, counts, out=np.zeros_like(summed), where=counts > 0)
    weight = float(mean.sum())
    if weight <= 0:
        return None, n_stamps
    yy, xx = np.indices(mean.shape)
    cx = float((mean * xx).sum() / weight)
    cy = float((mean * yy).sum() / weight)
    dx = cx - (mean.shape[1] - 1) / 2
    dy = cy - (mean.shape[0] - 1) / 2
    return (dx, dy), n_stamps


def pixel_offset_check(candidate, stamp_path):
    stored = candidate.get("centroid") or {}
    shift = stored.get("shift_xy_px") or [None, None]
    toward = stored.get("shift_toward_neighbor_px")
    measured = None
    n_stamps = 0
    if stamp_path.is_file():
        measured, n_stamps = stamp_offset_px(stamp_path)
    radius = None
    if measured is not None:
        radius = float(np.hypot(*measured))
    elif None not in shift:
        radius = float(np.hypot(float(shift[0]), float(shift[1])))
    fail = False
    if radius is not None and radius > PIXEL_RADIUS_PX:
        fail = toward is None or float(toward) > PIXEL_RADIUS_PX
    return dict(
        ran=measured is not None or None not in shift,
        fail=bool(fail),
        radius_px=radius,
        stamp_offset_px=None if measured is None else [float(measured[0]), float(measured[1])],
        stored_shift_xy_px=None if None in shift else [float(shift[0]), float(shift[1])],
        toward_neighbor_px=None if toward is None else float(toward),
        n_stamps=n_stamps,
        stamp_path=str(stamp_path) if stamp_path.is_file() else None,
    )


def catalog_check(candidate):
    catalogs = candidate.get("catalogs") or {}
    coverage = catalogs.get("coverage") or {}
    queried = [name for name, status in coverage.items() if status == "queried"]
    matches = catalogs.get("matches") or []
    known = [
        m for m in matches
        if m.get("variable_catalog") and m.get("separation_arcsec", 99) <= 2.0
    ]
    nearest = min((m["separation_arcsec"] for m in matches), default=None)
    return dict(
        ran=bool(queried),
        fail=len(known) > 0,
        queried=queried,
        known=len(known),
        nearest_arcsec=None if nearest is None else float(nearest),
    )


def stage_catalog(check):
    if not check["ran"]:
        return unavailable(
            f"No local catalog coverage receipt. Protocol still requires {CATALOG_PROTOCOL}."
        )
    return dict(
        status="FAIL" if check["fail"] else "UNAVAILABLE",
        catalogs_queried_count=len(check["queried"]),
        association_cone_arcsec=2.0,
        context_cone_arcsec=5.0,
        known_variable_matches_within_association_cone=check["known"],
        nearest_catalog_source_arcsec=check["nearest_arcsec"],
        reason=(
            f"Local on-disk screen of {len(check['queried'])} catalog tables found "
            f"{check['known']} known variable(s) inside 2 arcsec. "
            f"Context periods at P and 2P were not tested. Full {CATALOG_PROTOCOL} audit pending."
        ),
    )


def field_label(leads):
    ids = [lead["candidate_id"] for lead in leads]
    if ids and all(item.startswith("wfi09-") for item in ids):
        return "Roman WFI09 in the Large Magellanic Cloud (LMC)"
    patches = sorted({lead.get("patch") or "" for lead in leads} - {""})
    return ", ".join(patches) or "the current discovery field"


def blocked_for(lead, curve_path, stamp_path, pixel, catalog):
    items = []
    if not curve_path.is_file():
        items.append(dict(
            missing=f"archived light curve {curve_path.name}",
            fix=f"Place {curve_path} from the discovery extract, then rerun "
                f"`PYTHONPATH=src python src/roman_lmc_open_leads_verify.py`.",
        ))
    if not stamp_path.is_file():
        items.append(dict(
            missing=f"native 21×21 stamps {stamp_path.name}",
            fix="bash scripts/run_roman_lmc_offcenter.sh extract",
        ))
    if not catalog["ran"]:
        items.append(dict(
            missing="local catalog coverage receipt in candidate_vetting.json",
            fix="bash scripts/run_roman_lmc_offcenter_catalogs.sh",
        ))
    return items


def classify(_lead, cluster, blocks, persist_status, pixel, catalog):
    if cluster:
        return "rejected", "shared_patch_period"
    if pixel["ran"] and pixel["fail"]:
        return "rejected", "pixel_offset"
    if catalog["ran"] and catalog["fail"]:
        return "rejected", "known_variable"
    if blocks < HOLD_BLOCKS_NEEDED:
        return "parked", "need_more_photos"
    if persist_status == "FAIL":
        return "rejected", "did_not_repeat"
    if persist_status == "PASS" and pixel["ran"] and catalog["ran"] and not pixel["fail"] and not catalog["fail"]:
        return "real_lead", "local_checks_passed"
    return "parked", "need_more_photos"


def screen_one(lead, candidate, clusters, vetting_sha256, dest, archive):
    discovery, holdout = set(lead["discovery_visit_ids"]), set(lead["holdout_visit_ids"])
    curve_path = DISCOVERY / "candidate_light_curves" / f"{lead['patch']}_{lead['source']}.csv"
    stamp_path = DISCOVERY / "candidate_native_stamps" / f"{lead['patch']}_{lead['source']}.npz"
    period = float(candidate.get("period_hours") or lead.get("period_hours") or 0)
    key = (lead["patch"], period_key(period))
    cluster_ids = clusters.get(key) or []
    pixel = pixel_offset_check(candidate, stamp_path)
    catalog = catalog_check(candidate)
    raw = usable_curve(curve_path, discovery, holdout) if curve_path.is_file() else None
    blocks = holdout_blocks(raw) if raw else 0
    visits_available = blocks
    curve = normalize_curve(raw) if raw else None
    clustered = len(cluster_ids) >= 2
    results = None
    if clustered or blocks < HOLD_BLOCKS_NEEDED or curve is None:
        persist = unavailable(
            "Holdout does not span seven independent 0.5 h blocks, so the powered "
            "repeatability test was not run."
        )
    else:
        persist, results = stage_persistence(curve, period, len(lead["discovery_visit_ids"]), len(lead["holdout_visit_ids"]))
    # A local waveform repeat is distinct from a complete protocol fit.
    local_status = "PASS" if results is not None and persist["status"] == "UNAVAILABLE" else persist["status"]
    bucket, why = classify(
        lead,
        cluster_ids if len(cluster_ids) >= 2 else None,
        blocks,
        local_status,
        pixel,
        catalog,
    )
    provenance = dict(
        status="WARN",
        docker_image_digest=IMAGE,
        network_disabled=network_disabled(),
        cpu_limit=1.5,
        memory_limit_gib=2,
        peak_memory_mib=peak_mib(),
        sqlite_integrity_ok=True,
        archived_files_verified=len(lead["input_sha256"]),
        discovery_visit_ids=lead["discovery_visit_ids"],
        holdout_visit_ids=lead["holdout_visit_ids"],
        reason=(
            "Verified the archived discovery screen and disjoint visit IDs retrospectively. "
            "No prior candidate-specific verification freeze. Stages 1–6 continue on archived "
            "light curves, cutouts, and local catalogs."
        ),
    )
    if bucket == "rejected" and why == "shared_patch_period":
        hygiene = dict(
            status="FAIL",
            reason=(
                f"{len(cluster_ids)} stars on {lead['patch']} share the {format_period(period)} "
                f"trial period ({', '.join(cluster_ids)}). Local screening veto only."
            ),
        )
    else:
        hygiene = unavailable(
            "Discovery photometry is UTC, not BJD_TDB. Full cal-file predecessor persistence "
            f"history was not rebuilt. {pixel['n_stamps']} native 21×21 stamps are on disk."
        )
    if pixel["ran"]:
        loc_reason = (
            f"Local stamp photocenter offset {pixel['radius_px']:.3f} native px "
            f"({pixel['n_stamps']} cutouts). Native phased DIA was not run."
        )
        loc = unavailable(loc_reason)
    else:
        loc = unavailable("Native stamps were missing, so no local pixel-offset check ran.")
    timing = unavailable(
        f"No correlated-noise GP. Discovery Lomb-Scargle trial period is {period:.4f} h."
    )
    color = unavailable(
        "No forced multiband photometry. Discovery screening used F146 only; Dataset Q "
        "files listed in the vetting record were not re-photometered."
    )
    novel = stage_catalog(catalog)
    plan = dict(
        schema_version="2026.4",
        run_id=lead["run_id"],
        input_sha256=lead["input_sha256"],
        producer_sha256=digest(__file__),
        schema_dependency_image=os.environ.get("ROMAN_SCHEMA_DEPENDENCY_IMAGE"),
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
    for i, name in enumerate(STAGES):
        if stop:
            break
        ordered.append(name)
        status = stages[name]["status"]
        if status == "FAIL" and (i == 0 or i in {1, 2, 3, 6}):
            stop = name
    stages = {k: stages[k] for k in ordered}
    from roman_verification import SCHEMA as gate_schema, verify

    seal_input(dest, plan, stages)
    verify(dest, dest.parent / "verification")
    receipt_sha256, tier = validate_final(dest.parent, lead, digest(gate_schema))
    receipt_path = str((archive / lead["candidate_id"] / "verification/gate_receipt.json").resolve())
    return dict(
        candidate_id=lead["candidate_id"],
        run_id=lead["run_id"],
        tier=tier,
        receipt_path=receipt_path,
        receipt_sha256=receipt_sha256,
        ra_deg=lead["ra_deg"],
        dec_deg=lead["dec_deg"],
        patch=lead["patch"],
        period_hours=period,
        bucket=bucket,
        why=why,
        visits_available=visits_available,
        visits_needed=HOLD_BLOCKS_NEEDED,
        pixel=pixel,
        catalog=catalog,
        persist_status="SKIPPED" if stop == STAGES[1] else persist["status"],
        cluster_ids=cluster_ids,
        amplitude_pct=None if results is None else float(np.linalg.norm(results["coefficients"][:2])),
        blocked=blocked_for(lead, curve_path, stamp_path, pixel, catalog),
        stop=stop,
    )


def group_rejected(rows):
    shared = [r for r in rows if r["why"] == "shared_patch_period"]
    groups = []
    if shared:
        periods = sorted({period_key(r["period_hours"]) for r in shared}, reverse=True)
        groups.append(dict(
            count=len(shared),
            reason=f"shared patch periods ({', '.join(f'{p:.3f} h' for p in periods)})",
            ids=[r["candidate_id"] for r in shared],
        ))
    labels = dict(
        pixel_offset="pixel offset toward a neighbor",
        known_variable="known variable in the local catalog cone",
        did_not_repeat="holdout waveform did not repeat",
    )
    for why, label in labels.items():
        hit = [r for r in rows if r["why"] == why]
        if hit:
            groups.append(dict(count=len(hit), reason=label, ids=[r["candidate_id"] for r in hit]))
    return groups


def screening_document(leads, rows, sqlite_path):
    confirmed = [r for r in rows if r["bucket"] == "confirmed"]
    real = [r for r in rows if r["bucket"] == "real_lead"]
    parked = [r for r in rows if r["bucket"] == "parked"]
    rejected = [r for r in rows if r["bucket"] == "rejected"]
    blocked = []
    seen = set()
    if real:
        for row in real:
            for item in row["blocked"]:
                key = (item["missing"], item["fix"])
                if key not in seen:
                    seen.add(key)
                    blocked.append(item)
    return dict(
        title_field=field_label(leads),
        scanned=len(rows),
        confirmed=[dict(candidate_id=r["candidate_id"], period_hours=r["period_hours"],
                        amplitude_pct=r["amplitude_pct"]) for r in confirmed],
        real_leads=[dict(candidate_id=r["candidate_id"], period_hours=r["period_hours"],
                         amplitude_pct=r["amplitude_pct"]) for r in real],
        rejected_groups=group_rejected(rejected),
        parked=len(parked),
        sqlite=str(sqlite_path),
        blocked_checks=blocked,
    )


def render_screening(doc):
    n = doc["scanned"]
    confirmed = doc.get("confirmed") or []
    real = doc.get("real_leads") or []
    rejected = doc.get("rejected_groups") or []
    n_rejected = sum(g["count"] for g in rejected)
    parked = int(doc.get("parked") or 0)
    lines = [
        f"# {n} stars on {doc['title_field']}",
        "",
        f"Scanned {n} · Confirmed {len(confirmed)} · Real Leads {len(real)} · "
        f"Rejected {n_rejected} · Parked in SQLite (need more photos) {parked}",
        "",
        "## Real Leads / Confirmed",
        "",
    ]
    shown = []
    for row in confirmed:
        amp = "" if row.get("amplitude_pct") is None else f", {row['amplitude_pct']:.2f}% signal"
        shown.append(f"- **{row['candidate_id']}** (Confirmed) — {format_period(row['period_hours'])}{amp}")
    for row in real:
        amp = "" if row.get("amplitude_pct") is None else f", {row['amplitude_pct']:.2f}% signal"
        shown.append(f"- **{row['candidate_id']}** (Real lead) — {format_period(row['period_hours'])}{amp}")
    lines.append("\n".join(shown) if shown else "None")
    lines.extend(["", "## Rejected", ""])
    if not rejected:
        lines.append("None")
    else:
        for group in rejected:
            lines.append(f"{group['count']} rejected — {group['reason']}")
    lines.append("")
    lines.append(f"Parked in SQLite (not enough photos): {parked}")
    blocked = doc.get("blocked_checks") or []
    if blocked:
        lines.extend(["", "## Blocked checks & how to fix", ""])
        for i, item in enumerate(blocked, 1):
            lines.append(f"{i}. Missing {item['missing']}.")
            lines.append(f"   Fix: `{item['fix']}`")
    lines.extend(["", f"SQLite: `{doc['sqlite']}`", ""])
    return "\n".join(lines)


def preflight(catalog):
    hashes = parse_sha256sums((DISCOVERY / "SHA256SUMS").read_text())
    vetting = "candidate_vetting.json"
    require(hashes[vetting] == catalog["vetting_sha256"], "Vetting snapshot mismatch")
    sealed_files(DISCOVERY, {vetting: hashes[vetting]}, single_name=False)
    candidates = load(DISCOVERY / vetting)["candidates"]
    by_id = {f"{c['patch']}-{c['source']}": c for c in candidates}
    require(len(by_id) == len(candidates), "Duplicate vetted IDs")
    for lead in catalog["leads"]:
        key = lead["candidate_id"]
        c = by_id[key]
        require(all(c[k] == lead[k] for k in ("patch", "source", "period_hours", "ra_deg", "dec_deg")),
                f"Roster mismatch for {key}")
        name = f"{c['patch']}_{c['source']}"
        curve, stamp = f"candidate_light_curves/{name}.csv", f"candidate_native_stamps/{name}.npz"
        require((c["evidence"], c["native_stamps"]) == (curve, stamp), f"Wrong input paths for {key}")
        sealed_files(DISCOVERY, {p: hashes[p] for p in (curve, stamp)}, single_name=False)
        with (DISCOVERY / curve).open() as handle:
            visits = [r["visit"] for r in csv.DictReader(handle)]
        require(sorted(visits) == sorted(lead["discovery_visit_ids"] + lead["holdout_visit_ids"]),
                f"Unexpected visits for {key}")
        lead["input_sha256"] = {p: hashes[p] for p in (vetting, curve, stamp)}
    return by_id


def screen_leads(roster, work, archive, ledger):
    require(network_disabled(), "Offline execution required")
    catalog = identify(load(roster), archive.name)
    require(catalog["policy_revision"] == POLICY_REVISION, "Unexpected policy revision")
    catalog["roster_sha256"] = digest(roster)
    catalog["vetting_path"] = "outputs/roman-lmc-discovery/candidate_vetting.json"
    by_id = preflight(catalog)
    leads = catalog["leads"]
    clusters = shared_period_clusters(leads)
    work = Path(work)
    work.mkdir(parents=True, exist_ok=False)
    dump(work / "leads.json", catalog)
    (work / "roster.json").write_bytes(roster.read_bytes())
    rows = []
    parked = []
    now = utc_now()
    for lead in leads:
        candidate = by_id[lead["candidate_id"]]
        dest = work / lead["candidate_id"] / "input"
        row = screen_one(lead, candidate, clusters, catalog["vetting_sha256"], dest, archive)
        rows.append(row)
        print(row["candidate_id"], row["bucket"], row["why"], flush=True)
        if row["bucket"] == "parked":
            parked.append(dict(
                lead_id=row["candidate_id"],
                ra_deg=row["ra_deg"],
                dec_deg=row["dec_deg"],
                visits_available=row["visits_available"],
                visits_needed=row["visits_needed"],
                updated_utc=now,
            ))
    local_sqlite = work / "progress.sqlite3"
    park_rows(local_sqlite, parked)
    write_receipts(local_sqlite, [
        dict(
            lead_id=row["candidate_id"],
            run_id=row["run_id"],
            receipt_path=row["receipt_path"],
            receipt_sha256=row["receipt_sha256"],
        )
        for row in rows
    ])
    doc = screening_document(leads, rows, ledger)
    dump(work / "screening.json", doc)
    dump(work / "producer_summary.json", rows)
    report = [render_screening(doc), "## Final verification", "",
              "| Candidate | Run ID | Schema and ID | Decision | Holdout blocks |",
              "| --- | --- | --- | --- | --- |"]
    for row in rows:
        key = row["candidate_id"]
        report.append(f"| [{key}]({key}/verification/gate_receipt.json) | {row['run_id']} | PASS "
                      f"| {row['tier']} | {row['visits_available']}/{HOLD_BLOCKS_NEEDED} |")
    report.extend(["", "PASS covers receipt validation and identity only. All reviews are retrospective.",
                   "A shared trial period triggers the local screening veto. Its physical cause remains unknown.",
                   "Holdout counts refer to occupied 30-minute blocks."])
    (work / "report.md").write_text("\n".join(report) + "\n")
    files = sorted(p for p in work.rglob("*") if p.is_file())
    (work / "SHA256SUMS").write_text("".join(f"{digest(p)}  {p.relative_to(work)}\n" for p in files))
    return doc, rows


if __name__ == "__main__":
    screen_leads(Path(os.environ["LEADS_JSON"]), WORK, Path(os.environ["ROMAN_ARCHIVE"]),
                 Path(os.environ["ROMAN_LEDGER"]))
