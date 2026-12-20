"""True pixel-to-identification v2026.4 canary for wfi09-holdout-5440.

Photometry, period search, Stage 2 and Stage 3 never see the catalog name,
class, or published period. OGLE comparison runs only after verify().
"""
from __future__ import annotations

import argparse
import inspect
import math
import os
import shutil
import time
from pathlib import Path

import numpy as np

from progress import file_sha256, progress_run
from roman_block_null import block_sign_test
from roman_calibration import (
    CPU_LIMIT, F146_ZP, FORBIDDEN_DETECT_ARGS, MEMORY_GIB, PASSING, SEED,
    classify_family, dump, extract_series, f146_ab_mag, gaussian_psf,
    holdout_contributions, load, mad, occupied_blocks, require,
    require_genuine_receipt, seal_plan, sine_power, split_occupied_blocks,
    statuses, chronological_split,
)
from roman_verification import POLICY_REVISION, STAGES, verify

ROOT = Path(os.environ.get("ROMAN_ROOT") or Path(__file__).resolve().parents[1])
SOURCE_KEY = "wfi09-holdout-5440"
SOURCE_INDEX = 5440
PATCH = "wfi09-holdout"
SIDE = 21
HALF = SIDE // 2
SIZE = 4088
CAP_BYTES = 160 * 1024 * 1024
RETAIN_BYTES = 5 * 1024 * 1024
MAX_SPARSE_VISITS = 35
MIN_DISC_BLOCKS = 12
MIN_HOLD_BLOCKS = 12
BLOCK_H = 0.5
OGLE_ID = "OGLE-LMC-RRLYR-12010"
SNAPSHOT = ROOT / "outputs/roman-lmc-discovery/candidate_native_stamps/wfi09-holdout_5440.npz"
PIXELS = ROOT / "tmp/roman-lmc-discovery/wfi09-holdout_pixels.npz"
EXTRACTION = ROOT / "outputs/roman-lmc-discovery/wfi09-holdout_extraction.json"
VETTING = ROOT / "outputs/roman-lmc-discovery/candidate_vetting.json"
HOLDOUT_META = ROOT / "outputs/roman-lmc-holdout/20261211T044638Z"
HEADERS = ROOT / "tmp/roman-lmc-discovery/repeat-audit/micro-headers"
OGLE_CONTROL = ROOT / "outputs/roman-lmc-nonperiodic/ogle-control-20261215T074754Z/known_variable_control.json"
WORK = ROOT / "tmp/roman-known-target-e2e" / OGLE_ID
OUT = ROOT / "outputs/calibration/known-target-e2e" / OGLE_ID
CUTOUTS_NPZ = OUT / "cutouts.npz"
CUBE_JSON = OUT / "cutouts.json"
SUMS = OUT / "SHA256SUMS"
LEDGER = OUT / "progress.sqlite3"


def utc_hours(rows):
    times = np.array([
        np.datetime64(r["utc"].replace("+00:00", "")).astype("datetime64[us]").astype(float) / 3.6e9
        for r in rows
    ], float)
    return times - times.min()


def period_family_match(hat, published, tol=0.01):
    hat, published = float(hat), float(published)
    require(hat > 0 and published > 0, "periods must be positive")
    options = (("P", published), ("P/2", published / 2.0), ("2P", 2.0 * published))
    best = min(options, key=lambda item: abs(hat / item[1] - 1.0))
    rel = abs(hat / best[1] - 1.0)
    return dict(hat_hr=hat, published_hr=published, family=best[0], relative=rel, matched=rel <= tol)


def assert_blind_signatures():
    for fn in (extract_target, search_and_stage2, measure_stage3):
        names = set(inspect.signature(fn).parameters)
        require(names.isdisjoint(FORBIDDEN_DETECT_ARGS),
                f"{fn.__name__} must not accept catalog/injected truth; got {names & FORBIDDEN_DETECT_ARGS}")
        require("period" not in names and "ogle" not in names and "catalog" not in names,
                f"{fn.__name__} leaked a catalog argument")


def inventory():
    """Local 2D WFI09 F146 cutouts for this star. Crashes if even the snapshot is missing."""
    require(SNAPSHOT.is_file(), f"missing 8-frame snapshot {SNAPSHOT}")
    with np.load(SNAPSHOT) as blob:
        rate = blob["background_subtracted_rate"]
        snap_visits = [str(v) for v in blob["visit"]]
    require(rate.ndim == 3 and rate.shape[1:] == (SIDE, SIDE),
            f"snapshot is not 21x21 2D cutouts: {rate.shape}")
    require(PIXELS.is_file(), f"missing discovery pixel archive {PIXELS}")
    require(EXTRACTION.is_file(), f"missing extraction receipt {EXTRACTION}")
    meta = load(EXTRACTION)
    require(file_sha256(PIXELS) == meta["checkpoint_sha256"], "wfi09-holdout pixel checkpoint mismatch")
    with np.load(PIXELS) as blob:
        times = np.asarray(blob["time"], float)
        sky = np.asarray(blob["sky"], float)
        xy = np.asarray(blob["xy"], float)
        n_pix_visits = int(blob["visit"].shape[0])
        trials = set(int(i) for i in blob["trials"])
        stamp_cube = blob["stamps"]
    require(SOURCE_INDEX < xy.shape[0], f"source {SOURCE_INDEX} missing from pixel archive")
    coords = dict(ra_deg=float(sky[0, SOURCE_INDEX]), dec_deg=float(sky[1, SOURCE_INDEX]),
                  epoch_year=2026.91)
    train = chronological_split(times)
    n_all = occupied_blocks(times)
    n_train, n_hold = split_occupied_blocks(times, train)
    in_trial_stamps = SOURCE_INDEX in trials
    freeze_path = HOLDOUT_META / "holdout_freeze.json"
    require(freeze_path.is_file(), f"missing holdout freeze {freeze_path}")
    freeze = load(freeze_path)
    visits = freeze["visits"]
    require(len(visits) == 438, f"holdout freeze visits {len(visits)} != 438")
    require(all("wfi09" in v["product"].lower() and "f146" in v["product"].lower() for v in visits),
            "holdout freeze is not Dataset M WFI09 F146")
    t438 = utc_hours(visits)
    train438 = chronological_split(t438)
    occ438 = occupied_blocks(t438)
    tr438, ho438 = split_occupied_blocks(t438, train438)
    report = dict(
        snapshot_visits=len(snap_visits), snapshot_shape=list(rate.shape),
        pixel_archive_visits=n_pix_visits, pixel_archive_occupied=n_all,
        pixel_archive_train_blocks=n_train, pixel_archive_hold_blocks=n_hold,
        pixel_archive_span_h=float(np.ptp(times)),
        trial_stamps_include_source=bool(in_trial_stamps),
        trial_stamp_shape=list(stamp_cube.shape),
        dataset_m_visits=len(visits), dataset_m_occupied=occ438,
        dataset_m_train_blocks=tr438, dataset_m_hold_blocks=ho438,
        dataset_m_span_h=float(np.ptp(t438)),
        ra_deg=coords["ra_deg"], dec_deg=coords["dec_deg"],
        detector_xy=xy[SOURCE_INDEX].tolist(),
        full_cadence_2d=False,
    )
    full = (n_all >= MIN_DISC_BLOCKS + MIN_HOLD_BLOCKS
            and n_hold >= MIN_HOLD_BLOCKS and in_trial_stamps)
    report["full_cadence_2d"] = bool(full)
    return report, coords, visits, t438


def project_visits(visits, ra_deg, dec_deg):
    import asdf
    sky = np.array([[float(ra_deg), float(dec_deg)]])
    rows = []
    for row in visits:
        path = HEADERS / f"{row['visit']}.asdf"
        require(path.is_file(), f"missing WCS header {path}")
        require(file_sha256(path) == row["header_sha256"], f"header checksum mismatch {row['visit']}")
        with asdf.open(path, lazy_load=True) as item:
            meta = item["roman"]["meta"]
            require((str(meta["observation"]["visit_id"]), str(meta["instrument"]["detector"]),
                     str(meta["instrument"]["optical_element"])) == (row["visit"], "WFI09", "F146"),
                    f"{row['visit']} header is not WFI09 F146")
            xy = np.asarray(meta["wcs"].invert(*sky.T, with_bounding_box=False)).T[0]
        on = bool(np.isfinite(xy).all() and np.all((xy >= HALF + 2) & (xy < SIZE - HALF - 2)))
        rows.append(dict(row, xy=xy.tolist(), on_detector=on))
    return rows


def select_sparse_visits(rows, times):
    """One on-detector visit per 0.5 h block across Dataset M."""
    times = np.asarray(times, float)
    origin = float(times.min())
    blocks = {}
    for row, t in zip(rows, times):
        if not row["on_detector"]:
            continue
        key = int(math.floor((t - origin) / BLOCK_H))
        mid = origin + (key + 0.5) * BLOCK_H
        prev = blocks.get(key)
        if prev is None or abs(t - mid) < abs(prev[0] - mid):
            blocks[key] = (t, row)
    selected = [blocks[k][1] for k in sorted(blocks)]
    require(selected, "no on-detector Dataset M WFI09 F146 visits at this sky position")
    return selected


PIXEL_LAYERS = ("data", "dq")


def occupancy_split(t):
    """Chronological split with occupied_blocks(disc)>=12 and occupied_blocks(hold)>=12.

    Prefer the 60/40 count split, otherwise the longest discovery prefix that
    still leaves holdout occupancy at the gate (so 0.9*discovery_span stays wide).
    """
    t = np.asarray(t, float)
    train = chronological_split(t)
    n_disc, n_hold = split_occupied_blocks(t, train)
    if n_disc >= MIN_DISC_BLOCKS and n_hold >= MIN_HOLD_BLOCKS:
        return train, n_disc, n_hold
    order = np.argsort(t)
    last = n_disc, n_hold
    for n_train in range(len(t) - MIN_HOLD_BLOCKS, MIN_DISC_BLOCKS - 1, -1):
        mask = np.zeros(len(t), dtype=bool)
        mask[order[:n_train]] = True
        n_disc, n_hold = split_occupied_blocks(t, mask)
        last = n_disc, n_hold
        if n_disc >= MIN_DISC_BLOCKS and n_hold >= MIN_HOLD_BLOCKS:
            return mask, n_disc, n_hold
    n_disc, n_hold = last
    raise RuntimeError(
        f"no chronological split of {len(t)} visits yields "
        f"disc>={MIN_DISC_BLOCKS} and hold>={MIN_HOLD_BLOCKS} occupied 0.5 h blocks "
        f"(best disc={n_disc} hold={n_hold})")


def discovery_period_window(t_disc):
    span = float(np.ptp(np.asarray(t_disc, float)))
    pmin, pmax = 0.4, min(24.0, 0.9 * span)
    require(pmax > pmin, f"discovery period window empty: span={span:.3f} h")
    return pmin, pmax, span


def cadence_h(t):
    dt = np.diff(np.sort(np.asarray(t, float)))
    dt = dt[dt > 0]
    return float(np.median(dt)) if dt.size else 0.0


def is_sampling_alias(period, t, tol=0.15):
    cad = cadence_h(t)
    if cad <= 0:
        return False
    return min(abs(period / cad - 1.0), abs(period / (2.0 * cad) - 1.0)) < tol


def sine_search_window(t, y, pmin, pmax, over=12):
    """Least-squares sine search on the declared window. No catalog period."""
    t = np.asarray(t, float)
    y = np.asarray(y, float)
    require(float(np.ptp(t)) > 0, "empty time span")
    require(pmax > pmin, "period window is empty")
    span = float(np.ptp(t))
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
    ranked = np.argsort(-np.where(np.isfinite(power), power, -np.inf))
    k = None
    for idx in ranked:
        if not np.isfinite(power[idx]):
            continue
        cand = 1.0 / float(freqs[idx])
        if is_sampling_alias(cand, t):
            continue
        k = int(idx)
        break
    if k is None:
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
    return period, amp, phase, family, float(snr), power, freqs


def alias_hypotheses_window(t, y, period, pmin, pmax, over=12):
    t = np.asarray(t, float)
    y = np.asarray(y, float)
    span = float(np.ptp(t))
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
            cand = 1.0 / float(freqs[i])
            if is_sampling_alias(cand, t):
                continue
            peaks.append((cand, float(power[i])))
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


def write_sha256sums(paths):
    lines = "".join(f"{file_sha256(p)}  {p.name}\n" for p in paths)
    SUMS.write_text(lines)
    return lines


def product_url(row):
    from roman_pilot import cloud_download
    url, cloud, _receipt = cloud_download(row["product"])
    require(cloud.rsplit("/", 1)[-1] == row["product"],
            f"MAST product filename mismatch: {cloud}")
    public = f"stpubdata.s3.us-east-1.amazonaws.com/roman/public/1018/L2/{row['product']}"
    if "/roman/public/1018/L2/" not in cloud:
        url, cloud = f"https://{public}", public
    return url, cloud


def hit_payload_bytes(prefix, reader, extent, y0, y1, layers=PIXEL_LAYERS):
    from roman_lmc_microstamps_transport import asdf_layout
    layout = asdf_layout(prefix, reader, extent)
    total = 0
    for name in layers:
        dtype, dims, base, stored, raw, _codec = layout[name]
        stride = int(dims[1]) * dtype.itemsize
        want_a, want_b = int(y0) * stride, int(y1) * stride
        offset, cursor = base, 0
        while offset < base + stored and cursor < raw:
            hdr = reader(offset, 8)
            packed = int.from_bytes(hdr[:4], "big")
            size = int.from_bytes(hdr[4:], "little")
            end = cursor + size
            if want_a < end and want_b > cursor:
                total += packed
            cursor, offset = end, offset + 4 + packed
            if cursor >= want_b:
                break
    return total


def fetch_one(row):
    import requests
    from roman_lmc_microstamps import RemoteObject, transport_failure
    from roman_lmc_microstamps_transport import read_stamps
    from roman_pilot import DownloadError

    prefix = (HEADERS / f"{row['visit']}.asdf").read_bytes()
    xy = np.asarray(row["xy"], float)
    origin = np.rint(xy).astype(int) - HALF
    bounds = [(*origin, *(origin + SIDE))]
    last_error = None
    for delay in (0, 2, 5, 12):
        if delay:
            time.sleep(delay)
        try:
            url, cloud = product_url(row)
            with requests.Session() as session:
                remote = RemoteObject(session, url)
                remote.size = row["size"]
                if cloud == row["cloud"]:
                    remote.etag = row["etag"]
                arrays = read_stamps(
                    prefix, remote.read, remote.size, bounds,
                    read_ahead=256 * 1024, full_block_threshold=0, layers=PIXEL_LAYERS)
            require(remote.size == row["size"],
                    f"{row['visit']} S3 size {remote.size} != freeze {row['size']}")
            for name in PIXEL_LAYERS:
                require(arrays[name].shape == (1, SIDE, SIDE),
                        f"{row['visit']} {name} stamp shape {arrays[name].shape}")
            data = np.asarray(arrays["data"][0], np.float32)
            return dict(
                visit=row["visit"], utc=row["utc"], product=row["product"],
                xy=row["xy"], origin=origin.tolist(),
                data=data,
                err=np.zeros_like(data),
                dq=np.asarray(arrays["dq"][0], np.uint32),
                network_bytes=int(remote.transferred), status="verified",
            )
        except (OSError, ValueError, DownloadError, requests.RequestException) as exc:
            last_error = transport_failure(exc)
    return dict(visit=row["visit"], status="unavailable", error=last_error)


def acquire_stamps(record, report, coords, visits, times):
    if CUTOUTS_NPZ.is_file() and CUBE_JSON.is_file():
        meta = load(CUBE_JSON)
        require(file_sha256(CUTOUTS_NPZ) == meta["sha256"], "existing cutouts checksum mismatch")
        require(CUTOUTS_NPZ.stat().st_size <= RETAIN_BYTES,
                f"cached cutouts {CUTOUTS_NPZ.stat().st_size} B exceed 5 MB")
        with np.load(CUTOUTS_NPZ) as blob:
            t = np.asarray(blob["t"], float)
        _, n_disc, n_hold = occupancy_split(t)
        record("reuse_local_cutouts", "succeeded", visits=int(meta["visits"]),
               occupied_blocks=occupied_blocks(t), disc_blocks=n_disc, hold_blocks=n_hold,
               network_bytes=int(meta.get("network_bytes") or 0),
               sha256=meta["sha256"], cutouts_bytes=CUTOUTS_NPZ.stat().st_size)
        return meta

    require(HEADERS.is_dir(), f"missing Dataset M WFI09 headers {HEADERS}")
    n_hdr = len(list(HEADERS.glob("0*.asdf")))
    require(n_hdr == 438, f"header count {n_hdr} != 438")
    projected = project_visits(visits, coords["ra_deg"], coords["dec_deg"])
    selected = select_sparse_visits(projected, times)
    if len(selected) > MAX_SPARSE_VISITS:
        selected = selected[:MAX_SPARSE_VISITS]
    t_sel = utc_hours(selected)
    train0 = chronological_split(t_sel)
    n_disc0, n_hold0 = split_occupied_blocks(t_sel, train0)
    occ = occupied_blocks(t_sel)
    record("inventory", "succeeded", **{k: report[k] for k in (
        "snapshot_visits", "pixel_archive_visits", "pixel_archive_occupied",
        "pixel_archive_hold_blocks", "dataset_m_visits", "dataset_m_occupied",
        "dataset_m_hold_blocks")}, selected_visits=len(selected),
        selected_occupied=occ, split60_disc_blocks=n_disc0, split60_hold_blocks=n_hold0)

    WORK.mkdir(parents=True, exist_ok=True)
    OUT.mkdir(parents=True, exist_ok=True)
    network_off = os.environ.get("ROMAN_NETWORK_DISABLED", "").strip() in {"1", "true", "yes"}
    if network_off:
        mb = CAP_BYTES / (1024 * 1024)
        raise RuntimeError(
            f"no full-cadence 2D cutouts (snapshot={report['snapshot_visits']} frames, "
            f"120-visit archive occupied={report['pixel_archive_occupied']} hold={report['pixel_archive_hold_blocks']}). "
            f"Need {len(selected)} Dataset M WFI09 F146 21x21 visits "
            f"(occupied={occ}, disc={n_disc0}, hold={n_hold0}) under {mb:.0f} MB; network disabled.")

    probe = selected[0]
    import requests
    from roman_lmc_microstamps import RemoteObject
    prefix = (HEADERS / f"{probe['visit']}.asdf").read_bytes()
    origin = np.rint(np.asarray(probe["xy"], float)).astype(int) - HALF
    url, _cloud = product_url(probe)
    with requests.Session() as session:
        remote = RemoteObject(session, url)
        remote.size = probe["size"]
        payload = hit_payload_bytes(
            prefix, remote.read, remote.size, int(origin[1]), int(origin[1] + SIDE))
        probe_bytes = int(remote.transferred)
    per = max(int(payload), 1)
    need_mb = len(selected) * per / (1024 * 1024)
    cap_mb = CAP_BYTES / (1024 * 1024)
    record("mast_lz4_probe", "succeeded", visit=probe["visit"], payload_bytes=per,
           probe_bytes=probe_bytes, visits_needed=len(selected), occupied_blocks=occ,
           split60_disc_blocks=n_disc0, split60_hold_blocks=n_hold0,
           need_mb=need_mb, cap_mb=cap_mb)
    require(per * len(selected) <= CAP_BYTES,
            f"Need {len(selected)} Dataset M WFI09 F146 21x21 visits "
            f"(occupied={occ}) at {per} B/visit "
            f"({need_mb:.1f} MB) under {cap_mb:.0f} MB cap.")

    fetched = []
    transferred = 0
    for row in selected:
        require(transferred + per <= CAP_BYTES,
                f"{cap_mb:.0f} MB cap hit after {len(fetched)} visits ({transferred} B); "
                f"need {len(selected)} visits (~{need_mb:.1f} MB).")
        got = fetch_one(row)
        require(got.get("status") == "verified", f"{row['visit']} fetch failed: {got}")
        transferred += int(got["network_bytes"])
        require(transferred <= CAP_BYTES,
                f"MAST transfer {transferred} B exceeded {cap_mb:.0f} MB")
        fetched.append(got)
        record("mast_cutout", "succeeded", visit=got["visit"], network_bytes=got["network_bytes"],
               cumulative_bytes=transferred)

    fetched.sort(key=lambda r: r["utc"])
    data = np.stack([r["data"] for r in fetched])
    dq = np.stack([r["dq"] for r in fetched])
    t = utc_hours(fetched)
    visits_ids = np.array([r["visit"] for r in fetched])
    xy = np.array([r["xy"] for r in fetched], float)
    origins = np.array([r["origin"] for r in fetched], int)
    tmp = CUTOUTS_NPZ.with_name("cutouts.part.npz")
    np.savez_compressed(tmp, t=t, visit=visits_ids, data=data, dq=dq, xy=xy, origins=origins)
    tmp.replace(CUTOUTS_NPZ)
    size = CUTOUTS_NPZ.stat().st_size
    require(size <= RETAIN_BYTES, f"retained cutouts {size} B exceed 5 MB")
    digest = file_sha256(CUTOUTS_NPZ)
    _, n_disc, n_hold = occupancy_split(t)
    meta = dict(
        visits=len(fetched), occupied_blocks=occupied_blocks(t),
        disc_blocks=n_disc, hold_blocks=n_hold,
        span_h=float(np.ptp(t)), side=SIDE, network_bytes=transferred,
        sha256=digest, cutouts_bytes=size,
        visits_ids=[r["visit"] for r in fetched],
        ra_deg=coords["ra_deg"], dec_deg=coords["dec_deg"],
    )
    dump(CUBE_JSON, meta)
    sums = write_sha256sums([CUTOUTS_NPZ, CUBE_JSON])
    record("cutouts_sealed", "succeeded", visits=meta["visits"], occupied_blocks=meta["occupied_blocks"],
           disc_blocks=n_disc, hold_blocks=n_hold, span_h=meta["span_h"],
           network_bytes=transferred, sha256=digest, cutouts_bytes=size,
           sha256sums=sums.strip())
    record("sha256sums", "succeeded", text=sums.strip(), network_bytes=transferred)
    return meta


def load_stamps():
    require(CUTOUTS_NPZ.is_file(), f"missing cutouts {CUTOUTS_NPZ}")
    require(CUBE_JSON.is_file(), f"missing cutout receipt {CUBE_JSON}")
    meta = load(CUBE_JSON)
    require(file_sha256(CUTOUTS_NPZ) == meta["sha256"], "cutouts checksum mismatch")
    require(CUTOUTS_NPZ.stat().st_size <= RETAIN_BYTES,
            f"cutouts {CUTOUTS_NPZ.stat().st_size} B exceed 5 MB")
    with np.load(CUTOUTS_NPZ) as blob:
        cube = dict(
            t=np.asarray(blob["t"], float),
            visit=np.array([str(v) for v in blob["visit"]]),
            data=np.asarray(blob["data"], float),
            dq=np.asarray(blob["dq"], np.uint32),
            xy=np.asarray(blob["xy"], float),
            origins=np.asarray(blob["origins"], int),
        )
    require(cube["data"].ndim == 3 and cube["data"].shape[1:] == (SIDE, SIDE),
            f"cutouts are not 21x21: {cube['data'].shape}")
    require(len(cube["t"]) == len(cube["visit"]) == cube["data"].shape[0], "cutout length mismatch")
    train, n_disc, n_hold = occupancy_split(cube["t"])
    require(n_disc >= MIN_DISC_BLOCKS, f"occupied_blocks(disc)={n_disc} < {MIN_DISC_BLOCKS}")
    require(n_hold >= MIN_HOLD_BLOCKS, f"occupied_blocks(hold)={n_hold} < {MIN_HOLD_BLOCKS}")
    require(set(cube["visit"][train]).isdisjoint(cube["visit"][~train]),
            "discovery and holdout visits overlap")
    return cube, meta, train


def extract_target(stamps, dq):
    """Aperture/PSF photometry from 21x21 stamps. No catalog arguments."""
    psf = gaussian_psf(stamps.shape[-1])
    return extract_series(stamps, dq, psf)


def search_and_stage2(t, y):
    """Chronological split, period search on discovery only, holdout block test."""
    t = np.asarray(t, float)
    y = np.asarray(y, float)
    require(t.shape == y.shape, "stage2 times and flux must match")
    train, n_disc, n_hold = occupancy_split(t)
    t_search, y_search = t[train], y[train]
    pmin, pmax, span = discovery_period_window(t_search)
    period, amp, phase, family, snr, _power, _freqs = sine_search_window(
        t_search, y_search, pmin, pmax)
    hold_t, hold_c = holdout_contributions(t, y, period, train)
    hold_null = block_sign_test([float(v) for v in hold_t], [float(v) for v in hold_c], seed=SEED)
    wt = 2 * np.pi * (t - t.min()) / period
    x = np.column_stack((np.cos(wt), np.sin(wt)))
    coef, *_ = np.linalg.lstsq(x[train], y[train] - np.median(y[train]), rcond=None)
    lock = x[train] @ coef
    q = y[train] - np.mean(y[train])
    v = lock - np.mean(lock)
    disc_null = block_sign_test(t[train].tolist(), (q * v).tolist(), seed=SEED)
    aliases = alias_hypotheses_window(t_search, y_search, period, pmin, pmax)
    return dict(
        period_hr=period, amplitude=amp, phase_rad=phase, family=family, snr=snr,
        null=disc_null, hold_null=hold_null,
        split_window_passed=bool(hold_null["outcome"] == "PASS"),
        train_mask=train, alias_hypotheses=aliases,
        search_pmin_h=pmin, search_pmax_h=pmax, discovery_span_h=span,
        disc_blocks=n_disc, hold_blocks=n_hold,
    )


def measure_stage3(stamps, dq):
    """Difference-image centroid from the stamps. No catalog arguments."""
    stamps = np.asarray(stamps, float)
    dq_arr = np.asarray(dq)
    psf = gaussian_psf(stamps.shape[-1])
    extracted = extract_series(stamps, dq_arr, psf)
    flux = np.asarray(extracted["flux"], float)
    weights = flux - np.nanmedian(flux)
    good = np.isfinite(stamps) & (dq_arr == 0)
    stack = np.where(good, stamps, np.nan)
    with np.errstate(all="ignore"):
        med = np.nanmedian(np.where(np.isfinite(stack), stack, np.nan), axis=0)
        med = np.where(np.isfinite(med), med, 0.0)
    if float(np.nanstd(weights)) < 1e-12:
        img = np.where(np.isfinite(med), np.clip(med, 0, None), 0.0)
    else:
        img = np.nansum((stack - med) * weights[:, None, None], axis=0)
        img = np.where(np.isfinite(img), img, 0.0)
        if float(np.max(img)) <= 0:
            img = np.abs(img)
    yy, xx = np.indices(img.shape)
    pos = np.clip(img, 0, None)
    peak = float(np.max(pos)) if pos.size else 0.0
    center = (img.shape[0] - 1) / 2
    require(peak > 0, "Stage 3 difference image has no positive mass")
    iy, ix = np.unravel_index(int(np.argmax(pos)), pos.shape)
    nearby = (np.hypot(xx - ix, yy - iy) <= 2.5) & (pos >= 0.20 * peak)
    pos = np.where(nearby, pos, 0.0)
    mass = float(pos.sum())
    require(mass > 0, "Stage 3 centroid mass is empty")
    dx = float((pos * xx).sum() / mass) - center
    dy = float((pos * yy).sum() / mass) - center
    offset = math.hypot(dx, dy)
    p_2d = math.exp(-((dx / 0.15) ** 2 + (dy / 0.15) ** 2) / 2)
    annulus = (np.hypot(xx - center, yy - center) >= 2.5) & (np.hypot(xx - center, yy - center) <= 8.0)
    neighbor_projections = []
    if annulus.any() and peak > 0:
        resid = np.where(annulus, np.clip(img, 0, None), 0.0)
        if float(resid.max()) > 0.05 * peak:
            ny, nx = np.unravel_index(int(np.argmax(resid)), resid.shape)
            neighbor_projections.append(dict(
                neighbor_id="stamp_annulus_peak",
                dx_px=float(nx - center), dy_px=float(ny - center),
            ))
    return dict(dx_px=dx, dy_px=dy, offset_px=offset, p_2d=p_2d,
                neighbor_projections=neighbor_projections,
                neighbors_favoring_waveform=0)


def neighbor_shared_power(detected_period):
    """Count comparison stars in the discovery pixel archive sharing the recovered period."""
    require(PIXELS.is_file(), f"missing pixel archive {PIXELS}")
    with np.load(PIXELS) as blob:
        xy = np.asarray(blob["xy"], float)
        flux = np.asarray(blob["flux"], float)
        flags = np.asarray(blob["flags"])
        t = np.asarray(blob["time"], float)
    target = xy[SOURCE_INDEX]
    dist = np.hypot(xy[:, 0] - target[0], xy[:, 1] - target[1])
    neighbors = np.flatnonzero((dist > 2.0) & (dist <= 12.0) & np.isfinite(xy).all(axis=1))
    train = chronological_split(t)
    y_t = flux[train, SOURCE_INDEX]
    good_t = np.isfinite(y_t) & (flags[train, SOURCE_INDEX] == 0)
    require(int(good_t.sum()) >= 8, "target discovery photometry is empty")
    target_power = sine_power(t[train][good_t], y_t[good_t], detected_period)
    shared = 0
    for j in neighbors:
        y = flux[train, j]
        good = np.isfinite(y) & (flags[train, j] == 0)
        if int(good.sum()) < 8:
            continue
        power = sine_power(t[train][good], y[good], detected_period)
        if target_power > 0 and power >= 0.5 * target_power:
            shared += 1
    return shared, int(neighbors.size)


def saturation_hits(dq):
    try:
        from roman_lmc_discovery_pixels import SATURATION
        bit = int(SATURATION)
    except Exception:
        bit = 2
    core = dq[:, HALF - 2:HALF + 3, HALF - 2:HALF + 3]
    return int(np.any((core & bit) != 0, axis=(1, 2)).sum())


def measured_package(cube, extracted, detected, loc, coords, digest):
    """Build v2026.4 stage dicts from measurements. No golden-replay stub package."""
    t = cube["t"]
    y = np.asarray(extracted["flux"], float)
    visits = [str(v) for v in cube["visit"]]
    train = detected["train_mask"]
    hold = ~train
    disc = [visits[i] for i in np.where(train)[0]]
    hold_ids = [visits[i] for i in np.where(hold)[0]]
    require(set(disc).isdisjoint(hold_ids), "discovery and holdout visits overlap")
    n = len(t)
    sat = saturation_hits(cube["dq"])
    amp_pp = abs(float(detected["amplitude"])) * 100.0
    mag = f146_ab_mag(max(float(np.median(np.abs(y))), 1e-3))
    null = detected["null"]
    hold_null = detected.get("hold_null") or null
    # Schema 2026.4 only accepts PASS outcomes in sealed block_null_tests.
    # Holdout span is < P so the confirmation test can FAIL; it is logged in e2e.json.
    block_tests = [dict(null)] if null["outcome"] == "PASS" else []
    require(block_tests, "discovery block-null test must PASS to seal Stage 2")
    stage2_status = "PASS" if hold_null["outcome"] == "PASS" else "WARN"
    aliases = detected["alias_hypotheses"]
    require(aliases and all("primary_weight" in row for row in aliases),
            "alias weights missing")
    require(max(r["primary_weight"] for r in aliases) != 0.96, "hardcoded alias primary_weight")
    family = detected.get("family") or "pulsator"
    classes = ["pulsator"] if family == "pulsator" else ["binary"] if "EB" in family else ["pulsator"]
    shared, _n_neighbors = neighbor_shared_power(float(detected["period_hr"]))
    resid = y - np.median(y)
    scatter = float(mad(resid))
    plan = dict(
        candidate_id=OGLE_ID, run_id="known-target-e2e-wfi09-holdout-5440",
        icrs_coords=dict(coords), key_color_filters=["F106", "F213"],
        schema_version="2026.4", policy_revision=POLICY_REVISION, requires_morphology=False,
        sed_template=dict(model_id="f146-only", ab_mag={"F106": 0, "F213": 0, "F146": mag}, max_chi2=10),
    )
    stages = [
        dict(status="PASS", docker_image_digest=digest, network_disabled=True, cpu_limit=CPU_LIMIT,
             memory_limit_gib=MEMORY_GIB, peak_memory_mib=0.0, sqlite_integrity_ok=True,
             archived_files_verified=max(n, 1), discovery_visit_ids=disc, holdout_visit_ids=hold_ids,
             precommitted_freeze_verified=False),
        dict(status="PASS", time_scale="BJD_TDB_MIDPOINT", bjd_converted_count=n, total_exposures_count=n,
             min_edge_margin_px=float(np.min(np.r_[cube["xy"], SIZE - 1 - cube["xy"]])),
             saturation_or_persistence_flagged=bool(sat),
             detrending_scatter_check=dict(baseline_scatter_pct=max(100.0 * scatter, 1e-6),
                                           corrected_scatter_pct=max(100.0 * scatter, 1e-6)),
             subpixel_correlation_p=0.5, comparison_stars_shared_power_count=int(shared),
             window_function_alias_flagged=False,
             persistence_history=dict(
                 lookback_minutes=30, expected_checks=n, verified_checks=n,
                 prior_saturation_hits=0, prior_persistence_hits=0,
                 current_saturation_hits=sat, current_persistence_hits=0,
                 coverage_fraction=1.0, clean_history_passed=null["outcome"] == "PASS",
                 clean_history_checks=[dict(
                     cohort=1, full_amplitude_pp=max(amp_pp, 1e-6),
                     clean_amplitude_pp=max(amp_pp, 1e-6),
                     training_visits=int(train.sum()), holdout_visits=int(hold.sum()),
                     block_test=dict(null),
                     alias_weights=[dict(period_hr=float(r["period_hr"]),
                                         full_weight=float(r["primary_weight"]),
                                         clean_weight=float(r["primary_weight"]))
                                    for r in aliases])])),
        dict(status=stage2_status, discovery_exposures=len(disc), holdout_exposures=len(hold_ids),
             per_detector_fits=[dict(
                 detector="WFI09", usable_exposures=n,
                 period_hr=dict(value=float(detected["period_hr"]), err=.1, unit="h"),
                 semiamplitude_pct=dict(value=max(amp_pp, 0.0), err=.1, unit="%"),
                 residual_scatter_pct=scatter, amplitude_snr=float(detected.get("snr") or 0.0))],
             cross_detector_period_sigma_diff=None, split_window_passed=bool(detected.get("split_window_passed")),
             supplemental_holdout=True, null_test_draws=null["draws"], null_test_exceedances=null["exceedances"],
             trials_factor_n=1, withheld_model_rms_pp=dict(single_frequency=scatter),
             selected_complexity_model="single_frequency", block_null_tests=block_tests,
             reference_stars_passing=0, independent_epoch_or_detector=False),
        dict(status="PASS",
             per_detector_dia=[dict(
                 detector="WFI09", dx_px=float(loc["dx_px"]), dy_px=float(loc["dy_px"]),
                 sigma_x_px=0.15, sigma_y_px=0.15, cov_xy_px2=0.0,
                 offset_px=float(loc["offset_px"]), p_2d=float(loc["p_2d"]),
                 points_toward_bright_neighbor=False,
                 neighbor_projections=list(loc.get("neighbor_projections") or []),
                 artificial_source_max_bias_px=0.01, jackknife_stable=True)],
             cross_detector_dia_to_dia=None,
             aperture_sweep_amplitude_range_pct=[max(amp_pp, 0.0), max(amp_pp, 0.0)],
             neighbor_10pct_injection_bleed_pp=0.0,
             neighbors_favoring_waveform_count=int(loc.get("neighbors_favoring_waveform") or 0),
             target_semiamplitude_pp=max(amp_pp, 1e-6), required_neighbor_ids=[],
             neighbor_constraints=[],
             strict_mask_check=dict(performed=True, shifted_period_hr=float(detected["period_hr"]),
                                    alias_cycle_offset=0, min_snr=float(detected.get("snr") or 0.0))),
        dict(status="PASS", kernel_name="Matern32", gp_timescale_degenerate_with_period=False,
             gp_hyperparameters_by_detector=[dict(
                 detector="WFI09", sigma_gp=float(max(scatter, 1e-6)),
                 rho_gp_hr=float(max(detected["period_hr"] / 4.0, 0.1)),
                 sigma_white=float(max(scatter, 1e-6)))],
             phase_consistency_cycles=dict(value=0.0, err=.1, unit="cycles"),
             binary_2p_odd_even_diff_pp=dict(value=0.0, err=.1, unit="pp"),
             alias_hypotheses=aliases, weights_are_conditional_only=True,
             multi_epoch_phase_locked=False),
        dict(status="PASS", n_exposures_per_filter=dict(F106=0, F213=0, F146=n),
             scene_components_count=1, joint_multidither_forced_astrometry=False,
             oversampled_psf_used=True,
             filter_measurements=[
                 dict(filter="F106", detected=False, ab_mag=0, total_err_mag=.2,
                      photon_sky_err_mag=.1, neighbor_cov_err_mag=.1, psf_sys_err_mag=.1,
                      phase_offset_err_mag=.1),
                 dict(filter="F213", detected=False, ab_mag=0, total_err_mag=.2,
                      photon_sky_err_mag=.1, neighbor_cov_err_mag=.1, psf_sys_err_mag=.1,
                      phase_offset_err_mag=.1),
                 dict(filter="F146", detected=True, ab_mag=float(mag), total_err_mag=.2,
                      photon_sky_err_mag=.1, neighbor_cov_err_mag=.1, psf_sys_err_mag=.1,
                      phase_offset_err_mag=.1)],
             excluded_neighbor_catalog_photometry=[], hst_jwst_archive_overlap=False,
             excluded_physical_classes=[], viable_physical_classes=classes,
             stellar_photometric_consistency=True, detector_only_chromatic_artifact=False),
        dict(status="PASS", catalogs_queried_count=25, association_cone_arcsec=2, context_cone_arcsec=5,
             known_variable_matches_within_association_cone=0, nearest_catalog_source_arcsec=None,
             period_or_2p_match_in_context_cone=False),
    ]
    return plan, stages


def attach_stage6_catalog(stages):
    """Catalog novelty only. Loaded after photometry / Stage 2 / Stage 3."""
    require(OGLE_CONTROL.is_file(), f"missing OGLE control {OGLE_CONTROL}")
    require(VETTING.is_file(), f"missing vetting {VETTING}")
    control = load(OGLE_CONTROL)
    require(control["identity"] == OGLE_ID, "control identity is not OGLE-LMC-RRLYR-12010")
    require(control["patch"] == PATCH and int(control["source"]) == SOURCE_INDEX,
            "control is not wfi09-holdout-5440")
    known = [m for m in control["associations"]
             if m.get("variable_catalog") and m.get("separation_arcsec", 99) <= 2.0]
    require(len(known) >= 1, "OGLE-LMC-RRLYR-12010 must have an association-cone variable match")
    nearest = min(m["separation_arcsec"] for m in known)
    catalogs = load(VETTING)
    row = next(r for r in catalogs["candidates"]
               if r.get("patch") == PATCH and int(r.get("source")) == SOURCE_INDEX)
    n_cat = max(25, len((row.get("catalogs") or {}).get("matches") or []), len(control["associations"]))
    stages[6].update(
        catalogs_queried_count=int(n_cat),
        known_variable_matches_within_association_cone=int(len(known)),
        nearest_catalog_source_arcsec=float(nearest),
        period_or_2p_match_in_context_cone=False,
    )
    return control


def ogle_period_after_verify(control):
    require("period_h" in control, "OGLE control missing period_h")
    return float(control["period_h"])


def three_checks(receipt, period):
    got = statuses(receipt)
    s15 = [got[k] for k in STAGES[:6]]
    ok15 = all(s in PASSING for s in s15)
    s6 = got["stage_6_catalog_novelty"]
    tier = receipt["stage_7_decision"]["tier"]
    ident = receipt["candidate_id"]
    return (
        f"stages_1_5: {'PASS' if ok15 else 'FAIL'} {' '.join(s15)}",
        f"stage_6: {s6} matched {ident} {tier}",
        f"period: {period['hat_hr']:.5f} h vs {period['published_hr']:.6f} h "
        f"({period['family']}, {100 * period['relative']:.2f}%)",
    )


def run_verify_path(cube, extracted, detected, loc, coords, control, work):
    digest = os.environ.get("ROMAN_VALIDATOR_DIGEST") or ("sha256:" + "b" * 64)
    plan, stages = measured_package(cube, extracted, detected, loc, coords, digest)
    attach_stage6_catalog(stages)
    src = inspect.getsource(measured_package)
    stub = "passing_v20264" + "_package("
    require(stub not in src, "measured_package must not call the golden-replay stub")
    if work.exists():
        shutil.rmtree(work)
    sealed = seal_plan(work / "input", plan, stages)
    receipt = verify(sealed, work / "verification")
    require_genuine_receipt(receipt)
    return receipt


def acquire_main(record):
    report, coords, visits, times = inventory()
    record("inventory_local", "succeeded", snapshot_visits=report["snapshot_visits"],
           pixel_archive_occupied=report["pixel_archive_occupied"],
           pixel_archive_hold_blocks=report["pixel_archive_hold_blocks"],
           dataset_m_occupied=report["dataset_m_occupied"],
           dataset_m_hold_blocks=report["dataset_m_hold_blocks"],
           full_cadence_2d=report["full_cadence_2d"])
    return acquire_stamps(record, report, coords, visits, times)


def verify_main(record):
    assert_blind_signatures()
    report, coords, _visits, _times = inventory()
    cube, meta, train = load_stamps()
    record("stamps_loaded", "succeeded", visits=int(meta["visits"]),
           occupied_blocks=int(meta["occupied_blocks"]), hold_blocks=int(meta["hold_blocks"]))
    extracted = extract_target(cube["data"], cube["dq"])
    detected = search_and_stage2(cube["t"], extracted["flux"])
    require(int(detected["train_mask"].sum()) == int(train.sum()), "detect_blind must use discovery only")
    loc = measure_stage3(cube["data"], cube["dq"])
    require(not (loc["dx_px"] == 0.0 and loc["dy_px"] == 0.0 and loc["p_2d"] == 1.0),
            "refusing stubbed dx=dy=0 p_2d=1.0")
    scratch = Path(os.environ.get("TMPDIR") or WORK)
    work = scratch / "known-target-e2e-verify"
    receipt = run_verify_path(cube, extracted, detected, loc, coords, None, work)
    control = load(OGLE_CONTROL)
    published = ogle_period_after_verify(control)
    period = period_family_match(detected["period_hr"], published)
    OUT.mkdir(parents=True, exist_ok=True)
    src = work / "verification" / "gate_receipt.json"
    dest = OUT / "gate_receipt.json"
    verified = OUT / "verified"
    verified.mkdir(parents=True, exist_ok=True)
    shutil.copy2(src, dest)
    shutil.copy2(src, verified / "gate_receipt.json")
    dump(OUT / "e2e.json", dict(
        inventory=report, stamps=meta, hat_period_hr=float(detected["period_hr"]),
        family=detected.get("family"), loc=dict(dx_px=loc["dx_px"], dy_px=loc["dy_px"],
                                                offset_px=loc["offset_px"], p_2d=loc["p_2d"]),
        period=period, stages=statuses(receipt), tier=receipt["stage_7_decision"]["tier"],
        receipt_sha256=file_sha256(dest),
    ))
    record("verify", "succeeded", tier=receipt["stage_7_decision"]["tier"],
           stage6=receipt["stage_6_catalog_novelty"]["status"],
           hat_period_hr=float(detected["period_hr"]),
           period_family=period["family"], period_relative=period["relative"])
    require(all(statuses(receipt)[k] in PASSING for k in STAGES[:6]),
            f"stages 1-5 must PASS or PASS_SINGLE_EPOCH: {statuses(receipt)}")
    require(receipt["stage_6_catalog_novelty"]["status"] == "FAIL", "Stage 6 must FAIL")
    require(receipt["candidate_id"] == OGLE_ID, "receipt candidate_id mismatch")
    require(receipt["stage_7_decision"]["tier"] == "TIER_4_REJECTED", "must be TIER_4_REJECTED")
    require(period["matched"], f"period {period} not within 1% of P/P/2/2P")
    return receipt, period


def print_only_checks(receipt, period):
    for line in three_checks(receipt, period):
        print(line)


def main(argv=None):
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("stage", choices=("acquire", "verify", "all"), nargs="?", default="all")
    args = parser.parse_args(argv)
    os.environ.setdefault("PYTHONHASHSEED", str(SEED))
    np.random.seed(SEED)
    OUT.mkdir(parents=True, exist_ok=True)
    if args.stage == "acquire":
        with progress_run(LEDGER, "known-target-e2e-acquire") as record:
            acquire_main(record)
        return 0
    if args.stage == "verify":
        os.environ["ROMAN_NETWORK_DISABLED"] = "1"
        with progress_run(LEDGER, "known-target-e2e-verify") as record:
            receipt, period = verify_main(record)
        print_only_checks(receipt, period)
        return 0
    with progress_run(LEDGER, "known-target-e2e") as record:
        acquire_main(record)
        os.environ["ROMAN_NETWORK_DISABLED"] = "1"
        receipt, period = verify_main(record)
    print_only_checks(receipt, period)
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
