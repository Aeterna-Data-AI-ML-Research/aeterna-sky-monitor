#!/usr/bin/env python3
"""Whole-archive watcher for public Roman images at MAST. Reads the catalog only, never image files.

It asks two questions of every program: what is new since the last run, and where has the same
sky been photographed more than once. Repeats are counted from detector footprints on a sky grid,
because counting pointing centres misses mosaics whose shifted exposures overlap.

    watch_mast_archive.py run                     update the local copy and print what changed
    watch_mast_archive.py freeze NAME ...         write a frozen list of exposures for a study

Exit status: 0 nothing new, 2 new exposures (or the first run), 1 incomplete or failed query.
"""
from __future__ import annotations

import argparse
import hashlib
import json
import math
import re
import sqlite3
import statistics
import struct
import sys
from collections import Counter, defaultdict
from concurrent.futures import ThreadPoolExecutor
from datetime import datetime, timezone
from pathlib import Path
from urllib.request import urlopen

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / "scripts"))

from mast_tap import QueryIncomplete, mjd_to_utc, tap_rows  # noqa: E402

LEVEL2 = "obs_collection='ROMAN' AND calib_level=2"
SAFE = re.compile(r"^[A-Za-z0-9._-]+$")


def _safe(value):
    text = str(value)
    if not SAFE.fullmatch(text):
        raise QueryIncomplete(f"Refusing catalog value {text!r}")
    return text

IMAGING = re.compile(r"F\d{3}")
OBS_RE = re.compile(r"r(\d{19})_(\d{4})_(wfi\d{2})_([a-z0-9]+)")
STORE = ROOT / "tmp/roman-archive-watch/watch.sqlite3"
REPORTS = ROOT / "outputs/roman-archive-watch"
DATASETS = ROOT / "configs/datasets"
FIELDS = ROOT / "configs/monitored_fields.json"
DATASET_SCHEMA = "roman-dataset-1"

STEP = 0.05               # Grid spacing in degrees. A detector is about 0.125 degrees wide.
EPOCH_GAP = 30 / 1440     # Days. Exposures further apart than this count as separate epochs.
MAXREC = 100_000
WORKERS = 3               # Parallel catalog queries. Kept low out of courtesy to the archive.
DENSE_EXPOSURES = 40      # The time-series engine needs at least 40 measurements per star.
DENSE_SPAN_H = 3.0
FEW_VISIT_EPOCHS = 5      # Across all filters, or
FEW_VISIT_SAME_FILTER = 3  # in one filter.
MIN_CELLS = 4             # Smaller patches are the ragged edges of a dither pattern.
KINDS = ("dense", "few-visit", "one-pass")
KIND_TEXT = {
    "dense": "Dense time series",
    "few-visit": "Few visits, often several filters",
    "one-pass": "One pass",
}

SCHEMA = """
CREATE TABLE IF NOT EXISTS run (
    id INTEGER PRIMARY KEY, checked_at TEXT NOT NULL, report TEXT NOT NULL);
CREATE TABLE IF NOT EXISTS exposure (
    obs_id TEXT PRIMARY KEY, program TEXT NOT NULL, filter TEXT NOT NULL, detector TEXT NOT NULL,
    t_min REAL NOT NULL, exptime REAL, corners BLOB NOT NULL, first_run INTEGER NOT NULL);
CREATE INDEX IF NOT EXISTS exposure_group ON exposure (program, filter);
"""


# Catalog reads

def survey(opener=urlopen):
    """Every program and filter at MAST, with how many detector files it has."""
    rows = tap_rows(
        "SELECT proposal_id, filters, COUNT(DISTINCT obs_id) AS n, MIN(t_min) AS t_first, MAX(t_min) AS t_last "
        f"FROM dbo.obspointing WHERE {LEVEL2} GROUP BY proposal_id, filters", 5000, opener=opener)
    return {(row["proposal_id"] or "", row["filters"] or ""):
            dict(files=int(row["n"]), first=float(row["t_first"]), last=float(row["t_last"])) for row in rows}


def titles(opener=urlopen):
    rows = tap_rows("SELECT proposal_id, MIN(obs_title) AS title FROM dbo.obspointing "
                    f"WHERE {LEVEL2} GROUP BY proposal_id", 5000, opener=opener)
    return {row["proposal_id"] or "": (row["title"] or "").strip() for row in rows}


def parse_region(text):
    """Corner coordinates from 'POLYGON ra dec ra dec ...', with right ascension made continuous."""
    words = str(text or "").split()
    if not words or words[0].upper() != "POLYGON":
        return None
    try:
        values = [float(word) for word in words[1:] if word.upper() != "ICRS"]
    except ValueError:
        return None
    if len(values) < 8 or len(values) % 2 or not all(map(math.isfinite, values)):
        return None
    corners = list(zip(values[0::2], values[1::2]))
    if corners[0] == corners[-1]:
        corners.pop()
    if len(corners) != 4:
        return None
    start = corners[0][0]
    return [(start + (ra - start + 180) % 360 - 180, dec) for ra, dec in corners]


def fetch_group(program, optical, opener=urlopen):
    """All detector exposures of one program and filter, keyed by observation name."""
    found = {}
    for row in tap_rows(
            "SELECT obs_id, t_min, t_exptime, s_region FROM dbo.obspointing "
            f"WHERE {LEVEL2} AND proposal_id='{_safe(program)}' AND filters='{_safe(optical)}'", MAXREC, opener=opener):
        name = OBS_RE.fullmatch(row["obs_id"].lower())
        corners = parse_region(row["s_region"])
        if name is None:
            raise QueryIncomplete(f"Unparsed observation name {row['obs_id']!r}")
        if corners is None:
            raise QueryIncomplete(f"Unusable footprint for {row['obs_id']}")
        found[row["obs_id"]] = (float(row["t_min"]), float(row["t_exptime"] or "nan"), name[3].upper(), corners)
    return found


# Local copy of the catalog

def connect(path=STORE):
    path.parent.mkdir(parents=True, exist_ok=True)
    db = sqlite3.connect(path, timeout=5, isolation_level=None)
    db.executescript(SCHEMA)
    return db


def image_groups(groups):
    return {key: row for key, row in groups.items() if key[0] and IMAGING.fullmatch(key[1])}


def refresh(db, groups, run_id, opener=urlopen, step=lambda text: None):
    """Re-read every group whose file count differs from the local copy. Returns what was added and removed."""
    have = {(program, optical): (count, first, last) for program, optical, count, first, last in
            db.execute("SELECT program, filter, COUNT(*), MIN(t_min), MAX(t_min) FROM exposure GROUP BY program, filter")}
    wanted = image_groups(groups)
    stale = sorted(key for key, row in wanted.items()
                   if have.get(key, (0, None, None)) != (row["files"], row["first"], row["last"]))
    added, removed = Counter(), Counter()
    for key in set(have) - set(wanted):
        removed[key] = have[key][0]
        db.execute("DELETE FROM exposure WHERE program=? AND filter=?", key)
    step(f"2/4 reading footprints for {len(stale)} of {len(wanted)} program and filter groups")
    with ThreadPoolExecutor(WORKERS) as pool:
        for key, rows in zip(stale, pool.map(lambda item: fetch_group(*item, opener=opener), stale)):
            if len(rows) < wanted[key]["files"]:
                raise QueryIncomplete(
                    f"Program {key[0]} {key[1]}: {len(rows)} rows, the archive lists {wanted[key]['files']}")
            known = {name for name, in db.execute("SELECT obs_id FROM exposure WHERE program=? AND filter=?", key)}
            gone = known - set(rows)
            db.executemany("DELETE FROM exposure WHERE obs_id=?", [(name,) for name in gone])
            fresh = [(name, *key, detector, start, exptime, struct.pack("<8d", *sum(corners, ())), run_id)
                     for name, (start, exptime, detector, corners) in rows.items() if name not in known]
            db.executemany("INSERT INTO exposure VALUES (?,?,?,?,?,?,?,?)", fresh)
            if fresh:
                added[key] = len(fresh)
            if gone:
                removed[key] = len(gone)
    return added, removed


# Repeat map

def grid_row(dec):
    return math.floor((dec + 90) / STEP)


def row_columns(row):
    """Number of grid columns in a row, so that cells keep about the same width on the sky."""
    return max(1, round(360 * math.cos(math.radians((row + .5) * STEP - 90)) / STEP))


def cell_position(cell):
    row, column = cell
    return (column + .5) * 360 / row_columns(row), (row + .5) * STEP - 90


def inside(corners, x, y):
    result = False
    for (x1, y1), (x2, y2) in zip(corners, corners[1:] + corners[:1]):
        if (y1 > y) != (y2 > y) and x < (x2 - x1) * (y - y1) / (y2 - y1) + x1:
            result = not result
    return result


def covered_cells(corners):
    """Grid cells whose centre lies inside a detector footprint."""
    decs = [dec for _ra, dec in corners]
    ras = [ra for ra, _dec in corners]
    for row in range(grid_row(min(decs)), grid_row(max(decs)) + 1):
        columns = row_columns(row)
        width = 360 / columns
        dec = (row + .5) * STEP - 90
        for column in range(math.floor(min(ras) / width), math.floor(max(ras) / width) + 1):
            if inside(corners, (column + .5) * width, dec):
                yield row, column % columns


def epochs(times):
    """Groups of exposures separated by more than EPOCH_GAP. Times must be sorted."""
    return 1 + sum(b - a > EPOCH_GAP for a, b in zip(times, times[1:])) if times else 0


def cell_kind(by_filter):
    for times in by_filter.values():
        if len(times) >= DENSE_EXPOSURES and 24 * (times[-1] - times[0]) >= DENSE_SPAN_H:
            return "dense"
    if epochs(sorted(t for times in by_filter.values() for t in times)) >= FEW_VISIT_EPOCHS:
        return "few-visit"
    if any(epochs(times) >= FEW_VISIT_SAME_FILTER for times in by_filter.values()):
        return "few-visit"
    return "one-pass"


def clusters(cells):
    """Groups of cells that touch, allowing one empty cell for the gaps between detectors."""
    left = set(cells)
    while left:
        queue = [left.pop()]
        group = []
        while queue:
            cell = queue.pop()
            group.append(cell)
            ra, _dec = cell_position(cell)
            for row in range(cell[0] - 2, cell[0] + 3):
                if not 0 <= row < 180 / STEP:
                    continue
                columns = row_columns(row)
                centre = math.floor(ra / 360 * columns)
                for offset in range(-2, 3):
                    near = (row, (centre + offset) % columns)
                    if near in left:
                        left.remove(near)
                        queue.append(near)
        yield group


def summary(times_by_cell):
    """Typical repeat statistics over the better-covered half of a region."""
    top = max(map(len, times_by_cell))
    deep = [times for times in times_by_cell if 2 * len(times) >= top]
    median = statistics.median
    return dict(
        exposures=round(median(map(len, deep))), exposures_max=top,
        epochs=round(median(map(epochs, deep))),
        span_h=round(24 * median(times[-1] - times[0] for times in deep), 1),
        longest_gap_h=round(24 * median(max((b - a for a, b in zip(times, times[1:])), default=0) for times in deep), 1),
    )


def sky_centre(cells):
    x = y = z = 0.
    for cell in cells:
        ra, dec = map(math.radians, cell_position(cell))
        x += math.cos(dec) * math.cos(ra)
        y += math.cos(dec) * math.sin(ra)
        z += math.sin(dec)
    return math.degrees(math.atan2(y, x)) % 360, math.degrees(math.atan2(z, math.hypot(x, y)))


def separation(ra1, dec1, ra2, dec2):
    a1, d1, a2, d2 = map(math.radians, (ra1, dec1, ra2, dec2))
    h = math.sin((d2 - d1) / 2) ** 2 + math.cos(d1) * math.cos(d2) * math.sin((a2 - a1) / 2) ** 2
    return math.degrees(2 * math.asin(min(1, math.sqrt(h))))


def ecliptic_latitude(ra, dec):
    tilt, a, d = map(math.radians, (23.4393, ra, dec))
    return math.degrees(math.asin(math.sin(d) * math.cos(tilt) - math.cos(d) * math.sin(tilt) * math.sin(a)))


def points(region):
    """Ordering aid only: repeats first, then time span, filters and how little others watch the field."""
    value = {"dense": 50, "few-visit": 30, "one-pass": 10}[region["kind"]]
    value += min(20, 2 * math.log2(max(1, region["all_filters"]["exposures"])))
    value += min(10, region["all_filters"]["epochs"])
    value += min(5, len(region["filters"]))
    value += 0 if region["monitored_by"] else 15
    return round(value, 1)


def program_regions(rows, run_id, fields):
    """Repeat regions of one program. Rows are (filter, time, exposure seconds, corners, first run)."""
    cells = defaultdict(lambda: defaultdict(set))
    fresh = defaultdict(set)
    seconds = defaultdict(list)
    for optical, start, exptime, corners, first_run in rows:
        flat = struct.unpack("<8d", corners)
        if max(map(abs, flat[1::2])) > 89:
            continue          # The grid breaks down at the poles. Roman has no images there so far.
        if math.isfinite(exptime or math.nan):
            seconds[optical].append(exptime)
        for cell in covered_cells(list(zip(flat[0::2], flat[1::2]))):
            cells[cell][optical].add(start)
            if first_run == run_id:
                fresh[cell].add((optical, start))
    kinds = defaultdict(list)
    for cell, by_filter in cells.items():
        cells[cell] = {optical: sorted(times) for optical, times in by_filter.items()}
        kinds[cell_kind(cells[cell])].append(cell)
    regions = []
    for kind in KINDS:
        for group in clusters(kinds[kind]):
            if len(group) < MIN_CELLS:
                continue
            ra, dec = sky_centre(group)
            optical = sorted({name for cell in group for name in cells[cell]})
            merged = [sorted(t for times in cells[cell].values() for t in times) for cell in group]
            region = dict(
                kind=kind, ra=round(ra, 3), dec=round(dec, 3), area_deg2=round(len(group) * STEP ** 2, 2),
                first=min(times[0] for times in merged), last=max(times[-1] for times in merged),
                all_filters=summary(merged),
                filters={name: dict(summary([cells[cell][name] for cell in group if name in cells[cell]]),
                                    exposure_s=round(statistics.median(seconds[name]), 1) if seconds[name] else None)
                         for name in optical},
                new_exposures=len(set().union(*(fresh.get(cell, ()) for cell in group))),
                ecliptic_latitude=round(ecliptic_latitude(ra, dec), 1),
                monitored_by=[row["name"] for row in fields
                              if separation(ra, dec, row["ra"], row["dec"]) <= row["radius"]],
            )
            region["points"] = points(region)
            regions.append((region, group))
    return regions


def repeat_map(db, run_id, names, fields, baseline):
    found, where = [], defaultdict(set)
    for program, in db.execute("SELECT DISTINCT program FROM exposure ORDER BY program").fetchall():
        rows = db.execute("SELECT filter, t_min, exptime, corners, first_run FROM exposure WHERE program=?", (program,))
        for region, group in program_regions(rows, run_id, fields):
            for cell in group:
                where[cell].add(program)
            found.append((dict(program=program, title=names.get(program, ""), **region), group))
    regions = []
    for region, group in found:
        region["also_in_programs"] = sorted(set().union(*(where[cell] for cell in group)) - {region["program"]})
        for key in ("first", "last"):
            region[key] = utc(region[key])
        if baseline:
            region["new_exposures"] = None
        regions.append(region)
    return sorted(regions, key=lambda row: (KINDS.index(row["kind"]), -row["points"], row["program"], row["ra"]))


# Reports

def utc(mjd):
    return mjd_to_utc(mjd).strftime("%Y-%m-%dT%H:%M:%SZ")


def build_report(db, groups, names, added, removed, run_id, baseline, now, fields):
    regions = repeat_map(db, run_id, names, fields, baseline)
    other = Counter()
    for (program, optical), row in groups.items():
        if not IMAGING.fullmatch(optical):
            other[optical or "none"] += row["files"]
    previous = db.execute("SELECT checked_at FROM run ORDER BY id DESC LIMIT 1").fetchone()
    return dict(
        schema="roman-archive-watch-1", checked_at=now.strftime("%Y-%m-%dT%H:%M:%SZ"),
        previous_check=previous[0] if previous else None, baseline=baseline,
        programs=len({program for program, _optical in groups if program}),
        detector_files=sum(row["files"] for row in groups.values()),
        image_files=sum(row["files"] for row in image_groups(groups).values()),
        other_files=dict(sorted(other.items())),
        added=[] if baseline else [dict(program=program, title=names.get(program, ""), filter=optical, files=count)
                                   for (program, optical), count in sorted(added.items())],
        removed=[dict(program=program, filter=optical, files=count)
                 for (program, optical), count in sorted(removed.items())],
        newest=utc(max(row["last"] for row in groups.values())),
        regions=regions, downloaded=False,
    )


def region_line(region):
    everything = region["all_filters"]
    parts = [f"  {region['program']}  {region['ra']:.2f} {region['dec']:+.2f}  {region['area_deg2']:g} sq deg  "
             f"{everything['exposures']} exposures in {everything['epochs']} epochs over {everything['span_h']:g} h  "
             + ", ".join(f"{name}×{row['exposures']}" for name, row in region["filters"].items())]
    notes = []
    if region["new_exposures"]:
        notes.append(f"{region['new_exposures']} new exposures")
    if abs(region["ecliptic_latitude"]) < 10:
        notes.append(f"near the ecliptic ({region['ecliptic_latitude']:+.0f}°), good for asteroids")
    if region["also_in_programs"]:
        notes.append("same sky in program " + ", ".join(region["also_in_programs"]))
    if region["monitored_by"]:
        notes.append("already watched: " + "; ".join(region["monitored_by"]))
    if notes:
        parts.append("      " + " · ".join(notes))
    return parts


def render(report, limit=15):
    lines = [f"Roman archive watch · {report['checked_at']}",
             f"{report['programs']} programs, {report['detector_files']:,} detector files, "
             f"{report['image_files']:,} of them images. Newest exposure {report['newest']}.",
             "Catalog only. No images were downloaded.", ""]
    regions = report["regions"]
    if report["baseline"]:
        lines.append("First run on this computer. Everything below is the starting point, so nothing is marked new.")
    elif report["added"]:
        lines.append(f"New since {report['previous_check']}:")
        lines += [f"  {row['program']}  {row['filter']}  {row['files']:,} detector files  {row['title'][:70]}"
                  for row in report["added"]]
        touched = [row for row in regions if row["new_exposures"] and row["kind"] != "one-pass"]
        if touched:
            lines += ["", "Repeated sky that gained exposures:"]
            lines += [line for row in touched[:limit] for line in region_line(row)]
    else:
        lines.append(f"Nothing new since {report['previous_check']}.")
    for row in report["removed"]:
        lines.append(f"  Withdrawn: {row['files']} files of program {row['program']} {row['filter']}")
    for kind in KINDS[:2]:
        rows = [row for row in regions if row["kind"] == kind]
        lines += ["", f"{KIND_TEXT[kind]}: {len(rows)} regions" + (f", first {limit}" if len(rows) > limit else "")]
        lines += [line for row in rows[:limit] for line in region_line(row)]
    single = [row for row in regions if row["kind"] == "one-pass"]
    lines += ["", f"One pass: {len(single)} regions, {sum(row['area_deg2'] for row in single):,.0f} sq deg"]
    return "\n".join(lines) + "\n"


def write_whole(path, text):
    """Write beside the target, then rename, so a reader never sees half a file."""
    path.parent.mkdir(parents=True, exist_ok=True)
    staged = path.with_name(path.name + ".part")
    staged.write_text(text)
    staged.replace(path)


def run(store=STORE, reports=REPORTS, opener=urlopen, now=None, step=lambda text: None):
    """One check. The local copy changes only if the whole check, including its report, succeeds."""
    now = now or datetime.now(timezone.utc)
    fields = json.loads(FIELDS.read_text())["fields"]
    db = connect(store)
    try:
        db.execute("BEGIN IMMEDIATE")
        try:
            last = db.execute("SELECT MAX(id) FROM run").fetchone()[0]
            run_id, baseline = (last or 0) + 1, last is None
            step("1/4 counting files in every program")
            groups, names = survey(opener), titles(opener)
            added, removed = refresh(db, groups, run_id, opener, step)
            step("3/4 mapping repeated sky")
            report = build_report(db, groups, names, added, removed, run_id, baseline, now, fields)
            step("4/4 writing the report")
            stamp = now.strftime("%Y%m%dT%H%M%SZ")
            write_whole(reports / f"{stamp}.json", json.dumps(report, indent=1) + "\n")
            write_whole(reports / f"{stamp}.txt", render(report, limit=100))
            db.execute("INSERT INTO run VALUES (?,?,?)", (run_id, report["checked_at"], f"{stamp}.json"))
            db.execute("COMMIT")
        except BaseException:
            db.execute("ROLLBACK")
            raise
    finally:
        db.close()
    return report


# Frozen exposure lists

def exposures_digest(exposures):
    return hashlib.sha256(json.dumps(exposures, sort_keys=True, separators=(",", ":")).encode()).hexdigest()


def load_dataset(path):
    """A frozen exposure list, checked against its own digest."""
    row = json.loads(Path(path).read_text())
    if row.get("schema") != DATASET_SCHEMA or row["count"] != len(row["exposures"]):
        raise ValueError(f"{path} is not a {DATASET_SCHEMA} file")
    if exposures_digest(row["exposures"]) != row["exposures_sha256"]:
        raise ValueError(f"{path} was edited after it was frozen")
    return row


def covers(flat, ra, dec):
    """Whether a stored footprint holds a position, also across 0 degrees of right ascension."""
    return inside(list(zip(flat[0::2], flat[1::2])), flat[0] + (ra - flat[0] + 180) % 360 - 180, dec)


def freeze(name, program, optical, detector, ra, dec, radius, store=STORE, folder=DATASETS, now=None):
    """Write one frozen list: a detector near a position, or with ANY every detector image that covers it."""
    if not re.fullmatch(r"[a-z0-9][a-z0-9-]{2,60}", name):
        raise ValueError("Dataset names use lower-case letters, digits and dashes")
    if not store.is_file():
        raise ValueError("Run the watcher first. It builds the local catalog copy this reads.")
    db = connect(store)
    try:
        rows = db.execute("SELECT obs_id, t_min, exptime, corners FROM exposure "
                          "WHERE program=? AND filter=? AND (detector=? OR ?='ANY') ORDER BY t_min, obs_id",
                          (program, optical, detector, detector)).fetchall()
        checked = db.execute("SELECT MAX(checked_at) FROM run").fetchone()[0]
    finally:
        db.close()
    exposures = []
    for obs_id, start, exptime, corners in rows:
        flat = struct.unpack("<8d", corners)
        centre = sum(flat[0::2]) / 4 % 360, sum(flat[1::2]) / 4
        if covers(flat, ra, dec) if detector == "ANY" else separation(*centre, ra, dec) <= radius:
            exposures.append(dict(obs_id=obs_id, t_min=start, exptime=exptime,
                                  ra=round(centre[0], 6), dec=round(centre[1], 6)))
    if not exposures:
        raise ValueError("No exposures match that program, filter, detector and position")
    path = folder / f"{name}.json"
    if path.exists():
        raise ValueError(f"{path.name} already exists. Frozen lists are never overwritten")
    dataset = dict(
        schema=DATASET_SCHEMA, name=name, source="MAST", program=program, filter=optical, detector=detector, level=2,
        frozen_at=(now or datetime.now(timezone.utc)).strftime("%Y-%m-%dT%H:%M:%SZ"), catalog_checked_at=checked,
        selection=dict(ra=ra, dec=dec, covering=True) if detector == "ANY" else dict(ra=ra, dec=dec, radius_deg=radius),
        count=len(exposures),
        first=utc(exposures[0]["t_min"]), last=utc(exposures[-1]["t_min"]),
        exposures_sha256=exposures_digest(exposures), exposures=exposures)
    write_whole(path, json.dumps(dataset, indent=1) + "\n")
    return path, dataset


def parse_args(argv=None):
    parser = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    commands = parser.add_subparsers(dest="command", required=True)
    check = commands.add_parser("run", help="Update the local catalog copy and print what changed")
    check.add_argument("--json", action="store_true", help="Print the full report as JSON")
    check.add_argument("--limit", type=int, default=15, help="Regions to print in each group, 1 to 200")
    hold = commands.add_parser("freeze", help="Write a frozen list of exposures for a study")
    hold.add_argument("name")
    hold.add_argument("--program", required=True)
    hold.add_argument("--filter", required=True)
    hold.add_argument("--detector", required=True, help="Such as WFI09, or any: every detector image that covers the position")
    hold.add_argument("--near", nargs=2, type=float, metavar=("RA", "DEC"), required=True)
    hold.add_argument("--radius", type=float, default=0.3, help="Degrees from that position to the detector centre (not used with any)")
    return parser.parse_args(argv)


def main(argv=None):
    args = parse_args(argv)
    try:
        if args.command == "freeze":
            path, dataset = freeze(args.name, args.program, args.filter.upper(), args.detector.upper(),
                                   *args.near, args.radius)
            print(f"{path}: {dataset['count']} exposures, {dataset['first']} to {dataset['last']}")
            return 0
        if not 1 <= args.limit <= 200:
            raise ValueError("--limit must be between 1 and 200")
        report = run(step=lambda text: print(f"Step {text}", file=sys.stderr, flush=True))
    except sqlite3.OperationalError as exc:
        print(f"Archive watch failed: {exc}. Another check may be running.", file=sys.stderr)
        return 1
    except (OSError, ValueError, QueryIncomplete) as exc:
        print(f"Archive watch failed: {exc}", file=sys.stderr)
        return 1
    sys.stdout.write(json.dumps(report, indent=1) + "\n" if args.json else render(report, args.limit))
    return 2 if report["baseline"] or report["added"] else 0


if __name__ == "__main__":
    raise SystemExit(main())
