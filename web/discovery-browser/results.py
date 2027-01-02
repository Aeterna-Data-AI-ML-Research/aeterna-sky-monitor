"""Read the sealed archives that finished scans leave on this computer."""
from __future__ import annotations

import csv
import hashlib
import io
import json
import os
import re
from pathlib import Path

ARCHIVES = {
    "ranking": "roman-lmc-variability-ranking",
    "stars": "roman-lmc-star-checks",
    "catalog_rank": "roman-catalog-search",
    "few_visit": "roman-catalog-search",
    "movers": "roman-catalog-search",
    "movers_again": "roman-catalog-search",
    "stamp_checks": "roman-stamp-checks",
    "star_catalogs": "roman-lmc-star-check-catalogs",
    "class_search": "roman-lmc-class-search",
    "nonperiodic": "roman-lmc-nonperiodic",
    "transits": "roman-lmc-night",
    "offcenter": "roman-lmc-offcenter",
}
KINDS = set(ARCHIVES) | {"known_asteroids", "stellar"}
RUN_RE = re.compile(r"^\d{8}T\d{6}Z$")
ASTEROID_RE = re.compile(r"^tracks-[a-z0-9-]+-(\d{8}T\d{6}Z)\.json$")
MAX_ROWS = 200


def outputs_root():
    return Path(os.environ.get("ROMAN_OUTPUTS_ROOT") or Path(os.environ.get("ROMAN_REPO_ROOT", "/repo")) / "outputs")


def sweep_root():
    return Path(os.environ.get("ROMAN_17DET_STORAGE_ROOT", "/Volumes/RomanSweep"))


def _kind_of_catalog(summary):
    if isinstance(summary.get("datasets"), dict) or summary.get("tracks_sha256"):
        return "movers_again"
    if summary.get("tracks") is not None and summary.get("detections") is not None:
        return "movers"
    if isinstance(summary.get("datasets"), list):
        return "few_visit"
    if summary.get("dataset") and "review" in summary:
        return "catalog_rank"
    return None


def _sealed(folder):
    return folder.is_dir() and (folder / "SHA256SUMS").is_file()


def runs(kind):
    """Finished runs, newest first. A folder counts once it holds its checksum list."""
    if kind not in KINDS:
        raise ValueError("No saved results for this scan")
    if kind == "known_asteroids":
        root = outputs_root() / "roman-known-asteroids"
        if not root.is_dir():
            return []
        found = []
        for path in root.iterdir():
            match = ASTEROID_RE.fullmatch(path.name)
            if match and not path.name.startswith("._"):
                found.append(match.group(1))
        return sorted(set(found), reverse=True)
    if kind == "stellar":
        root = sweep_root() / "archives" / "stellar-search"
        if not root.is_dir():
            return []
        return sorted((path.name for path in root.iterdir()
                       if RUN_RE.fullmatch(path.name) and (path / "SHA256SUMS").is_file()), reverse=True)
    root = outputs_root() / ARCHIVES[kind]
    if not root.is_dir():
        return []
    names = []
    for path in root.iterdir():
        name = path.name[len("ogle-control-"):] if path.name.startswith("ogle-control-") else path.name
        if not RUN_RE.fullmatch(name) or path.name.startswith("._"):
            continue
        if kind == "nonperiodic" and path.name.startswith("ogle-control-"):
            continue
        if kind in {"catalog_rank", "few_visit", "movers", "movers_again"}:
            summary = path / "summary.json"
            if not _sealed(path) or not summary.is_file():
                continue
            try:
                if _kind_of_catalog(json.loads(summary.read_text())) != kind:
                    continue
            except (OSError, json.JSONDecodeError, ValueError):
                continue
        elif kind == "class_search":
            if not (path / "summary.json").is_file() and not (path / "holdout_scores.json").is_file():
                continue
        elif kind in {"transits", "offcenter"}:
            if not path.is_dir():
                continue
        elif not _sealed(path):
            continue
        names.append(path.name if kind != "nonperiodic" else path.name)
    return sorted(names, reverse=True)


def newest(kind):
    return next(iter(runs(kind)), None) if kind in KINDS else None


def _sealed_text(folder, name):
    """File contents, refused if they no longer match the archive's checksum list."""
    sums = dict(reversed(line.split("  ", 1)) for line in (folder / "SHA256SUMS").read_text().splitlines() if line)
    payload = (folder / name).read_bytes()
    if sums.get(name) != hashlib.sha256(payload).hexdigest():
        raise ValueError(f"{folder.name}/{name} no longer matches its checksum")
    return payload.decode()


def _rows(folder, name, sealed=True):
    text = _sealed_text(folder, name) if sealed and (folder / "SHA256SUMS").is_file() else (folder / name).read_text()
    return list(csv.DictReader(io.StringIO(text)))


def _stat(label, value):
    return dict(label=label, value=value)


def load(kind, run=""):
    names = runs(kind)
    run = run or (names[0] if names else "")
    if not run:
        return dict(kind=kind, runs=[], run=None)
    if run not in names:
        raise ValueError("Unknown run")
    if kind == "known_asteroids":
        folder = outputs_root() / "roman-known-asteroids"
        path = next(folder.glob(f"tracks-*-{run}.json"))
        report = json.loads(path.read_text())
        rows = report.get("tracks_checked") or []
        known = sum(1 for row in rows if row.get("result") == "KNOWN")
        return dict(kind=kind, runs=names[:30], run=run, folder=f"outputs/roman-known-asteroids/{path.name}",
                    note=f"{known} of {len(rows)} tracks match a known asteroid. This lookup is not a discovery.",
                    stats=[_stat("Tracks", len(rows)), _stat("Known matches", known),
                           _stat("Known in field", report.get("known_in_field"))],
                    columns=["name", "result", "nearest", "off_arcsec"], rows=rows[:MAX_ROWS])
    if kind == "stellar":
        folder = sweep_root() / "archives" / "stellar-search" / run
        report, files = {}, []
        try:
            files = [p.name for p in folder.iterdir() if not p.name.startswith("._")]
            report_path = folder / "stellar_archived_events_report.json"
            if report_path.is_file():
                report = json.loads(report_path.read_text())
        except OSError as exc:
            return dict(kind=kind, runs=names[:30], run=run, folder=str(folder),
                        note=f"Stellar search archive could not be read: {exc}",
                        stats=[_stat("Run", run)], columns=[], rows=[])
        return dict(kind=kind, runs=names[:30], run=run, folder=str(folder),
                    note="Stellar search archive. Exploratory; a catalog match is not a new discovery.",
                    stats=[_stat("Files", len(files))],
                    columns=list(report)[:6] if isinstance(report, dict) else [],
                    rows=[report] if isinstance(report, dict) and report else [])
    folder = outputs_root() / ARCHIVES[kind] / run
    base = dict(kind=kind, runs=names[:30], run=run, folder=f"outputs/{ARCHIVES[kind]}/{run}")
    if kind == "ranking":
        summary = json.loads(_sealed_text(folder, "summary.json"))
        rows = list(csv.DictReader(io.StringIO(_sealed_text(folder, "review.csv"))))
        review = summary["review"]
        return dict(base, settings=(summary.get("settings") or {}).get("values"), stars=summary["stars_ranked"],
                    changed=(summary.get("settings") or {}).get("changed", []),
                    review=len(rows), by_chance=review["structured_expected_by_chance"], seconds=summary["wall_seconds"],
                    columns=["name", "score", "discovery_score", "holdout_score", "search_peak_h", "points",
                             "earlier_disposition"],
                    rows=rows[:MAX_ROWS])
    if kind == "stars":
        report = json.loads(_sealed_text(folder, "pixel_checks.json"))
        return dict(base, settings=report["settings"], rows=[
            dict(name=name, **entry["verdict"]) for name, entry in report["stars"].items() if "verdict" in entry])
    if kind == "catalog_rank":
        summary = json.loads(_sealed_text(folder, "summary.json"))
        rows = _rows(folder, "review.csv")
        return dict(base, note=f"{summary.get('review')} stars to review in {summary.get('dataset')}. Exploratory.",
                    stats=[_stat("Exposures", summary.get("exposures")), _stat("To review", summary.get("review")),
                           _stat("Seconds", summary.get("wall_seconds"))],
                    columns=["rank", "name", "score", "points", "search_peak_h"], rows=rows[:MAX_ROWS])
    if kind == "few_visit":
        summary = json.loads(_sealed_text(folder, "summary.json"))
        rows = _rows(folder, "candidates.csv") if (folder / "candidates.csv").is_file() else []
        return dict(base, note=f"Few-visit search: {summary.get('passed')} passed, {summary.get('significant')} significant. Exploratory.",
                    stats=[_stat("Sources", summary.get("sources_matched")), _stat("Passed", summary.get("passed")),
                           _stat("Significant", summary.get("significant")), _stat("Seconds", summary.get("wall_seconds"))],
                    columns=list(rows[0])[:6] if rows else ["name"], rows=rows[:MAX_ROWS])
    if kind == "movers":
        summary = json.loads(_sealed_text(folder, "summary.json"))
        rows = _rows(folder, "tracks.csv") if (folder / "tracks.csv").is_file() else []
        return dict(base, note=f"{summary.get('tracks')} moving-object tracks in {summary.get('dataset')}. Exploratory.",
                    stats=[_stat("Tracks", summary.get("tracks")), _stat("Detections", summary.get("detections")),
                           _stat("Seconds", summary.get("wall_seconds"))],
                    columns=["name", "rate_arcsec_per_hour", "detections", "grade"], rows=rows[:MAX_ROWS])
    if kind == "movers_again":
        summary = json.loads(_sealed_text(folder, "summary.json"))
        rows = _rows(folder, "seen_again.csv") if (folder / "seen_again.csv").is_file() else []
        seen = sum(1 for row in rows if row.get("result") == "SEEN_AGAIN")
        return dict(base, note=f"{seen} track sightings were seen again. Exploratory.",
                    stats=[_stat("Rows", len(rows)), _stat("Seen again", seen), _stat("Seconds", summary.get("wall_seconds"))],
                    columns=["name", "dataset", "result", "detections"], rows=rows[:MAX_ROWS])
    if kind == "stamp_checks":
        summary = json.loads(_sealed_text(folder, "summary.json"))
        if (folder / "stars.csv").is_file():
            rows = _rows(folder, "stars.csv")
            columns = ["name", "verdict", "change_percent", "significance"]
        else:
            rows = _rows(folder, "objects.csv") if (folder / "objects.csv").is_file() else []
            columns = list(rows[0])[:5] if rows else ["name"]
        checked = summary.get("stars") or summary.get("objects") or {}
        return dict(base, note=f"Pixel check of {summary.get('dataset')}. Exploratory.",
                    stats=[_stat("Checked", len(checked) if isinstance(checked, dict) else checked),
                           _stat("Seconds", summary.get("wall_seconds"))],
                    columns=columns, rows=rows[:MAX_ROWS])
    if kind == "star_catalogs":
        summary = json.loads(_sealed_text(folder, "remote_summary.json")) if (folder / "remote_summary.json").is_file() else {}
        stars = sorted(path.name for path in folder.iterdir() if path.is_dir() and not path.name.startswith("._"))
        return dict(base, note=f"Catalog roster for {len(stars)} stars. Sends positions only.",
                    stats=[_stat("Stars", len(stars))], columns=["name"], rows=[dict(name=name) for name in stars],
                    summary=summary)
    if kind == "class_search":
        summary = json.loads((folder / "summary.json").read_text()) if (folder / "summary.json").is_file() else {}
        hold = json.loads((folder / "holdout_scores.json").read_text()) if (folder / "holdout_scores.json").is_file() else []
        rows = hold[:MAX_ROWS] if isinstance(hold, list) else []
        return dict(base, note=f"Class search shortlist {summary.get('shortlist', 'saved')}. Flares stay off.",
                    stats=[_stat("Shortlist", summary.get("shortlist")), _stat("Ready", summary.get("ready")),
                           _stat("Holdout rows", len(hold) if isinstance(hold, list) else 0)],
                    columns=list(rows[0])[:5] if rows and isinstance(rows[0], dict) else [], rows=rows)
    if kind == "nonperiodic":
        summary = json.loads(_sealed_text(folder, "summary.json"))
        alerts = json.loads(_sealed_text(folder, "alerts.json")) if (folder / "alerts.json").is_file() else []
        rows = alerts if isinstance(alerts, list) else []
        return dict(base, note=f"{len(rows)} non-periodic alerts. Exploratory.",
                    stats=[_stat("Alerts", len(rows)), _stat("Patches", len(summary.get("patches") or []))],
                    columns=list(rows[0])[:5] if rows and isinstance(rows[0], dict) else [], rows=rows[:MAX_ROWS])
    if kind == "transits":
        summary = json.loads((folder / "summary.json").read_text()) if (folder / "summary.json").is_file() else {}
        return dict(base, note=f"Transit run {summary.get('status', 'saved')}.",
                    stats=[_stat("Status", summary.get("status")), _stat("Stage", summary.get("current_stage")),
                           _stat("Seconds", summary.get("elapsed_seconds"))],
                    columns=[], rows=[])
    summary = json.loads((folder / "summary.json").read_text()) if (folder / "summary.json").is_file() else {}
    files = sorted(path.name for path in folder.iterdir() if path.suffix in {".json", ".svg", ".csv"} and not path.name.startswith("._"))
    return dict(base, note="Off-center search archive. Exploratory.",
                stats=[_stat("Files", len(files)), _stat("Evaluated", summary.get("evaluated"))],
                columns=["name"], rows=[dict(name=name) for name in files])
