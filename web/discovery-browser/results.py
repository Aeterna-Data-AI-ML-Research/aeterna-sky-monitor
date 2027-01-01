"""Read the sealed archives that the ranking and the star checks leave in outputs/."""
from __future__ import annotations

import csv
import hashlib
import io
import json
import os
import re
from pathlib import Path

ARCHIVES = {"ranking": "roman-lmc-variability-ranking", "stars": "roman-lmc-star-checks"}
RUN_RE = re.compile(r"^\d{8}T\d{6}Z$")
MAX_ROWS = 200


def outputs_root():
    return Path(os.environ.get("ROMAN_OUTPUTS_ROOT") or Path(os.environ.get("ROMAN_REPO_ROOT", "/repo")) / "outputs")


def runs(kind):
    """Finished runs, newest first. A folder counts once it holds its checksum list."""
    if kind not in ARCHIVES:
        raise ValueError("No saved results for this scan")
    root = outputs_root() / ARCHIVES[kind]
    if not root.is_dir():
        return []
    return sorted((path.name for path in root.iterdir()
                   if RUN_RE.fullmatch(path.name) and (path / "SHA256SUMS").is_file()), reverse=True)


def newest(kind):
    return next(iter(runs(kind)), None) if kind in ARCHIVES else None


def _sealed_text(folder, name):
    """File contents, refused if they no longer match the archive's checksum list."""
    sums = dict(reversed(line.split("  ", 1)) for line in (folder / "SHA256SUMS").read_text().splitlines() if line)
    payload = (folder / name).read_bytes()
    if sums.get(name) != hashlib.sha256(payload).hexdigest():
        raise ValueError(f"{folder.name}/{name} no longer matches its checksum")
    return payload.decode()


def load(kind, run=""):
    names = runs(kind)
    run = run or (names[0] if names else "")
    if not run:
        return dict(kind=kind, runs=[], run=None)
    if run not in names:
        raise ValueError("Unknown run")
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
    report = json.loads(_sealed_text(folder, "pixel_checks.json"))
    return dict(base, settings=report["settings"], rows=[
        dict(name=name, **entry["verdict"]) for name, entry in report["stars"].items() if "verdict" in entry])
