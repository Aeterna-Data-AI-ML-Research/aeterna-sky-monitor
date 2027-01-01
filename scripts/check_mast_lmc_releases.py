#!/usr/bin/env python3
"""Catalog-only check for new Roman LMC MAST Level-2 cal.asdf listings.

Queries the Roman search API (same client as web/discovery-browser/sources.py)
and MAST CAOM TAP (same endpoint as scripts/known_objects_phase_a.py). Compares
those listings with official visit CSVs, local manifests, and the last-known
Dataset M/Q inventory in configs/mast_lmc_inventory.json. Listings stay "new"
until --accept records them there. Does not download ASDF science pixels.

Exit status: 0 nothing new, 2 new catalog listings, 1 incomplete or failed query.
"""
from __future__ import annotations

import argparse
import csv
import hashlib
import io
import json
import os
import re
import sys
from collections import Counter, defaultdict
from datetime import datetime, timedelta, timezone
from pathlib import Path
from urllib.error import HTTPError, URLError
from urllib.parse import urlencode
from urllib.request import Request, urlopen
from zoneinfo import ZoneInfo

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / "web/discovery-browser"))

import sources  # noqa: E402

TAP = "https://mast.stsci.edu/vo-tap/api/v0.1/caom/sync"
OFFICIAL = {
    "M": (
        "https://roman-docs.stsci.edu/files/278176851/278176858/1/1796739026355/visits_M.csv",
        ROOT / "tmp/roman-independent-transits/metadata/visits_M.csv",
        ROOT / "outputs/roman-independent-transits/metadata/visits_M.csv",
    ),
    "Q": (
        "https://roman-docs.stsci.edu/files/278176851/278176854/1/1796739026232/visits_Q.csv",
        ROOT / "tmp/roman-independent-transits/metadata/visits_Q.csv",
        ROOT / "outputs/roman-independent-transits/metadata/visits_Q.csv",
    ),
}
ZONE = ZoneInfo("Asia/Jerusalem")
MJD_EPOCH = datetime(1858, 11, 17, tzinfo=timezone.utc)
OBS_RE = re.compile(r"^r(\d{19})_(\d{4})_(wfi\d{2})_([a-z0-9]+)$", re.I)
# After Dataset M TAP t_max (2026-11-30 20:36:14 UTC).
MJD_AFTER_DATASET_M = 61374.86
LMC_RA = (75.0, 90.0)
LMC_DEC = (-70.5, -68.0)
MANIFESTS = (
    ROOT / "data/roman-dense-lmc/manifest.json",
    ROOT / "data/roman-lmc-cadence/manifest.json",
    ROOT / "data/lmc-sample/manifest.json",
    ROOT / "data/lmc-holdout/manifest.json",
    ROOT / "data/roman-lmc-repeat/manifest.json",
)
INVENTORY = ROOT / "configs/mast_lmc_inventory.json"
LAST_INVENTORY = json.loads(INVENTORY.read_text())
IMAGING_FILTER = re.compile(r"F\d{3}")


class QueryIncomplete(RuntimeError):
    """MAST returned a truncated or unusable catalog page."""


def now_jerusalem():
    return datetime.now(ZONE)


def mjd_to_utc(value):
    return MJD_EPOCH + timedelta(days=float(value))


def jerusalem(stamp):
    if stamp.tzinfo is None:
        stamp = stamp.replace(tzinfo=timezone.utc)
    return stamp.astimezone(ZONE).strftime("%Y-%m-%d %H:%M:%S Asia/Jerusalem (UTC+2)")


def sha256_bytes(payload):
    return hashlib.sha256(payload).hexdigest()


def _program_id(visit):
    return visit[:5].lstrip("0") or "0"


def parse_obs(obs_id):
    match = OBS_RE.fullmatch(str(obs_id))
    if match is None:
        raise QueryIncomplete(f"Unparsed ROMAN obs_id {obs_id!r}")
    visit, exposure, detector, filt = match.groups()
    optical = filt.upper()
    if optical.startswith("F") and optical[1:].isdigit():
        optical = f"F{optical[1:]}"
    return {
        "visit": visit,
        "exposure": exposure,
        "detector": detector.upper(),
        "filter": optical,
        "program": _program_id(visit),
        "product": f"{obs_id}_cal.asdf",
    }


def http_get(url, timeout=90, headers=None, opener=urlopen):
    request = Request(url, headers=headers or {"Accept": "text/csv"})
    try:
        with opener(request, timeout=timeout) as response:
            return response.read()
    except HTTPError as exc:
        raise QueryIncomplete(f"HTTP {exc.code} for {url.split('?', 1)[0]}") from None
    except (URLError, TimeoutError, OSError) as exc:
        raise QueryIncomplete(f"{type(exc).__name__} for {url.split('?', 1)[0]}") from None


def tap_rows(query, maxrec, opener=urlopen, allow_empty=False):
    params = urlencode(
        dict(REQUEST="doQuery", LANG="ADQL", FORMAT="csv", MAXREC=str(maxrec), QUERY=query)
    )
    body = http_get(f"{TAP}?{params}", timeout=120, opener=opener)
    text = body.decode("utf-8-sig")
    if "QUERY_STATUS" in text and "ERROR" in text:
        raise QueryIncomplete(f"TAP error: {text[:300]}")
    rows = list(csv.DictReader(io.StringIO(text)))
    if not rows and not allow_empty:
        raise QueryIncomplete(f"TAP returned no rows for {query[:80]}")
    if len(rows) >= maxrec:
        raise QueryIncomplete(f"TAP hit MAXREC={maxrec} and may be incomplete")
    return rows


def summarize_obs(rows):
    visits = set()
    detectors = Counter()
    filters = Counter()
    programs = Counter()
    products = []
    t_min = []
    t_max = []
    for row in rows:
        parsed = parse_obs(row["obs_id"])
        parsed["program"] = _program_id(parsed["visit"])
        visits.add(parsed["visit"])
        detectors[parsed["detector"]] += 1
        filters[parsed["filter"]] += 1
        programs[parsed["program"]] += 1
        products.append(parsed["product"])
        if row.get("t_min"):
            t_min.append(float(row["t_min"]))
        if row.get("t_max"):
            t_max.append(float(row["t_max"]))
    return {
        "rows": len(rows),
        "visits": len(visits),
        "visit_ids": sorted(visits),
        "detectors": dict(sorted(detectors.items())),
        "filters": dict(sorted(filters.items())),
        "programs": dict(sorted(programs.items())),
        "products": products,
        "t_min_utc": mjd_to_utc(min(t_min)).strftime("%Y-%m-%dT%H:%M:%SZ") if t_min else None,
        "t_max_utc": mjd_to_utc(max(t_max)).strftime("%Y-%m-%dT%H:%M:%SZ") if t_max else None,
        "t_min_jerusalem": jerusalem(mjd_to_utc(min(t_min))) if t_min else None,
        "t_max_jerusalem": jerusalem(mjd_to_utc(max(t_max))) if t_max else None,
        "wfi09": detectors.get("WFI09", 0),
    }


def official_csv(dataset, opener=urlopen):
    url, tmp_path, out_path = OFFICIAL[dataset]
    live = http_get(url, timeout=60, headers={"Accept": "text/csv, */*"}, opener=opener)
    local_path = tmp_path if tmp_path.is_file() else out_path
    if not local_path.is_file():
        raise QueryIncomplete(f"Local {dataset} visit list missing")
    local = local_path.read_bytes()
    visits = []
    with io.StringIO(local.decode("utf-8-sig")) as stream:
        for row in csv.DictReader(stream):
            if row.get("exposure_type") == "WFI_IMAGE":
                visits.append(row["visit_id"])
    return {
        "dataset": dataset,
        "url": url,
        "local_path": str(local_path),
        "live_sha256": sha256_bytes(live),
        "local_sha256": sha256_bytes(local),
        "live_matches_local": sha256_bytes(live) == sha256_bytes(local),
        "visits": len(visits),
    }


def search_program(program):
    names = sources.fetch_program(program)
    if not names:
        raise QueryIncomplete(f"Roman search API listed no F146 detector files for program {program}")
    detectors = Counter()
    visits = set()
    wfi09 = 0
    for name in names:
        parsed = sources.browser._parse_product(name)
        if parsed is None:
            raise QueryIncomplete(f"Roman search API returned an unparsed product {name!r}")
        visit_id, _exposure = sources._observation(name)
        visits.add(visit_id)
        detectors[parsed["detector"]] += 1
        if parsed["detector"] == "WFI09":
            wfi09 += 1
    return {
        "program": program,
        "files": len(names),
        "visits": len(visits),
        "detectors": dict(sorted(detectors.items())),
        "wfi09": wfi09,
        "names": names,
    }


def manifest_summary(path):
    payload = json.loads(path.read_text())
    if isinstance(payload, list):
        rows = payload
    elif isinstance(payload, dict):
        rows = payload.get("visits") or payload.get("verified") or payload.get("requested") or []
    else:
        rows = []
    visits = []
    detectors = Counter()
    for row in rows:
        if not isinstance(row, dict):
            continue
        visit = row.get("visit")
        if not visit:
            continue
        visits.append(str(visit))
        detector = str(row.get("detector") or "").upper() or "?"
        filt = str(row.get("filter") or "").upper() or "?"
        detectors[(detector, filt)] += 1
    return {
        "path": str(path),
        "rows": len(visits),
        "visits": len(set(visits)),
        "detectors": {f"{det} {filt}": n for (det, filt), n in sorted(detectors.items())},
    }


def local_cal_asdf():
    try:
        sources.browser._source_downloads_cached.cache_clear()
        if sources.browser.data_root() is None:
            os.environ.setdefault("ROMAN_REPO_ROOT", str(ROOT))
            sources.browser._source_downloads_cached.cache_clear()
        names = sources.browser.local_product_names()
    finally:
        sources.browser._source_downloads_cached.cache_clear()
    by = Counter()
    for name in names:
        parsed = sources.browser._parse_product(name)
        if parsed:
            by[(parsed["program"], parsed["detector"], parsed["filter"])] += 1
    return {
        "files": len(names),
        "groups": {f"{prog} {det} {filt}": n for (prog, det, filt), n in sorted(by.items())},
    }


def tap_program_f146(program, opener=urlopen):
    like = f"r0{int(program):04d}%_0001_wfi%_f146"
    query = (
        "SELECT obs_id, MIN(t_min) AS t_min, MAX(t_max) AS t_max "
        "FROM ivoa.obscore WHERE obs_collection='ROMAN' AND calib_level=2 "
        f"AND obs_id LIKE '{like}' GROUP BY obs_id"
    )
    return summarize_obs(tap_rows(query, maxrec=40000, opener=opener))


def tap_later_lmc(opener=urlopen):
    query = (
        "SELECT obs_id, MIN(t_min) AS t_min, MAX(t_max) AS t_max, "
        "AVG(s_ra) AS s_ra, AVG(s_dec) AS s_dec "
        "FROM ivoa.obscore WHERE obs_collection='ROMAN' AND calib_level=2 "
        f"AND s_ra BETWEEN {LMC_RA[0]} AND {LMC_RA[1]} "
        f"AND s_dec BETWEEN {LMC_DEC[0]} AND {LMC_DEC[1]} "
        f"AND t_min > {MJD_AFTER_DATASET_M} GROUP BY obs_id"
    )
    rows = tap_rows(query, maxrec=5000, opener=opener, allow_empty=True)
    # COUNT(*)=0 still returns one row; GROUP BY with no matches may error above.
    parsed = []
    for row in rows:
        item = parse_obs(row["obs_id"])
        item["t_min_utc"] = mjd_to_utc(row["t_min"]).strftime("%Y-%m-%dT%H:%M:%SZ")
        item["t_max_utc"] = mjd_to_utc(row["t_max"]).strftime("%Y-%m-%dT%H:%M:%SZ")
        item["ra"] = float(row["s_ra"])
        item["dec"] = float(row["s_dec"])
        parsed.append(item)
    by_program = defaultdict(list)
    for item in parsed:
        by_program[item["program"]].append(item)
    summaries = {}
    for prog, items in sorted(by_program.items()):
        visits = sorted({row["visit"] for row in items})
        summaries[prog] = {
            "visits": len(visits),
            "visit_ids": visits,
            "detector_products": len(items),
            "filters": dict(sorted(Counter(row["filter"] for row in items).items())),
            "wfi09": sum(row["detector"] == "WFI09" for row in items),
            "t_min_utc": min(row["t_min_utc"] for row in items),
            "t_max_utc": max(row["t_max_utc"] for row in items),
        }
    return parsed, summaries


def unseen_images(later, last):
    """Later sky images that no earlier --accept recorded. Darks, grism and prism frames are not images."""
    seen = set(last["later_products"])
    return [item for item in later
            if IMAGING_FILTER.fullmatch(item["filter"]) and item["product"] not in seen]


def compare(tap_m, tap_q, search_m, search_q, official_m, official_q, unseen, last=LAST_INVENTORY):
    new = []
    if official_m["visits"] != last["official_m_visits"]:
        new.append(f"official Dataset M visits {official_m['visits']} vs last {last['official_m_visits']}")
    if official_q["visits"] != last["official_q_visits"]:
        new.append(f"official Dataset Q visits {official_q['visits']} vs last {last['official_q_visits']}")
    if official_m["live_sha256"] != last["visits_M_sha256"]:
        new.append("official visits_M.csv hash changed")
    if official_q["live_sha256"] != last["visits_Q_sha256"]:
        new.append("official visits_Q.csv hash changed")
    if tap_m["visits"] != last["mast_m_f146_visit_ids"]:
        new.append(f"MAST 1018 F146 visits {tap_m['visits']} vs last {last['mast_m_f146_visit_ids']}")
    if tap_m["rows"] != last["mast_m_f146_detector_rows"]:
        new.append(f"MAST 1018 F146 detector rows {tap_m['rows']} vs last {last['mast_m_f146_detector_rows']}")
    if tap_m["wfi09"] != last["mast_m_f146_wfi09"]:
        new.append(f"MAST 1018 F146 WFI09 {tap_m['wfi09']} vs last {last['mast_m_f146_wfi09']}")
    if tap_q["visits"] != last["mast_q_f146_visit_ids"]:
        new.append(f"MAST 1006 F146 visits {tap_q['visits']} vs last {last['mast_q_f146_visit_ids']}")
    if tap_q["rows"] != last["mast_q_f146_detector_rows"]:
        new.append(f"MAST 1006 F146 detector rows {tap_q['rows']} vs last {last['mast_q_f146_detector_rows']}")
    if tap_q["wfi09"] != last["mast_q_f146_wfi09"]:
        new.append(f"MAST 1006 F146 WFI09 {tap_q['wfi09']} vs last {last['mast_q_f146_wfi09']}")
    if search_m["files"] != tap_m["rows"]:
        new.append(f"Roman search 1018 F146 files {search_m['files']} != TAP {tap_m['rows']}")
    if search_q["files"] != tap_q["rows"]:
        new.append(f"Roman search 1006 F146 files {search_q['files']} != TAP {tap_q['rows']}")
    for (program, optical), count in sorted(Counter((item["program"], item["filter"]) for item in unseen).items()):
        new.append(f"{count} LMC-field {optical} detector products after Dataset M (program {program})")
    return new


def run_check(opener=urlopen, search=search_program, last=LAST_INVENTORY, step=lambda text: None):
    checked_at = now_jerusalem()
    step("1/4 official visit lists")
    official_m = official_csv("M", opener=opener)
    official_q = official_csv("Q", opener=opener)
    step("2/4 MAST listings of programs 1018 and 1006")
    tap_m = tap_program_f146("1018", opener=opener)
    tap_q = tap_program_f146("1006", opener=opener)
    step("3/4 MAST listings of every program near the LMC")
    later, later_visits = tap_later_lmc(opener=opener)
    step("4/4 MAST product search")
    search_m = search("1018")
    search_q = search("1006")
    manifests = [manifest_summary(path) for path in MANIFESTS if path.is_file()]
    local = local_cal_asdf()
    unseen = unseen_images(later, last)
    new = compare(tap_m, tap_q, search_m, search_q, official_m, official_q, unseen, last)
    return {
        "checked_at": jerusalem(checked_at),
        "last_inventory_as_of": f"{last['as_of']} {last['zone']}",
        "last_inventory": {k: v for k, v in last.items() if k != "later_products"},
        "new_listings": new,
        "official": {"M": official_m, "Q": official_q},
        "tap": {
            "1018_f146": {k: v for k, v in tap_m.items() if k not in {"visit_ids", "products"}},
            "1006_f146": {k: v for k, v in tap_q.items() if k not in {"visit_ids", "products"}},
            "after_dataset_m": {
                "detector_products": len(later),
                "image_products": sorted(item["product"] for item in later
                                         if IMAGING_FILTER.fullmatch(item["filter"])),
                "new_image_products": len(unseen),
                "programs": later_visits,
                "sample": [
                    {
                        "program": item["program"],
                        "visit": item["visit"],
                        "detector": item["detector"],
                        "filter": item["filter"],
                        "product": item["product"],
                        "t_min_utc": item["t_min_utc"],
                        "ra": round(item["ra"], 5),
                        "dec": round(item["dec"], 5),
                    }
                    for item in unseen[:12]
                ],
            },
        },
        "search_api": {
            "1018_f146": {k: v for k, v in search_m.items() if k != "names"},
            "1006_f146": {k: v for k, v in search_q.items() if k != "names"},
        },
        "local_manifests": manifests,
        "local_cal_asdf": local,
        "downloaded": False,
    }


def render(report):
    lines = [
        f"MAST LMC release check · {report['checked_at']}",
        f"Last inventory: {report['last_inventory_as_of']}",
        "Catalog/TAP/CAOM only. No ASDF download.",
        "",
    ]
    if report["new_listings"]:
        lines.append("New catalog listings:")
        lines.extend(f"  - {item}" for item in report["new_listings"])
    else:
        lines.append("Nothing new. Dataset M 1018 F146 and Dataset Q 1006 F146 match the last inventory.")
    lines.append("")
    tap_m = report["tap"]["1018_f146"]
    tap_q = report["tap"]["1006_f146"]
    last = report["last_inventory"]
    lines.extend([
        "Program / detector / filter / visits vs last inventory:",
        f"  1018 M F146  visits {tap_m['visits']} (last {last['mast_m_f146_visit_ids']})  "
        f"rows {tap_m['rows']} (last {last['mast_m_f146_detector_rows']})  "
        f"WFI09 {tap_m['wfi09']} (last {last['mast_m_f146_wfi09']})",
        f"  1006 Q F146  visits {tap_q['visits']} (last {last['mast_q_f146_visit_ids']})  "
        f"rows {tap_q['rows']} (last {last['mast_q_f146_detector_rows']})  "
        f"WFI09 {tap_q['wfi09']} (last {last['mast_q_f146_wfi09']})",
        f"  Official M visits {report['official']['M']['visits']} (last {last['official_m_visits']}); "
        f"Q {report['official']['Q']['visits']} (last {last['official_q_visits']})",
        "",
        "Newest public TAP times:",
        f"  1018 F146  {tap_m['t_min_jerusalem']} → {tap_m['t_max_jerusalem']}",
        f"  1006 F146  {tap_q['t_min_jerusalem']} → {tap_q['t_max_jerusalem']}",
        "",
        "Official visit CSV hashes (live STScI vs local):",
        f"  M live={report['official']['M']['live_sha256'][:12]}… "
        f"local={report['official']['M']['local_sha256'][:12]}… "
        f"match={report['official']['M']['live_matches_local']}",
        f"  Q live={report['official']['Q']['live_sha256'][:12]}… "
        f"local={report['official']['Q']['local_sha256'][:12]}… "
        f"match={report['official']['Q']['live_matches_local']}",
        "",
        "Local vs MAST:",
        f"  Local top-level *_cal.asdf under data/: {report['local_cal_asdf']['files']}",
    ])
    for row in report["local_manifests"]:
        lines.append(f"  {Path(row['path']).relative_to(ROOT)}  {row['visits']} visits / {row['rows']} rows")
    later = report["tap"]["after_dataset_m"]
    if later["detector_products"]:
        lines.append("")
        lines.append("After Dataset M at LMC coordinates (on MAST, not in local visit CSVs unless listed):")
        lines.append(f"  {later['detector_products']} unique detector products, "
                     f"{len(later['image_products'])} of them images, {later['new_image_products']} new")
        for prog, info in later["programs"].items():
            lines.append(
                f"  PID {prog}: {info['visits']} visits, {info['detector_products']} products, "
                f"{'/'.join(info['filters'])}, WFI09 {info['wfi09']}, {info['t_min_utc']} → {info['t_max_utc']}"
            )
            lines.append(f"    visits: {', '.join(info['visit_ids'])}")
        for item in later["sample"]:
            lines.append(
                f"  {item['product']}  {item['t_min_utc']}  "
                f"ra={item['ra']} dec={item['dec']}"
            )
    lines.append("")
    lines.append("Roman search API F146 detector files: "
                 f"1018={report['search_api']['1018_f146']['files']} "
                 f"1006={report['search_api']['1006_f146']['files']}")
    return "\n".join(lines) + "\n"


def parse_args(argv=None):
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--json", action="store_true", help="Print machine-readable JSON")
    parser.add_argument(
        "--output",
        type=Path,
        help="Write the JSON report here. Refuses paths under outputs/roman-verification/",
    )
    parser.add_argument("--accept", action="store_true",
                        help="Record these listings in the inventory so later runs stop reporting them")
    parser.add_argument("--inventory", type=Path, default=INVENTORY, help="Last accepted inventory")
    return parser.parse_args(argv)


def accepted_inventory(report, now=None):
    """The inventory that makes this report's listings the new baseline."""
    tap_m, tap_q = report["tap"]["1018_f146"], report["tap"]["1006_f146"]
    official = report["official"]
    return {
        "as_of": (now or now_jerusalem()).strftime("%Y-%m-%d"),
        "zone": "Asia/Jerusalem",
        "official_m_visits": official["M"]["visits"],
        "official_q_visits": official["Q"]["visits"],
        "visits_M_sha256": official["M"]["live_sha256"],
        "visits_Q_sha256": official["Q"]["live_sha256"],
        "mast_m_f146_visit_ids": tap_m["visits"],
        "mast_m_f146_detector_rows": tap_m["rows"],
        "mast_m_f146_wfi09": tap_m["wfi09"],
        "mast_q_f146_visit_ids": tap_q["visits"],
        "mast_q_f146_detector_rows": tap_q["rows"],
        "mast_q_f146_wfi09": tap_q["wfi09"],
        "mast_m_f146_t_end_utc": tap_m["t_max_utc"],
        "later_products": report["tap"]["after_dataset_m"]["image_products"],
    }


def _refuse_archive(path):
    resolved = path.resolve()
    archive = (ROOT / "outputs/roman-verification").resolve()
    if archive == resolved or archive in resolved.parents:
        raise QueryIncomplete("Refusing to write under outputs/roman-verification/")


def main(argv=None):
    args = parse_args(argv)
    try:
        report = run_check(last=json.loads(args.inventory.read_text()),
                           step=lambda text: print(f"Step {text}", file=sys.stderr, flush=True))
    except (OSError, ValueError, QueryIncomplete, sources.ArchiveError, sources.Stopped) as exc:
        print(f"MAST LMC release check failed: {exc}", file=sys.stderr)
        return 1
    text = json.dumps(report, indent=2) + "\n" if args.json else render(report)
    sys.stdout.write(text)
    if args.output:
        _refuse_archive(args.output)
        args.output.parent.mkdir(parents=True, exist_ok=True)
        args.output.write_text(json.dumps(report, indent=2) + "\n")
    if args.accept:
        _refuse_archive(args.inventory)
        staged = args.inventory.with_name(args.inventory.name + ".part")
        staged.write_text(json.dumps(accepted_inventory(report), indent=2) + "\n")
        staged.replace(args.inventory)
    return 2 if report["new_listings"] else 0


if __name__ == "__main__":
    raise SystemExit(main())
