"""Read-only discovery ledger, screening, curves, and stamps."""
from __future__ import annotations

import csv
import json
import os
import re
import sqlite3
from collections import Counter
from contextlib import contextmanager
from datetime import datetime, timedelta, timezone
from functools import lru_cache
from html import unescape
from pathlib import Path

import numpy as np

TABLES = (
    "runs",
    "events",
    "sources",
    "scores",
    "injections",
    "dispositions",
    "possible_leads_needs_data",
    "receipts",
)
ID_RE = re.compile(r"^[A-Za-z0-9][A-Za-z0-9._-]{0,120}$")
PUBLIC_SITE = "https://aeterna-data-ai-ml-research.github.io/aeterna-sky-monitor/site"
TIER_LABELS = {
    "TIER_1_CONFIRMED": "Tier 1 · Confirmed",
    "TIER_1A_CONFIRMED_VARIABLE": "Tier 1A · Confirmed variable",
    "TIER_1B_CLASSIFIED_DISCOVERY": "Tier 1B · Classified discovery",
    "TIER_2_PRIORITY_HOLD": "Tier 2 · Priority hold",
    "TIER_3_EXPLORATORY": "Tier 3 · Exploratory",
    "TIER_4_REJECTED": "Tier 4 · Rejected",
}


def roots():
    discovery = Path(os.environ.get("ROMAN_DISCOVERY_ROOT", "/data/discovery"))
    verification = Path(os.environ.get("ROMAN_VERIFICATION_ROOT", "/data/verification"))
    return discovery, verification


def discoveries_root():
    return Path(os.environ.get("ROMAN_DISCOVERIES_ROOT", "/data/discoveries"))


def site_root():
    return Path(os.environ.get("ROMAN_SITE_ROOT", "/data/site"))


def require_id(value):
    text = str(value or "")
    if not ID_RE.fullmatch(text):
        raise ValueError("Invalid star id")
    return text


def split_id(candidate_id):
    candidate_id = require_id(candidate_id)
    patch, sep, source = candidate_id.rpartition("-")
    if not sep or not source.isdigit():
        raise ValueError("Star id must be patch-source")
    return patch, int(source)


def display_name(candidate_id):
    try:
        patch, source = split_id(candidate_id)
    except ValueError:
        return candidate_id
    field = patch.split("-")[0].upper()
    return f"{field}-{source}"


def _plain(text):
    return re.sub(
        r"\s+", " ",
        unescape(re.sub(r"<[^>]+>", "", text or "")).replace("\xa0", " "),
    ).strip()


def _receipt_in(folder):
    files = folder / "files"
    if not files.is_dir():
        return None, {}
    for name in ("verification-gate-receipt.json", "gate_receipt.json"):
        path = files / name
        if path.is_file() and not path.name.startswith("._"):
            try:
                return path, load_json(path)
            except (OSError, json.JSONDecodeError, ValueError):
                return path, {}
    return None, {}


def _tier_label(code, fallback=""):
    if code in TIER_LABELS:
        return TIER_LABELS[code]
    text = fallback or code or ""
    if "Tier" in text:
        return re.sub(r"\s+", " ", text).strip()
    return text or None


def published_from_site():
    path = site_root() / "index.html"
    if not path.is_file():
        return []
    try:
        html = path.read_text(encoding="utf-8")
    except OSError:
        return []
    rows = []
    for block in re.finditer(r'<article class="discovery-card">(.*?)</article>', html, re.S):
        text = block.group(1)
        name = re.search(r"<h3>(.*?)</h3>", text, re.S)
        summary = re.search(r'<p class="discovery-summary">(.*?)</p>', text, re.S)
        measure = re.search(r'<p class="discovery-measurement">(.*?)</p>', text, re.S)
        href = re.search(r'class="discovery-report" href="([^"]+)"', text)
        tier = re.search(r'class="discovery-tier".*?>(.*?)</p>', text, re.S)
        if not name:
            continue
        display = _plain(name.group(1))
        link = href.group(1) if href else f"discoveries/{display.lower()}/"
        slug = link.strip("/").rstrip("/").split("/")[-1]
        if slug == "discoveries":
            slug = display.lower()
        rows.append(dict(
            slug=slug,
            display_name=display,
            summary=_plain(summary.group(1) if summary else ""),
            period_label=_plain(measure.group(1) if measure else ""),
            tier_label=_plain(tier.group(1) if tier else "Tier 3 · Exploratory"),
            article_path=link,
        ))
    return rows


def published_from_docs():
    root = discoveries_root() / "variable-stars"
    if not root.is_dir():
        root = discoveries_root()
    if not root.is_dir():
        return []
    rows = []
    for readme in sorted(root.glob("*/README.md")):
        if readme.name.startswith("._") or readme.parent.name.startswith("._"):
            continue
        slug = readme.parent.name
        receipt_path, receipt = _receipt_in(readme.parent)
        candidate_id = receipt.get("candidate_id") or slug.upper()
        heading = ""
        for line in readme.read_text(encoding="utf-8").splitlines():
            if line.startswith("# "):
                heading = line[2:].strip()
                break
        rows.append(dict(
            slug=slug,
            display_name=heading or candidate_id,
            candidate_id=candidate_id,
            receipt_path=None if receipt_path is None else str(receipt_path),
            tier_code=(receipt.get("stage_7_decision") or {}).get("tier"),
            ra_deg=(receipt.get("icrs_coords") or {}).get("ra_deg"),
            dec_deg=(receipt.get("icrs_coords") or {}).get("dec_deg"),
        ))
    return rows


def published_records():
    cards = {row["slug"]: row for row in published_from_site()}
    docs = {row["slug"]: row for row in published_from_docs()}
    slugs = list(dict.fromkeys([*cards, *docs]))
    records = []
    for slug in slugs:
        site = cards.get(slug) or {}
        doc = docs.get(slug) or {}
        display = site.get("display_name") or doc.get("display_name") or slug
        candidate_id = doc.get("candidate_id") or display
        tier_code = doc.get("tier_code")
        tier_label = _tier_label(tier_code, site.get("tier_label") or "Tier 3 · Exploratory")
        href = site.get("article_path") or f"discoveries/{slug}/"
        if href.startswith("https://") or href.startswith("http://"):
            article_url = href
        else:
            article_url = f"{PUBLIC_SITE}/{href.lstrip('./')}"
        records.append(dict(
            slug=slug,
            display_name=display,
            candidate_id=candidate_id,
            ledger_id=None,
            bucket="published",
            tier_code=tier_code,
            tier_label=tier_label,
            period_label=site.get("period_label"),
            summary=site.get("summary") or "",
            article_url=article_url,
            receipt_path=doc.get("receipt_path"),
            ra_deg=doc.get("ra_deg"),
            dec_deg=doc.get("dec_deg"),
        ))
    by_name = {display_name(f"{row['patch']}-{row['source']}"): f"{row['patch']}-{row['source']}"
               for row in candidate_rows()}
    for rec in records:
        rec["ledger_id"] = by_name.get(rec["display_name"])
    return records


def published_for(candidate_id):
    name = display_name(candidate_id)
    for rec in published_records():
        if candidate_id in {rec["candidate_id"], rec.get("ledger_id"), rec["display_name"], rec["slug"]}:
            return rec
        if rec["display_name"] == name:
            return rec
    return None


def sqlite_path():
    return roots()[0] / "progress.sqlite3"


@contextmanager
def connect():
    path = sqlite_path()
    if not path.is_file():
        raise FileNotFoundError(f"Missing {path}")
    db = sqlite3.connect(f"file:{path}?mode=ro", uri=True, timeout=5)
    try:
        db.execute("PRAGMA query_only = ON")
        yield db
    finally:
        db.close()


def has_table(db, name):
    return db.execute(
        "SELECT 1 FROM sqlite_master WHERE type='table' AND name=?", (name,)
    ).fetchone() is not None


def under_discovery(*parts):
    root = roots()[0].resolve()
    path = (root.joinpath(*parts)).resolve()
    if not path.is_relative_to(root) or not path.is_file():
        return None
    return path


def like_pattern(query):
    return "%" + query.replace("\\", "\\\\").replace("%", "\\%").replace("_", "\\_") + "%"


def latest_json(name):
    _, verification = roots()
    matches = sorted(verification.glob(f"*/{name}"), key=lambda p: p.stat().st_mtime, reverse=True)
    return matches[0] if matches else None


def load_json(path):
    return json.loads(Path(path).read_text())


@lru_cache(maxsize=1)
def _vetting(mtime, path):
    return load_json(path)


def vetting_by_id():
    path = roots()[0] / "candidate_vetting.json"
    if not path.is_file():
        return {}
    data = _vetting(path.stat().st_mtime, str(path))
    return {f"{row['patch']}-{row['source']}": row for row in data.get("candidates", [])}


def candidate_rows():
    path = roots()[0] / "candidate_summary.csv"
    if not path.is_file():
        return []
    with path.open() as handle:
        return list(csv.DictReader(handle))


def screening_doc():
    path = latest_json("screening.json")
    if path is None:
        return None
    doc = load_json(path)
    doc["screening_path"] = str(path)
    return doc


def producer_by_id():
    path = latest_json("producer_summary.json")
    if path is None:
        return {}
    rows = load_json(path)
    return {row["candidate_id"]: row for row in rows if "candidate_id" in row}


def scoreboard():
    doc = screening_doc() or {}
    confirmed = doc.get("confirmed") or []
    real = doc.get("real_leads") or []
    rejected = doc.get("rejected_groups") or []
    return dict(
        title_field=doc.get("title_field") or "Roman WFI LMC discovery",
        scanned=int(doc.get("scanned") or 0),
        confirmed=len(confirmed),
        real_leads=len(real),
        rejected=sum(g.get("count", 0) for g in rejected),
        parked=int(doc.get("parked") or 0),
        confirmed_ids=[row.get("candidate_id") for row in confirmed],
        real_lead_ids=[row.get("candidate_id") for row in real],
        rejected_groups=rejected,
        sqlite=str(sqlite_path()),
        screening_path=doc.get("screening_path"),
        screening_mtime=None if not doc.get("screening_path") else
            datetime.fromtimestamp(Path(doc["screening_path"]).stat().st_mtime, timezone.utc).isoformat(),
    )


def parse_iso(text):
    if not text:
        return None
    raw = str(text).strip().replace("Z", "+00:00")
    try:
        stamp = datetime.fromisoformat(raw)
    except ValueError:
        return None
    if stamp.tzinfo is None:
        stamp = stamp.replace(tzinfo=timezone.utc)
    return stamp.astimezone(timezone.utc)


def time_window(since=None, until=None, preset=None):
    end = parse_iso(until) or datetime.now(timezone.utc)
    if since:
        start = parse_iso(since)
    elif preset in {"24h", "1d"}:
        start = end - timedelta(hours=24)
    elif preset == "7d":
        start = end - timedelta(days=7)
    elif preset == "30d":
        start = end - timedelta(days=30)
    else:
        start = None
    return start, end


def in_window(stamp, start, end):
    if stamp is None:
        return start is None
    if start and stamp < start:
        return False
    if end and stamp > end:
        return False
    return True


def screening_batches():
    _, verification = roots()
    if not verification.is_dir():
        return []
    batches = []
    for path in verification.glob("*/screening.json"):
        if path.parent.name.endswith("-producer"):
            continue
        try:
            doc = load_json(path)
        except (OSError, json.JSONDecodeError, ValueError):
            continue
        mtime = datetime.fromtimestamp(path.stat().st_mtime, timezone.utc)
        confirmed = doc.get("confirmed") or []
        real = doc.get("real_leads") or []
        rejected = doc.get("rejected_groups") or []
        batches.append(dict(
            id=path.parent.name,
            path=str(path),
            at=mtime.isoformat(),
            scanned=int(doc.get("scanned") or 0),
            confirmed=len(confirmed),
            real_leads=len(real),
            rejected=sum(g.get("count", 0) for g in rejected),
            parked=int(doc.get("parked") or 0),
            title_field=doc.get("title_field"),
        ))
    batches.sort(key=lambda row: row["at"], reverse=True)
    return batches


def _event_preview(raw):
    try:
        details = json.loads(raw) if raw else {}
    except (TypeError, json.JSONDecodeError, ValueError):
        return {}
    if not isinstance(details, dict):
        return {}
    keep = ("patch", "candidates", "visits", "catalog", "error_type")
    preview = {key: details[key] for key in keep if key in details}
    result = details.get("result")
    if isinstance(result, dict):
        for key in ("eligible", "scored", "alerts", "exported"):
            if key in result:
                preview[key] = result[key]
    return preview


def live_pipeline():
    try:
        with connect() as db:
            if not has_table(db, "runs"):
                return dict(run=None, events=[])
            db.row_factory = sqlite3.Row
            run = db.execute(
                "SELECT id, job, status, started_at, finished_at FROM runs "
                "WHERE status='running' ORDER BY id DESC LIMIT 1"
            ).fetchone()
            if run is None:
                run = db.execute(
                    "SELECT id, job, status, started_at, finished_at FROM runs "
                    "ORDER BY id DESC LIMIT 1"
                ).fetchone()
            events = []
            if run is not None and has_table(db, "events"):
                events = [
                    dict(
                        stage=row["stage"],
                        status=row["status"],
                        at=row["recorded_at"],
                        details=_event_preview(row["details"]),
                    )
                    for row in db.execute(
                        "SELECT stage, status, recorded_at, details FROM events "
                        "WHERE run_id=? ORDER BY id DESC LIMIT 40",
                        (run["id"],),
                    )
                ]
                events.reverse()
    except FileNotFoundError:
        return dict(run=None, events=[])
    return dict(run=None if run is None else dict(run), events=events)


def live_scan():
    """Alerts and patch counts as the finder writes them, plus the live run."""
    pipeline = live_pipeline()
    scored = 0
    alerts = 0
    patches = []
    findings = []
    try:
        with connect() as db:
            if not has_table(db, "scores"):
                return dict(
                    scored=0, alerts=0, patches=[], findings=[], pipeline=pipeline
                )
            db.row_factory = sqlite3.Row
            totals = db.execute(
                "SELECT COALESCE(SUM(score IS NOT NULL), 0) AS scored, "
                "COALESCE(SUM(alert), 0) AS alerts FROM scores"
            ).fetchone()
            scored = int(totals["scored"] or 0)
            alerts = int(totals["alerts"] or 0)
            patches = [
                dict(patch=row["patch"], scored=int(row["scored"]), alerts=int(row["alerts"]))
                for row in db.execute(
                    "SELECT patch, COALESCE(SUM(score IS NOT NULL), 0) AS scored, "
                    "COALESCE(SUM(alert), 0) AS alerts FROM scores "
                    "GROUP BY patch ORDER BY patch"
                )
            ]
            findings = []
            for row in db.execute(
                "SELECT patch, source, score, detector, alert, payload FROM scores "
                "WHERE alert = 1 AND score IS NOT NULL "
                "ORDER BY score DESC LIMIT 24"
            ):
                candidate_id = f"{row['patch']}-{row['source']}"
                try:
                    payload = json.loads(row["payload"] or "{}")
                except (TypeError, json.JSONDecodeError, ValueError):
                    payload = {}
                if not isinstance(payload, dict):
                    payload = {}
                findings.append(dict(
                    candidate_id=candidate_id,
                    display_name=display_name(candidate_id),
                    patch=row["patch"],
                    source=int(row["source"]),
                    score=float(row["score"]),
                    detector=row["detector"],
                    alert=True,
                    ra_deg=payload.get("ra_deg"),
                    dec_deg=payload.get("dec_deg"),
                    period_hours=payload.get("period_hours"),
                ))
    except (FileNotFoundError, sqlite3.OperationalError):
        pass
    return dict(
        scored=scored,
        alerts=alerts,
        patches=patches,
        findings=findings,
        pipeline=pipeline,
    )


def pipeline_runs():
    try:
        with connect() as db:
            if not has_table(db, "runs"):
                return []
            db.row_factory = sqlite3.Row
            rows = db.execute(
                "SELECT id, job, status, started_at, finished_at FROM runs ORDER BY id DESC"
            ).fetchall()
    except FileNotFoundError:
        return []
    return [dict(row) for row in rows]


def findings_catalog():
    produced = producer_by_id()
    parked = {row["lead_id"] for row in parked_rows()}
    rows = []
    for row in candidate_rows():
        candidate_id = f"{row['patch']}-{row['source']}"
        score = float(row["score"]) if row.get("score") else None
        disposition = row.get("disposition") or ""
        produced_row = produced.get(candidate_id) or {}
        bucket = produced_row.get("bucket") or ("parked" if candidate_id in parked else None)
        vetting = vetting_by_id().get(candidate_id) or {}
        published = published_for(candidate_id)
        rows.append(dict(
            candidate_id=candidate_id,
            display_name=display_name(candidate_id),
            score=score,
            disposition=disposition,
            bucket="published" if published else (bucket or disposition),
            period_hours=vetting.get("period_hours") or produced_row.get("period_hours"),
            why=produced_row.get("why"),
            tier_label=None if not published else published.get("tier_label"),
            summary=None if not published else published.get("summary"),
            article_url=None if not published else published.get("article_url"),
        ))
    rows.sort(key=lambda item: (item["score"] is None, -(item["score"] or 0)))
    return rows


def dashboard(since=None, until=None, preset=None):
    start, end = time_window(since, until, preset)
    runs = [
        row for row in pipeline_runs()
        if in_window(parse_iso(row.get("started_at") or row.get("finished_at")), start, end)
    ]
    batches = [
        row for row in screening_batches()
        if in_window(parse_iso(row.get("at")), start, end)
    ]
    findings = findings_catalog()
    closed = {"REJECTED_ARTIFACT", "KNOWN_VARIABLE_ASSOCIATION"}
    open_findings = [
        row for row in findings
        if row.get("bucket") != "rejected" and (
            row["disposition"] not in closed or row.get("bucket") in {"parked", "lead", "confirmed"}
        )
    ]

    open_findings.sort(key=lambda row: (row["score"] is None, -(row["score"] or 0)))
    last_run = runs[0] if runs else None
    last_batch = batches[0] if batches else None
    last_at = None
    for stamp in (
        parse_iso((last_batch or {}).get("at")),
        parse_iso((last_run or {}).get("finished_at") or (last_run or {}).get("started_at")),
    ):
        if stamp and (last_at is None or stamp > last_at):
            last_at = stamp
    last_stats = last_batch or scoreboard()
    board = scoreboard()
    last_scan = dict(
        scanned=last_stats.get("scanned") or 0,
        confirmed=last_stats.get("confirmed") or 0,
        real_leads=last_stats.get("real_leads") or 0,
        rejected=last_stats.get("rejected") or 0,
        parked=last_stats.get("parked") or 0,
        id=last_stats.get("id") or last_stats.get("screening_path"),
    )
    statuses = Counter(row.get("status") or "unknown" for row in runs)
    return dict(
        preset=preset or "all",
        since=start.isoformat() if start else None,
        until=end.isoformat() if end else None,
        headline=board.get("title_field"),
        scans_ran=len(runs),
        screening_scans=len(batches),
        last_scan_at=last_at.isoformat() if last_at else None,
        last_scan_job=(last_run or {}).get("job"),
        last_scan_status=(last_run or {}).get("status"),
        findings_total=len(findings),
        findings_open=len(open_findings),
        failed_scans=int(statuses.get("failed") or 0),
        run_status=dict(statuses),
        last_scan=last_scan,
        outcome_mix=outcome_mix(last_scan),
        finding_mix=finding_mix(findings),
        scan_activity=scan_activity(runs),
        score_histogram=score_histogram(findings),
        parked_progress=parked_progress(),
        published=published_records(),
        top_findings=open_findings[:15],
        recent_scans=runs[:12],
        sqlite=str(sqlite_path()),
    )


def bucket_key(row):
    bucket = str(row.get("bucket") or "")
    disposition = str(row.get("disposition") or "")
    if bucket == "confirmed":
        return "confirmed"
    if bucket in {"lead", "real_lead"}:
        return "lead"
    if bucket == "parked":
        return "parked"
    if bucket == "rejected" or "REJECTED" in disposition or "KNOWN_VARIABLE" in disposition:
        return "rejected"
    if disposition == "PENDING_INDEPENDENT_SIGNAL_REVIEW" or bucket == "PENDING_INDEPENDENT_SIGNAL_REVIEW":
        return "open"
    return "open" if bucket or disposition else "unreviewed"


def outcome_mix(last_scan):
    return [
        dict(key="confirmed", label="Confirmed", count=int(last_scan.get("confirmed") or 0)),
        dict(key="lead", label="Leads", count=int(last_scan.get("real_leads") or 0)),
        dict(key="parked", label="Waiting for more photos", count=int(last_scan.get("parked") or 0)),
        dict(key="rejected", label="Rejected", count=int(last_scan.get("rejected") or 0)),
    ]


def finding_mix(findings):
    counts = Counter(bucket_key(row) for row in findings)
    order = ("confirmed", "lead", "parked", "open", "rejected", "unreviewed")
    labels = {
        "confirmed": "Confirmed",
        "lead": "Leads",
        "parked": "Waiting for more photos",
        "open": "Still open",
        "rejected": "Rejected",
        "unreviewed": "Unreviewed",
    }
    return [dict(key=key, label=labels[key], count=int(counts.get(key) or 0)) for key in order]


def scan_activity(runs):
    stamps = []
    for row in runs:
        stamp = parse_iso(row.get("started_at") or row.get("finished_at"))
        if stamp:
            stamps.append((stamp, row.get("status") or "unknown"))
    if not stamps:
        return []
    first, last = min(t for t, _ in stamps), max(t for t, _ in stamps)
    span = last - first
    if span <= timedelta(days=2):
        def bucket(stamp):
            return stamp.replace(minute=0, second=0, microsecond=0)
        grain = "hour"
    elif span <= timedelta(days=45):
        def bucket(stamp):
            return stamp.replace(hour=0, minute=0, second=0, microsecond=0)
        grain = "day"
    else:
        def bucket(stamp):
            iso = stamp.isocalendar()
            return datetime.fromisocalendar(iso[0], iso[1], 1).replace(tzinfo=timezone.utc)
        grain = "week"
    grouped = {}
    for stamp, status in stamps:
        key = bucket(stamp)
        rec = grouped.setdefault(key, dict(at=key.isoformat(), grain=grain, total=0, succeeded=0, failed=0))
        rec["total"] += 1
        if status == "succeeded":
            rec["succeeded"] += 1
        elif status == "failed":
            rec["failed"] += 1
    if grain == "day" and span <= timedelta(days=14):
        step = timedelta(days=1)
        cursor, end_key = bucket(first), bucket(last)
        while cursor <= end_key:
            grouped.setdefault(cursor, dict(at=cursor.isoformat(), grain=grain, total=0, succeeded=0, failed=0))
            cursor += step
    return [grouped[key] for key in sorted(grouped)]


def score_histogram(findings):
    edges = (0, 4, 8, 12, 16, None)
    labels = ("0–4", "4–8", "8–12", "12–16", "16+")
    counts = [0] * len(labels)
    scored = 0
    for row in findings:
        score = row.get("score")
        if score is None:
            continue
        scored += 1
        for i, hi in enumerate(edges[1:]):
            if hi is None or score < hi:
                counts[i] += 1
                break
    return dict(
        scored=scored,
        bins=[dict(label=labels[i], count=counts[i]) for i in range(len(labels))],
    )


def parked_progress():
    rows = []
    for row in parked_rows():
        needed = int(row.get("visits_needed") or 0)
        have = int(row.get("visits_available") or 0)
        rows.append(dict(
            lead_id=row["lead_id"],
            have=have,
            needed=needed,
            remaining=max(needed - have, 0),
        ))
    rows.sort(key=lambda item: (-item["have"], item["lead_id"]))
    return rows


def parked_rows():
    try:
        with connect() as db:
            if not has_table(db, "possible_leads_needs_data"):
                return []
            db.row_factory = sqlite3.Row
            return [dict(row) for row in db.execute(
                "SELECT lead_id, ra_deg, dec_deg, visits_available, visits_needed, updated_utc "
                "FROM possible_leads_needs_data ORDER BY visits_available DESC, lead_id"
            )]
    except FileNotFoundError:
        return []


def receipt_for(candidate_id):
    try:
        with connect() as db:
            if not has_table(db, "receipts"):
                return None
            db.row_factory = sqlite3.Row
            row = db.execute(
                "SELECT lead_id, run_id, receipt_path FROM receipts WHERE lead_id=? "
                "ORDER BY run_id DESC LIMIT 1",
                (candidate_id,),
            ).fetchone()
    except FileNotFoundError:
        return None
    return dict(row) if row else None


def curve_path(candidate_id):
    patch, source = split_id(candidate_id)
    return under_discovery("candidate_light_curves", f"{patch}_{source}.csv")


def stamp_path(candidate_id):
    patch, source = split_id(candidate_id)
    return under_discovery("candidate_native_stamps", f"{patch}_{source}.npz")


def empty_curve():
    return dict(points=[], peak_to_peak_pct=None, n=0)


def curve_points(candidate_id, limit=400):
    path = curve_path(candidate_id)
    if path is None:
        return empty_curve()
    points = []
    fluxes = []
    with path.open() as handle:
        for row in csv.DictReader(handle):
            flux, err = row.get("flux"), row.get("error")
            if flux in {None, "", "nan"} or err in {None, "", "nan"}:
                continue
            y = float(flux)
            if not np.isfinite(y):
                continue
            points.append(dict(
                visit=row.get("visit"),
                t=float(row["utc_epoch_seconds"]),
                y=y,
                e=float(err),
            ))
            fluxes.append(y)
            if len(points) >= limit:
                break
    if fluxes:
        med = float(np.median(fluxes))
        peak = (max(fluxes) - min(fluxes)) / med * 100 if med else None
    else:
        peak = None
    return dict(points=points, peak_to_peak_pct=peak, n=len(points))


def stamp_frame(candidate_id):
    path = stamp_path(candidate_id)
    if path is None:
        return None
    with np.load(path, allow_pickle=False) as bundle:
        cube = np.asarray(bundle["background_subtracted_rate"], dtype=float)
        visits = bundle["visit"].tolist()
    frame = np.nanmedian(cube, axis=0)
    finite = frame[np.isfinite(frame)]
    if finite.size:
        lo, hi = (float(v) for v in np.percentile(finite, [5, 95]))
    else:
        lo, hi = 0.0, 1.0
    return dict(
        visits=visits,
        width=int(frame.shape[1]),
        height=int(frame.shape[0]),
        vmin=lo,
        vmax=hi if hi > lo else lo + 1,
        pixels=[[None if not np.isfinite(v) else float(v) for v in row] for row in frame],
    )


def catalog_summary(candidate):
    catalogs = (candidate or {}).get("catalogs") or {}
    matches = catalogs.get("matches") or []
    known = [
        m for m in matches
        if m.get("variable_catalog") and float(m.get("separation_arcsec") or 99) <= 2.0
    ]
    coverage = catalogs.get("coverage") or {}
    return dict(
        queried=[name for name, status in coverage.items() if status == "queried"],
        known_variables=known,
        matches=matches,
        uncataloged=len(known) == 0,
    )


def star_record(candidate_id):
    candidate_id = require_id(candidate_id)
    published = published_for(candidate_id)
    lookup = (published or {}).get("ledger_id") or candidate_id
    vetting = vetting_by_id().get(lookup) or vetting_by_id().get(candidate_id) or {}
    summary = next(
        (row for row in candidate_rows()
         if f"{row['patch']}-{row['source']}" in {lookup, candidate_id}),
        {},
    )
    produced = producer_by_id().get(lookup) or producer_by_id().get(candidate_id) or {}
    parked = next((row for row in parked_rows() if row["lead_id"] in {lookup, candidate_id}), None)
    curve = curve_points(lookup) if curve_path(lookup) else curve_points(candidate_id)
    return dict(
        candidate_id=lookup,
        display_name=(published or {}).get("display_name") or display_name(lookup),
        published=published,
        patch=vetting.get("patch") or summary.get("patch") or produced.get("patch"),
        source=vetting.get("source") or summary.get("source"),
        ra_deg=vetting.get("ra_deg") or produced.get("ra_deg") or (published or {}).get("ra_deg"),
        dec_deg=vetting.get("dec_deg") or produced.get("dec_deg") or (published or {}).get("dec_deg"),
        period_hours=vetting.get("period_hours") or produced.get("period_hours"),
        score=vetting.get("score") or (float(summary["score"]) if summary.get("score") else None),
        disposition=summary.get("disposition") or vetting.get("disposition"),
        bucket="published" if published else produced.get("bucket") or ("parked" if parked else None),
        why=produced.get("why"),
        amplitude_pct=(
            produced["amplitude_pct"] if produced.get("amplitude_pct") is not None
            else curve.get("peak_to_peak_pct")
        ),
        pixel=produced.get("pixel") or vetting.get("centroid"),
        catalog=catalog_summary(vetting),
        parked=parked,
        receipt=receipt_for(lookup) or receipt_for(candidate_id),
        has_curve=curve_path(lookup) is not None or curve_path(candidate_id) is not None,
        has_stamp=stamp_path(lookup) is not None or stamp_path(candidate_id) is not None,
        curve=curve,
        stamp=stamp_frame(lookup) if stamp_path(lookup) else (
            stamp_frame(candidate_id) if stamp_path(candidate_id) else None
        ),
    )


def search(query="", bucket="", limit=80):
    query = (query or "").strip()
    bucket = (bucket or "").strip().lower()
    limit = max(1, min(int(limit), 200))
    board = scoreboard()
    produced = producer_by_id()
    parked = {row["lead_id"]: row for row in parked_rows()}
    hits = []

    def matches_query(text):
        if not query:
            return True
        return query.lower() in text.lower()

    if bucket in {"", "published"}:
        for rec in published_records():
            blob = " ".join(str(v) for v in (
                rec["display_name"], rec["candidate_id"], rec.get("ledger_id"),
                rec.get("summary"), rec.get("tier_label"),
            ))
            if not matches_query(blob):
                continue
            hits.append(dict(
                candidate_id=rec.get("ledger_id") or rec["candidate_id"],
                display_name=rec["display_name"],
                kind="published",
                bucket="published",
                tier_label=rec.get("tier_label"),
                article_url=rec.get("article_url"),
                summary=rec.get("summary"),
                period_hours=None,
            ))

    if bucket in {"", "screened", "parked", "rejected", "confirmed", "leads"}:
        for candidate_id, row in produced.items():
            status = row.get("bucket") or ""
            if bucket == "parked" and status != "parked":
                continue
            if bucket == "rejected" and status != "rejected":
                continue
            if bucket == "confirmed" and candidate_id not in board["confirmed_ids"]:
                continue
            if bucket == "leads" and candidate_id not in board["real_lead_ids"]:
                continue
            blob = " ".join(str(v) for v in (candidate_id, row.get("patch"), row.get("why"), row.get("period_hours")))
            if not matches_query(blob):
                continue
            hits.append(dict(
                candidate_id=candidate_id,
                kind="screened",
                bucket=status,
                period_hours=row.get("period_hours"),
                why=row.get("why"),
                visits_available=(parked.get(candidate_id) or {}).get("visits_available"),
            ))
        if bucket == "parked":
            for lead_id, row in parked.items():
                if lead_id in produced:
                    continue
                if matches_query(lead_id):
                    hits.append(dict(
                        candidate_id=lead_id, kind="parked", bucket="parked",
                        visits_available=row["visits_available"], visits_needed=row["visits_needed"],
                    ))

    if bucket in {"", "candidates"} and len(hits) < limit:
        for row in candidate_rows():
            candidate_id = f"{row['patch']}-{row['source']}"
            blob = " ".join((candidate_id, row.get("disposition") or "", row.get("score") or ""))
            if not matches_query(blob):
                continue
            hits.append(dict(
                candidate_id=candidate_id,
                kind="candidate",
                disposition=row.get("disposition"),
                score=float(row["score"]) if row.get("score") else None,
            ))

    if bucket in {"", "sources"} and query and len(hits) < limit:
        pattern = like_pattern(query)
        try:
            with connect() as db:
                if not has_table(db, "sources"):
                    rows = []
                else:
                    rows = db.execute(
                        "SELECT patch, source, ra, dec, snr, eligibility FROM sources "
                        "WHERE patch || '-' || CAST(source AS TEXT) LIKE ? ESCAPE '\\' "
                        "OR CAST(source AS TEXT) LIKE ? ESCAPE '\\' "
                        "LIMIT ?",
                        (pattern, pattern, limit),
                    ).fetchall()
        except FileNotFoundError:
            rows = []
        for patch, source, ra, dec, snr, eligibility in rows:
            hits.append(dict(
                candidate_id=f"{patch}-{source}",
                kind="source",
                ra_deg=ra,
                dec_deg=dec,
                snr=snr,
                eligibility=eligibility,
            ))

    # de-duplicate, keep first
    seen = set()
    unique = []
    for row in hits:
        key = row["candidate_id"]
        if key in seen:
            continue
        seen.add(key)
        unique.append(row)
        if len(unique) >= limit:
            break
    for row in unique:
        row["display_name"] = display_name(row["candidate_id"])
    return unique


def table_rows(name, limit=50, offset=0, query=""):
    if name not in TABLES:
        raise ValueError("Unknown table")
    limit = max(1, min(int(limit), 200))
    offset = max(0, min(int(offset), 10000))
    empty = dict(table=name, columns=[], total=0, offset=offset, rows=[])
    try:
        with connect() as db:
            if not has_table(db, name):
                return empty
            db.row_factory = sqlite3.Row
            total = db.execute(f"SELECT COUNT(*) FROM {name}").fetchone()[0]
            columns = [
                row[1] for row in db.execute(f"PRAGMA table_info({name})")
                if re.fullmatch(r"[A-Za-z_][A-Za-z0-9_]*", row[1])
            ]
            sql = f"SELECT * FROM {name}"
            params = []
            if query:
                clauses = [f"CAST({col} AS TEXT) LIKE ? ESCAPE '\\'" for col in columns]
                sql += " WHERE " + " OR ".join(clauses)
                params.extend([like_pattern(query)] * len(columns))
                total = db.execute(
                    f"SELECT COUNT(*) FROM {name} WHERE " + " OR ".join(clauses), params
                ).fetchone()[0]
            sql += " LIMIT ? OFFSET ?"
            params.extend([limit, offset])
            rows = [dict(row) for row in db.execute(sql, params)]
    except FileNotFoundError:
        return empty
    return dict(table=name, columns=columns, total=total, offset=offset, rows=rows)
