"""Check MAST for new Roman files and download them only when asked."""
from __future__ import annotations

import hashlib
import json
import re
import shutil
import threading
from functools import lru_cache
from datetime import datetime, timezone
from urllib.error import HTTPError, URLError
from urllib.parse import urlencode, urlsplit
from urllib.request import Request, urlopen

import browser

SEARCH = "https://mast.stsci.edu/search/roman/api/v0.1/search"
DOWNLOAD_INFO = "https://mast.stsci.edu/search/roman/api/v0.1/get_product_dl_info"
PROGRAMS = (("1018", "M", "F146"), ("1006", "Q", "F146"))
PAGE = 5000
MAX_LISTING_ROWS = 40000
MAX_BYTES = 300_000_000
MIN_FREE = 2 * 1024 ** 3
_LOCK = threading.Lock()
_STOP = threading.Event()
_THREAD = None
_MISSING = []
_QUEUE = []
_LISTED = {}
_OBS_RE = re.compile(r"^r(\d+)_(\d{4})_", re.IGNORECASE)
PAGE_SIZE = 40
CHOOSE_CAP = 500
MANIFEST_DIRS = ("lmc-sample", "lmc-holdout", "roman-lmc-cadence", "roman-lmc-repeat", "roman-dense-lmc", "mast-inbox")
_STATE = {
    "phase": "idle",
    "message": "Check MAST for Dataset M 1018 F146 and Dataset Q 1006 F146 files that are not on this computer.",
    "checked_at": None,
    "finished_at": None,
    "new_files": 0,
    "programs": [],
    "sample": [],
    "progress": {"done": 0, "total": 0, "current": "", "bytes": 0, "saved": 0, "errors": 0},
}


class ArchiveError(RuntimeError):
    pass


class Stopped(Exception):
    pass


def _now():
    return datetime.now(timezone.utc).strftime("%Y-%m-%dT%H:%M:%SZ")


def _public():
    row = dict(_STATE)
    row["progress"] = dict(_STATE["progress"])
    row["programs"] = [dict(item) for item in _STATE["programs"]]
    row["sample"] = list(_STATE["sample"])
    return row


def status():
    with _LOCK:
        return _public()


def _update(**changes):
    progress = changes.pop("progress", None)
    with _LOCK:
        _STATE.update(changes)
        if progress:
            _STATE["progress"].update(progress)


def reset_for_tests():
    global _THREAD, _MISSING, _QUEUE, _LISTED
    _STOP.set()
    thread = _THREAD
    if thread is not None and thread.is_alive() and thread is not threading.current_thread():
        thread.join(timeout=2)
    _STOP.clear()
    _THREAD = None
    _MISSING = []
    _QUEUE = []
    _LISTED = {}
    _manifest_points.cache_clear()
    _visit_days.cache_clear()
    with _LOCK:
        _STATE.update(
            phase="idle",
            message="Check MAST for Dataset M 1018 F146 and Dataset Q 1006 F146 files that are not on this computer.",
            checked_at=None,
            finished_at=None,
            new_files=0,
            programs=[],
            sample=[],
            progress={"done": 0, "total": 0, "current": "", "bytes": 0, "saved": 0, "errors": 0},
        )


def _allowed(name, program):
    parsed = browser._parse_product(name)
    return bool(
        parsed
        and parsed["program"] == program
        and parsed["filter"] == "F146"
        and name.lower().endswith("_cal.asdf")
        and "/" not in name
        and "\\" not in name
    )


def _read_json(url, payload=None):
    data = None if payload is None else json.dumps(payload).encode()
    headers = {"Accept": "application/json"}
    if data is not None:
        headers["Content-Type"] = "application/json"
    request = Request(url, data=data, headers=headers)
    try:
        with urlopen(request, timeout=90) as response:
            return json.load(response)
    except HTTPError as exc:
        raise ArchiveError(f"MAST returned HTTP {exc.code}") from None
    except (URLError, TimeoutError, json.JSONDecodeError, OSError) as exc:
        raise ArchiveError(f"MAST request failed ({type(exc).__name__})") from None


def fetch_program(program):
    """Level-2 cal filenames MAST lists for one program and F146."""
    names = []
    seen = set()
    offset = 0
    previous = None
    while True:
        if offset >= MAX_LISTING_ROWS:
            raise ArchiveError(
                f"MAST listing for program {program} hit the {MAX_LISTING_ROWS}-row cap and may be incomplete"
            )
        if _STOP.is_set():
            raise Stopped()
        payload = _read_json(SEARCH, {
            "offset": offset,
            "limit": PAGE,
            "skip_count": True,
            "select_cols": ["fileSetName", "program", "detector", "optical_element"],
            "conditions": [
                {"program": program},
                {"optical_element": "F146"},
                {"dataset_category": "detector"},
            ],
        })
        rows = payload.get("results") or []
        if not rows:
            break
        first = str(rows[0].get("fileSetName") or "")
        if first and first == previous:
            break
        previous = first
        noted = {}
        for row in rows:
            if str(row.get("program")) not in {program, str(int(program))}:
                continue
            fileset = str(row.get("fileSetName") or "")
            product = fileset + "_cal.asdf"
            if product in seen or not _allowed(product, program):
                continue
            seen.add(product)
            names.append(product)
            visit = row.get("visit")
            when = row.get("visit_start_time")
            noted[product] = {
                "visit": visit if isinstance(visit, int) and not isinstance(visit, bool) else None,
                "when": when if isinstance(when, str) else None,
            }
        if noted:
            with _LOCK:
                _LISTED.update(noted)
        if len(rows) < PAGE:
            break
        offset += len(rows)
    return names


def perform_check(fetch=fetch_program):
    if browser.data_root() is None:
        raise ArchiveError("No local data directory is configured")
    local = browser.local_product_names()
    programs = []
    missing = []
    for program, dataset, filt in PROGRAMS:
        listed = [name for name in fetch(program) if _allowed(name, program)]
        fresh = [name for name in listed if name not in local]
        programs.append(dict(
            program=program, dataset=dataset, filter=filt,
            archive=len(listed), local=len(listed) - len(fresh), new_files=len(fresh),
        ))
        missing.extend(fresh)
    missing = sorted(set(missing))
    return programs, missing


def _digest(payload, name, length):
    """Archive-supplied hex digest. An ETag is never a content hash."""
    checksums = payload.get("checksums") if isinstance(payload.get("checksums"), dict) else {}
    value = payload.get(name) or checksums.get(name) or payload.get(name.upper())
    if not value:
        return None
    value = str(value).strip().strip('"').lower()
    if re.fullmatch(rf"[0-9a-f]{{{length}}}", value) is None:
        raise ArchiveError(f"MAST returned a malformed {name} digest")
    return value


def _cloud_download(product):
    payload = _read_json(f"{DOWNLOAD_INFO}?{urlencode({'product_name': product})}")
    url = payload.get("url") if isinstance(payload, dict) else None
    if not isinstance(url, str):
        raise ArchiveError("MAST did not return a download URL")
    parsed = urlsplit(url)
    if parsed.scheme != "https" or not (parsed.hostname or "").endswith(".amazonaws.com"):
        raise ArchiveError("MAST did not return an HTTPS AWS download URL")
    if parsed.port == 443:
        url = parsed._replace(netloc=parsed.hostname).geturl()
    return url, _digest(payload, "sha256", 64), _digest(payload, "md5", 32)


def _verify_local_product(path, sha256, md5):
    size = path.stat().st_size
    if not 0 < size <= MAX_BYTES:
        raise ArchiveError("Unexpected exposure size")
    if not sha256 and not md5:
        raise ArchiveError("MAST supplied no SHA-256 or MD5 digest")
    with path.open("rb") as handle:
        if handle.read(5) != b"#ASDF":
            raise ArchiveError("Download is not a Roman ASDF file")
        handle.seek(0)
        if sha256:
            if hashlib.file_digest(handle, "sha256").hexdigest() != sha256:
                raise ArchiveError("SHA-256 does not match the MAST digest")
            return
        if hashlib.file_digest(handle, "md5").hexdigest() != md5:
            raise ArchiveError("MD5 does not match the MAST digest")


def transfer_product(name, dest, progress):
    url, sha256, md5 = _cloud_download(name)
    dest.parent.mkdir(parents=True, exist_ok=True)
    partial = dest.with_name(f".{dest.name}.partial")
    try:
        request = Request(url)
        try:
            response = urlopen(request, timeout=60)
        except HTTPError as exc:
            raise ArchiveError(f"Download failed with HTTP {exc.code}") from None
        except (URLError, TimeoutError, OSError) as exc:
            raise ArchiveError(f"Download failed ({type(exc).__name__})") from None
        with response:
            advertised = response.headers.get("Content-Length")
            expected = int(advertised) if advertised and advertised.isdigit() else None
            if expected is not None and not 0 < expected <= MAX_BYTES:
                raise ArchiveError("Unexpected exposure size")
            header = response.read(5)
            if header != b"#ASDF":
                raise ArchiveError("Download is not a Roman ASDF file")
            digest = hashlib.sha256(header)
            digest_md5 = hashlib.md5(header, usedforsecurity=False)
            received = len(header)
            with partial.open("wb") as output:
                output.write(header)
                while True:
                    if _STOP.is_set():
                        raise Stopped()
                    chunk = response.read(1024 * 1024)
                    if not chunk:
                        break
                    output.write(chunk)
                    digest.update(chunk)
                    digest_md5.update(chunk)
                    received += len(chunk)
                    progress(received)
                    if received > MAX_BYTES or (expected is not None and received > expected):
                        raise ArchiveError("Exposure transfer exceeds the size cap")
            if expected is not None and received != expected:
                raise ArchiveError("Incomplete exposure transfer")
            if not sha256 and not md5:
                raise ArchiveError("MAST supplied no SHA-256 or MD5 digest")
            if sha256 and digest.hexdigest() != sha256:
                raise ArchiveError("SHA-256 does not match the MAST digest")
            if md5 and not sha256 and digest_md5.hexdigest() != md5:
                raise ArchiveError("MD5 does not match the MAST digest")
        # Check the bytes on disk before they can replace an earlier copy.
        _verify_local_product(partial, sha256, md5)
        partial.replace(dest)
    except Exception:
        partial.unlink(missing_ok=True)
        raise
    return received


def perform_download(names, transfer=None):
    send = transfer or transfer_product
    root = browser.data_root()
    if root is None:
        raise ArchiveError("No local data directory is configured")
    inbox = root / "mast-inbox"
    inbox.mkdir(parents=True, exist_ok=True)
    saved = 0
    errors = 0
    total = len(names)

    def failed():
        nonlocal errors
        errors += 1
        _update(progress={"errors": errors})
        if errors >= 3:
            raise ArchiveError("Stopped after 3 files failed")

    for index, name in enumerate(list(names)):
        if _STOP.is_set():
            raise Stopped()
        parsed = browser._parse_product(name)
        if parsed is None or not _allowed(name, parsed["program"]):
            continue
        dest = inbox / name
        if dest.is_file():
            try:
                _, sha256, md5 = _cloud_download(name)
            except ArchiveError:
                # Without the archive digest the copy is unchecked, not known to be bad. Keep it.
                failed()
                continue
            try:
                _verify_local_product(dest, sha256, md5)
            except (ArchiveError, OSError):
                pass  # A bad copy is fetched again below.
            else:
                saved += 1
                _update(progress={"done": index + 1, "saved": saved, "current": name, "bytes": dest.stat().st_size})
                continue
        if shutil.disk_usage(inbox).free < MIN_FREE:
            raise ArchiveError("Stopped because less than 2 GB is free")
        _update(progress={"done": index, "total": total, "current": name, "bytes": 0, "saved": saved, "errors": errors})

        def progress(nbytes, _name=name):
            _update(progress={"current": _name, "bytes": nbytes, "saved": saved, "errors": errors})

        try:
            send(name, dest, progress)
        except Stopped:
            raise
        except (ArchiveError, OSError, ValueError):
            dest.unlink(missing_ok=True)
            failed()
            continue
        saved += 1
        _update(progress={"done": index + 1, "saved": saved, "bytes": dest.stat().st_size if dest.is_file() else 0})
    browser._source_downloads_cached.cache_clear()
    return saved, errors


def _run_check():
    global _MISSING
    try:
        programs, missing = perform_check()
    except Stopped:
        _update(phase="stopped", message="Check stopped.", finished_at=_now())
        return
    except ArchiveError as exc:
        _update(phase="error", message=str(exc), finished_at=_now())
        return
    _MISSING = missing
    if missing:
        message = f"{len(missing)} new files are on MAST and not on this computer."
    else:
        message = "No new files. These MAST programs match the files already here."
    _update(
        phase="ready",
        message=message,
        checked_at=_now(),
        finished_at=_now(),
        new_files=len(missing),
        programs=programs,
        sample=missing[:6],
        progress={"done": 0, "total": len(missing), "current": "", "bytes": 0, "saved": 0, "errors": 0},
    )


def _drop_saved(names):
    root = browser.data_root()
    inbox = root / "mast-inbox" if root else None
    landed = {name for name in names if inbox and (inbox / name).is_file()}
    return [name for name in _MISSING if name not in landed]


def _run_download():
    global _MISSING
    names = list(_QUEUE)
    try:
        saved, errors = perform_download(names)
    except Stopped:
        _MISSING = _drop_saved(names)
        _update(
            phase="stopped",
            message=f"Download stopped. {_state_saved()} files saved.",
            finished_at=_now(),
            new_files=len(_MISSING),
            sample=_MISSING[:6],
        )
        return
    except ArchiveError as exc:
        _MISSING = _drop_saved(names)
        _update(phase="error", message=str(exc), finished_at=_now(), new_files=len(_MISSING), sample=_MISSING[:6])
        return
    _MISSING = _drop_saved(names)
    note = f"Downloaded {saved} chosen files."
    if errors:
        note += f" {errors} failed."
    if _MISSING:
        note += f" {len(_MISSING)} are still available to choose."
    _update(
        phase="ready" if _MISSING else "done",
        message=note,
        finished_at=_now(),
        new_files=len(_MISSING),
        sample=_MISSING[:6],
        progress={"done": len(names), "total": len(names), "current": "", "saved": saved, "errors": errors},
    )


def _state_saved():
    with _LOCK:
        return _STATE["progress"]["saved"]


def _launch(target, **changes):
    global _THREAD
    with _LOCK:
        if _THREAD is not None and _THREAD.is_alive():
            return _public()
        _STATE.update(changes)
        if "progress" in changes:
            _STATE["progress"] = dict(changes["progress"])
        _STOP.clear()
        _THREAD = threading.Thread(target=target, name="roman-sources", daemon=True)
        _THREAD.start()
        return _public()


def start_check():
    return _launch(
        _run_check,
        phase="checking",
        message="Checking MAST for Dataset M 1018 F146 and Dataset Q 1006 F146…",
    )


def _observation(name):
    match = _OBS_RE.match(name)
    if match is None:
        return "", None
    return match.group(1), int(match.group(2))


def _calendar(text):
    if not isinstance(text, str) or len(text) < 10:
        return None, None
    day = text[:10]
    if re.fullmatch(r"\d{4}-\d{2}-\d{2}", day) is None:
        return None, None
    year, month, dom = (int(part) for part in day.split("-"))
    if not 1 <= month <= 12 or not 1 <= dom <= 31:
        return None, None
    return day, f"{dom} {browser._MONTHS[month - 1]} {year}"


@lru_cache(maxsize=4)
def _visit_days(stamp):
    found = {}
    for row in _manifest_points(stamp):
        visit_id, _exposure = _observation(row["name"])
        day, label = _calendar(str(row.get("utc") or ""))
        if visit_id and day and visit_id not in found:
            found[visit_id] = (day, label)
    return tuple(found.items())


def _describe(name, known=None):
    parsed = browser._parse_product(name)
    if parsed is None:
        return None
    visit_id, exposure = _observation(name)
    listed = _LISTED.get(name) or {}
    day, label = _calendar(listed.get("when") or "")
    if day is None and known and visit_id in known:
        day, label = known[visit_id]
    return dict(
        name=name,
        program=parsed["program"],
        dataset=parsed["dataset"],
        detector=parsed["detector"],
        filter=parsed["filter"],
        visit=listed.get("visit"),
        visit_id=visit_id,
        exposure=exposure,
        date=day,
        observed=label,
    )


def available(offset=0, limit=PAGE_SIZE, program="", detector=""):
    """Page through files MAST has that are not on this computer."""
    with _LOCK:
        names = list(_MISSING)
    known = {}
    root = browser.data_root()
    if root is not None and root.is_dir():
        known = dict(_visit_days(_manifest_stamp(root)))
    rows = []
    for name in names:
        row = _describe(name, known)
        if row is None:
            continue
        if program and row["program"] != program:
            continue
        if detector and row["detector"] != detector:
            continue
        rows.append(row)
    rows.sort(key=lambda row: (
        row["detector"],
        row["date"] or "9999-99-99",
        row["visit"] if isinstance(row["visit"], int) else 10 ** 9,
        row["visit_id"],
        row["exposure"] or 0,
        row["name"],
    ))
    start = max(0, int(offset))
    size = min(PAGE_SIZE, max(1, int(limit)))
    return dict(total=len(rows), offset=start, limit=size, files=rows[start:start + size])


def choose_downloads(names):
    with _LOCK:
        phase = _STATE["phase"]
        missing = set(_MISSING)
        busy = _THREAD is not None and _THREAD.is_alive()
    if busy:
        return None
    if phase not in {"ready", "stopped", "error"} or not missing:
        raise ValueError("Check for new files first")
    if not names:
        raise ValueError("Choose at least one file")
    chosen = []
    seen = set()
    for name in names:
        if not isinstance(name, str) or name in seen or name not in missing:
            continue
        row = _describe(name)
        if row is None or not _allowed(name, row["program"]):
            continue
        seen.add(name)
        chosen.append(name)
    if not chosen:
        raise ValueError("Choose at least one file")
    if len(chosen) > CHOOSE_CAP:
        raise ValueError(f"Choose at most {CHOOSE_CAP} files at a time")
    return chosen


def start_download(names):
    global _QUEUE
    chosen = choose_downloads(names)
    if chosen is None:
        return status()
    _QUEUE = chosen
    return _launch(
        _run_download,
        phase="downloading",
        message=f"Downloading {len(chosen)} chosen files.",
        progress={"total": len(chosen), "done": 0, "current": "", "bytes": 0, "saved": 0, "errors": 0},
    )


def _manifest_stamp(root):
    parts = []
    for folder in MANIFEST_DIRS:
        path = root / folder / "manifest.json"
        try:
            stat = path.stat()
        except OSError:
            continue
        parts.append((str(path), stat.st_mtime_ns))
    return tuple(parts)


@lru_cache(maxsize=4)
def _manifest_points(stamp):
    del stamp
    root = browser.data_root()
    points = []
    if root is None:
        return tuple()
    for folder in MANIFEST_DIRS:
        path = root / folder / "manifest.json"
        if not path.is_file():
            continue
        try:
            payload = json.loads(path.read_text())
        except (OSError, json.JSONDecodeError, UnicodeError):
            continue
        rows = payload if isinstance(payload, list) else payload.get("verified") if isinstance(payload, dict) else None
        if not isinstance(rows, list):
            continue
        for row in rows:
            if not isinstance(row, dict):
                continue
            raw_name = row.get("product") or row.get("path") or ""
            name = str(raw_name).rsplit("/", 1)[-1]
            parsed = browser._parse_product(name)
            if parsed is None:
                continue
            sky = row.get("sky_deg") if isinstance(row.get("sky_deg"), list) else []
            bounds = row.get("bounds") if isinstance(row.get("bounds"), list) else []
            detector = str(row.get("detector") or parsed["detector"]).upper()
            filt = str(row.get("filter") or parsed["filter"]).upper()
            points.append(dict(
                name=name,
                program=parsed["program"],
                detector=detector,
                filter=filt,
                utc=row.get("utc"),
                ra=sky[0] if len(sky) >= 2 else None,
                dec=sky[1] if len(sky) >= 2 else None,
                x=bounds[0] if len(bounds) >= 2 else None,
                y=bounds[1] if len(bounds) >= 2 else None,
            ))
    return tuple(points)


def detector_view(program, detector, filt):
    program = str(program)
    detector = str(detector).upper()
    filt = str(filt or "F146").upper()
    if program not in browser.DATASETS or not detector.startswith("WFI"):
        raise ValueError("Unknown detector")
    root = browser.data_root()
    points = []
    if root is not None and root.is_dir():
        points = [
            row for row in _manifest_points(_manifest_stamp(root))
            if row["program"] == program and row["detector"] == detector and row["filter"] == filt
        ]
    times = sorted(row["utc"] for row in points if row.get("utc"))
    on_disk = 0
    for name in browser.local_product_names():
        parsed = browser._parse_product(name)
        if parsed and parsed["program"] == program and parsed["detector"] == detector and parsed["filter"] == filt:
            on_disk += 1
    shown = points[:240]
    return dict(
        program=program,
        dataset=browser.DATASETS[program],
        detector=detector,
        filter=filt,
        on_disk=on_disk,
        mapped=len(points),
        first_utc=times[0] if times else None,
        last_utc=times[-1] if times else None,
        points=[dict(row) for row in shown],
    )


def stop():
    _STOP.set()
    _update(message="Stopping…")
    return status()
