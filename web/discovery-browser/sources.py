"""Check MAST for new Roman files and download them only when asked."""
from __future__ import annotations

import hashlib
import json
import shutil
import threading
from datetime import datetime, timezone
from urllib.error import HTTPError, URLError
from urllib.parse import urlencode, urlsplit
from urllib.request import Request, urlopen

import browser

SEARCH = "https://mast.stsci.edu/search/roman/api/v0.1/search"
DOWNLOAD_INFO = "https://mast.stsci.edu/search/roman/api/v0.1/get_product_dl_info"
PROGRAMS = (("1018", "M", "F146"), ("1006", "Q", "F146"))
PAGE = 5000
MAX_BYTES = 300_000_000
MIN_FREE = 2 * 1024 ** 3
_LOCK = threading.Lock()
_STOP = threading.Event()
_THREAD = None
_MISSING = []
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
    global _THREAD, _MISSING
    _STOP.set()
    thread = _THREAD
    if thread is not None and thread.is_alive() and thread is not threading.current_thread():
        thread.join(timeout=2)
    _STOP.clear()
    _THREAD = None
    _MISSING = []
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
    while offset < 40000:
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
        for row in rows:
            if str(row.get("program")) not in {program, str(int(program))}:
                continue
            fileset = str(row.get("fileSetName") or "")
            product = fileset + "_cal.asdf"
            if product in seen or not _allowed(product, program):
                continue
            seen.add(product)
            names.append(product)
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


def _cloud_url(product):
    payload = _read_json(f"{DOWNLOAD_INFO}?{urlencode({'product_name': product})}")
    url = payload.get("url") if isinstance(payload, dict) else None
    if not isinstance(url, str):
        raise ArchiveError("MAST did not return a download URL")
    parsed = urlsplit(url)
    if parsed.scheme != "https" or not (parsed.hostname or "").endswith(".amazonaws.com"):
        raise ArchiveError("MAST did not return an HTTPS AWS download URL")
    if parsed.port == 443:
        url = parsed._replace(netloc=parsed.hostname).geturl()
    return url


def transfer_product(name, dest, progress):
    url = _cloud_url(name)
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
                    received += len(chunk)
                    progress(received)
                    if received > MAX_BYTES or (expected is not None and received > expected):
                        raise ArchiveError("Exposure transfer exceeds the size cap")
            if expected is not None and received != expected:
                raise ArchiveError("Incomplete exposure transfer")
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
    for index, name in enumerate(list(names)):
        if _STOP.is_set():
            raise Stopped()
        parsed = browser._parse_product(name)
        if parsed is None or not _allowed(name, parsed["program"]):
            continue
        dest = inbox / name
        if dest.is_file():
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
            errors += 1
            dest.unlink(missing_ok=True)
            _update(progress={"errors": errors})
            if errors >= 3:
                raise ArchiveError("Stopped after 3 files failed")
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


def _run_download():
    global _MISSING
    names = list(_MISSING)
    try:
        saved, errors = perform_download(names)
    except Stopped:
        _MISSING = [name for name in names if not (browser.data_root() / "mast-inbox" / name).is_file()]
        _update(
            phase="stopped",
            message=f"Download stopped. { _state_saved() } files saved.",
            finished_at=_now(),
            new_files=len(_MISSING),
            sample=_MISSING[:6],
        )
        return
    except ArchiveError as exc:
        _MISSING = [name for name in names if not (browser.data_root() / "mast-inbox" / name).is_file()]
        _update(phase="error", message=str(exc), finished_at=_now(), new_files=len(_MISSING), sample=_MISSING[:6])
        return
    _MISSING = []
    note = f"Downloaded {saved} files into mast-inbox."
    if errors:
        note += f" {errors} failed."
    _update(
        phase="done",
        message=note,
        finished_at=_now(),
        new_files=0,
        sample=[],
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


def start_download():
    with _LOCK:
        phase = _STATE["phase"]
        pending = len(_MISSING)
        busy = _THREAD is not None and _THREAD.is_alive()
    if busy:
        return status()
    if pending == 0:
        raise ValueError("No new files to download" if phase == "ready" else "Check for new files first")
    if phase not in {"ready", "stopped", "error"}:
        raise ValueError("Check for new files first")
    return _launch(
        _run_download,
        phase="downloading",
        message="Downloading new files.",
        progress={"total": pending, "done": 0, "current": "", "bytes": 0, "saved": 0, "errors": 0},
    )


def stop():
    _STOP.set()
    _update(message="Stopping…")
    return status()
