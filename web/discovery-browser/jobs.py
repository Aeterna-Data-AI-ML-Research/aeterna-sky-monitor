"""Start and watch local discovery searches from the dashboard."""
from __future__ import annotations

import json
import os
import re
import signal
import sqlite3
import threading
import time
from datetime import datetime, timezone
from pathlib import Path
from subprocess import Popen, TimeoutExpired, run as run_cmd

import browser

# Allowlisted finder only. MAST acquire is not launched from the dashboard.
CATALOG = {
    "search": dict(
        title="Search existing photos",
        detail="Run the finder on photos already on this computer. Does not download new exposures.",
        argv=("scripts/run_roman_lmc_discovery.sh", "search"),
    ),
}

STATE_NAME = "current.json"
CONTAINER = "roman-lmc-discovery-search"
PINNED_IMAGE = "sha256:e30b983ce15858ae8408e6eb3e730d16e1580c4f93fb8809b864e65acc5ec502"
FALLBACK_IMAGE = "sha256:9665fba5e966ddf97c20b23ab5e60f09f3c680f648aabf1b05d49bc8ec462d0c"
_PROC = None
_LAST_SCAN = None
_LOCK = threading.Lock()


def enabled():
    return os.environ.get("ROMAN_JOBS_ENABLED", "") == "1"


def repo_root():
    return Path(os.environ.get("ROMAN_REPO_ROOT", "/repo")).resolve()


def job_dir():
    path = browser.sqlite_path().parent / "jobs"
    if enabled():
        try:
            path.mkdir(parents=True, exist_ok=True)
        except OSError:
            pass
    return path


def state_path():
    return job_dir() / STATE_NAME


def catalog():
    return [
        dict(id=key, title=row["title"], detail=row["detail"])
        for key, row in CATALOG.items()
    ]


def _now():
    return datetime.now(timezone.utc).strftime("%Y-%m-%dT%H:%M:%SZ")


def _read_state():
    path = state_path()
    if not path.is_file():
        return None
    try:
        return json.loads(path.read_text())
    except (OSError, json.JSONDecodeError, ValueError):
        return None


def _write_state(payload):
    path = state_path()
    tmp = path.with_suffix(".tmp")
    tmp.write_text(json.dumps(payload, indent=2) + "\n")
    tmp.replace(path)


def _alive(pid):
    if not pid:
        return False
    try:
        os.kill(int(pid), 0)
    except OSError:
        return False
    return True


def _signal_group(pid, sig):
    try:
        os.killpg(int(pid), sig)
    except (ProcessLookupError, PermissionError, OSError):
        pass


def _docker(*args):
    try:
        return run_cmd(
            ["docker", *args],
            capture_output=True,
            text=True,
            timeout=5,
        )
    except (OSError, TimeoutExpired):
        return None


def _container_paused():
    proc = _docker("inspect", "-f", "{{.State.Paused}}", CONTAINER)
    if proc is None or proc.returncode != 0:
        return None
    return proc.stdout.strip().lower() == "true"


def _image_present(image):
    proc = _docker("image", "inspect", image)
    return proc is not None and proc.returncode == 0


def resolve_image():
    requested = os.environ.get("ROMAN_DISCOVERY_IMAGE") or PINNED_IMAGE
    inspect = _docker("image", "inspect", requested)
    if inspect is None:
        return requested
    if inspect.returncode == 0:
        return requested
    if requested != FALLBACK_IMAGE and _image_present(FALLBACK_IMAGE):
        return FALLBACK_IMAGE
    raise FileNotFoundError(
        "The finder Docker image is not on this computer "
        f"(need {PINNED_IMAGE} or rebuild {FALLBACK_IMAGE})."
    )


def _error_message(lines):
    for line in reversed(lines or []):
        text = line.strip()
        if not text or text.startswith("Run 'docker"):
            continue
        if "No such image" in text:
            return (
                "The finder Docker image is missing on this computer. "
                + text
            )
        return text
    return None


def _stamp(value):
    """Drop fractional seconds so '.250Z' does not sort before 'Z'."""
    return re.sub(r"\.\d+", "", str(value or ""))


def _pipeline_for_job(state, pipeline):
    pipeline = pipeline or dict(run=None, events=[])
    if not state or not state.get("started_at"):
        return pipeline
    run = pipeline.get("run")
    if not run:
        return pipeline
    if _stamp(run.get("started_at")) < _stamp(state["started_at"]):
        return dict(run=None, events=[])
    return pipeline


def _log_tail(path, limit=40):
    file = Path(path) if path else None
    if file is None or not file.is_file():
        return []
    try:
        lines = file.read_text(errors="replace").splitlines()
    except OSError:
        return []
    return lines[-limit:]


def _finish(state, code):
    global _PROC
    _PROC = None
    state["returncode"] = code
    state["status"] = "succeeded" if code == 0 else "failed"
    state["finished_at"] = state.get("finished_at") or _now()
    _write_state(state)
    return state


def _process_state(pid):
    try:
        proc = run_cmd(
            ["ps", "-o", "state=", "-p", str(int(pid))],
            capture_output=True,
            text=True,
            timeout=2,
        )
    except (OSError, TimeoutExpired, ValueError):
        return ""
    if proc.returncode != 0:
        return ""
    return proc.stdout.strip().upper()


def _stopped(pid):
    return "T" in _process_state(pid)


def _ledger_exit(state):
    """Exit code from the ledger when this process did not see the child exit."""
    started = _stamp(state.get("started_at"))
    if not started:
        return None
    try:
        with browser.connect() as db:
            if not browser.has_table(db, "runs"):
                return None
            rows = db.execute(
                "SELECT status, started_at FROM runs ORDER BY id DESC LIMIT 8"
            ).fetchall()
    except (OSError, sqlite3.Error, FileNotFoundError):
        return None
    for run_status, began in rows:
        if _stamp(began) < started:
            continue
        if run_status == "succeeded":
            return 0
        return 1
    return None


def _refresh(state):
    global _PROC
    if not state:
        return None
    status = state.get("status")
    if status not in {"running", "paused"}:
        return state
    pid = state.get("pid")
    if _PROC is not None and _PROC.pid == pid:
        code = _PROC.poll()
        if code is None:
            return state
        return _finish(state, code)
    if _alive(pid):
        return state
    code = state.get("returncode")
    if code is None:
        code = _ledger_exit(state)
    if code is None:
        code = 1
    return _finish(state, code)


def status():
    global _LAST_SCAN
    with _LOCK:
        state = _refresh(_read_state())
    busy = None
    try:
        scan = browser.live_scan()
        _LAST_SCAN = scan
    except sqlite3.OperationalError:
        busy = "The discovery ledger is busy. Showing the last progress."
        scan = _LAST_SCAN or dict(
            scored=0, alerts=0, patches=[], findings=[],
            pipeline=dict(run=None, events=[]),
        )
    pipeline = _pipeline_for_job(state, scan.get("pipeline"))
    scan = dict(scan, pipeline=pipeline)
    payload = dict(
        enabled=enabled(),
        catalog=catalog(),
        job=state,
        pipeline=pipeline,
        scan=scan,
        log=[],
        error=None,
    )
    if state:
        payload["log"] = _log_tail(state.get("log_path"))
        if state.get("status") == "failed":
            payload["error"] = _error_message(payload["log"])
    if busy and not payload["error"]:
        payload["error"] = busy
    return payload


def start(job_id):
    if not enabled():
        raise PermissionError("Search from the dashboard is off in view-only mode.")
    if job_id not in CATALOG:
        raise ValueError("Unknown job")
    with _LOCK:
        return _start_locked(job_id)


def _start_locked(job_id):
    state = _refresh(_read_state())
    if state and state.get("status") in {"running", "paused"}:
        raise ValueError("A search is already running")
    spec = CATALOG[job_id]
    repo = repo_root()
    script = repo.joinpath(*spec["argv"][:1])
    if not script.is_file():
        raise FileNotFoundError(f"Missing {script}")
    job_key = datetime.now(timezone.utc).strftime("%Y%m%dT%H%M%SZ") + "-" + job_id
    log_path = job_dir() / f"{job_key}.log"
    argv = [str(repo / spec["argv"][0]), *spec["argv"][1:]]
    image = resolve_image()
    env = os.environ.copy()
    env.update(
        OMP_NUM_THREADS="1",
        OPENBLAS_NUM_THREADS="1",
        MKL_NUM_THREADS="1",
        COPYFILE_DISABLE="1",
        PYTHONUNBUFFERED="1",
        ROMAN_DISCOVERY_IMAGE=image,
    )
    global _PROC
    handle = log_path.open("w")
    try:
        proc = Popen(
            argv,
            cwd=str(repo),
            env=env,
            stdout=handle,
            stderr=handle,
            start_new_session=True,
        )
    except Exception:
        handle.close()
        raise
    handle.close()
    _PROC = proc
    payload = dict(
        id=job_key,
        job=job_id,
        title=spec["title"],
        detail=spec["detail"],
        pid=proc.pid,
        status="running",
        started_at=_now(),
        paused_at=None,
        finished_at=None,
        returncode=None,
        log_path=str(log_path),
        argv=argv,
        image=image,
    )
    _write_state(payload)
    return payload


def cancel():
    if not enabled():
        raise PermissionError("Search from the dashboard is off in view-only mode.")
    with _LOCK:
        return _cancel_locked()


def _cancel_locked():
    global _PROC
    state = _refresh(_read_state())
    if not state or state.get("status") not in {"running", "paused"}:
        raise ValueError("No search is running")
    pid = int(state["pid"])
    if _container_paused() is True:
        _docker("unpause", CONTAINER)
    _signal_group(pid, signal.SIGCONT)
    _signal_group(pid, signal.SIGTERM)
    if _PROC is not None and _PROC.pid == pid:
        try:
            _PROC.wait(timeout=8)
        except Exception:
            _signal_group(pid, signal.SIGKILL)
            try:
                _PROC.wait(timeout=2)
            except Exception:
                pass
        _PROC = None
    else:
        deadline = time.time() + 8
        while time.time() < deadline and _alive(pid):
            time.sleep(0.2)
        if _alive(pid):
            _signal_group(pid, signal.SIGKILL)
    state["status"] = "failed"
    state["returncode"] = -15
    state["paused_at"] = None
    state["finished_at"] = _now()
    _write_state(state)
    return state


def pause():
    if not enabled():
        raise PermissionError("Search from the dashboard is off in view-only mode.")
    with _LOCK:
        state = _refresh(_read_state())
        if not state or state.get("status") != "running":
            raise ValueError("No search is running")
        frozen = _container_paused()
        if frozen is False:
            proc = _docker("pause", CONTAINER)
            if proc is None or proc.returncode != 0:
                _signal_group(state["pid"], signal.SIGSTOP)
        elif frozen is None:
            _signal_group(state["pid"], signal.SIGSTOP)
        if _container_paused() is not True and not _stopped(state["pid"]):
            raise OSError("Could not pause the search")
        state["status"] = "paused"
        state["paused_at"] = _now()
        _write_state(state)
        return state


def resume():
    if not enabled():
        raise PermissionError("Search from the dashboard is off in view-only mode.")
    with _LOCK:
        return _resume_locked()


def _resume_locked():
    state = _refresh(_read_state())
    if not state or state.get("status") != "paused":
        raise ValueError("No search is paused")
    frozen = _container_paused()
    if frozen is True:
        proc = _docker("unpause", CONTAINER)
        if proc is not None and proc.returncode != 0:
            raise OSError((proc.stderr or proc.stdout or "docker unpause failed").strip())
    _signal_group(state["pid"], signal.SIGCONT)
    state["status"] = "running"
    state["paused_at"] = None
    _write_state(state)
    return state
