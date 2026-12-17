"""Start and watch local discovery searches from the dashboard."""
from __future__ import annotations

import json
import os
import signal
import time
from datetime import datetime, timezone
from pathlib import Path
from subprocess import Popen, run as run_cmd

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
_PROC = None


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
    except (OSError, TimeoutError):
        return None


def _container_paused():
    proc = _docker("inspect", "-f", "{{.State.Paused}}", CONTAINER)
    if proc is None or proc.returncode != 0:
        return None
    return proc.stdout.strip().lower() == "true"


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
        code = 1
    return _finish(state, code)


def status():
    state = _refresh(_read_state())
    scan = browser.live_scan()
    payload = dict(
        enabled=enabled(),
        catalog=catalog(),
        job=state,
        pipeline=scan.get("pipeline") or dict(run=None, events=[]),
        scan=scan,
        log=[],
    )
    if state:
        payload["log"] = _log_tail(state.get("log_path"))
    return payload


def start(job_id):
    if not enabled():
        raise PermissionError("Search from the dashboard is off in view-only mode.")
    if job_id not in CATALOG:
        raise ValueError("Unknown job")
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
    env = os.environ.copy()
    env.update(
        OMP_NUM_THREADS="1",
        OPENBLAS_NUM_THREADS="1",
        MKL_NUM_THREADS="1",
        COPYFILE_DISABLE="1",
        PYTHONUNBUFFERED="1",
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
    )
    _write_state(payload)
    return payload


def cancel():
    global _PROC
    if not enabled():
        raise PermissionError("Search from the dashboard is off in view-only mode.")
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
    state["status"] = "paused"
    state["paused_at"] = _now()
    _write_state(state)
    return state


def resume():
    if not enabled():
        raise PermissionError("Search from the dashboard is off in view-only mode.")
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
