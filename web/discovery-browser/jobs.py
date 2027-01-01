"""Start and watch local scans from the dashboard."""
from __future__ import annotations

import json
import math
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
import results

STATE_NAME = "current.json"
CONTAINER = "roman-lmc-discovery-search"
PINNED_IMAGE = "sha256:e30b983ce15858ae8408e6eb3e730d16e1580c4f93fb8809b864e65acc5ec502"
FALLBACK_IMAGE = "sha256:9665fba5e966ddf97c20b23ab5e60f09f3c680f648aabf1b05d49bc8ec462d0c"
STAR_RE = re.compile(r"^WFI(09-[0-9]{1,7}|03-80941)$")
MAX_STARS = 4

# Allowlisted scripts only, each with the settings its own command line accepts.
# MAST acquire is not launched from the dashboard, and frozen thresholds are not settings.
CATALOG = {
    "search": dict(
        title="Search existing photos",
        detail="Run the finder on photos already on this computer. Does not download new exposures.",
        note="About 2 minutes, up to 6 when the computer is busy. Its thresholds are frozen, so they cannot be changed here.",
        argv=("scripts/run_roman_lmc_discovery.sh", "search"),
        container=CONTAINER,
        params=(
            dict(name="include_fresh", flag="--include-fresh", type="bool", default=False,
                 label="Include the wfi09-fresh field", help="Adds a fourth field with 48 visits."),
        ),
    ),
    "ranking": dict(
        title="Rank stars by variability",
        detail="Order every archived light curve by how strongly it varies, whatever the shape. Exploratory: it promotes nothing.",
        note="About 1 minute. The defaults repeat the documented run.",
        argv=("scripts/run_roman_lmc_variability_ranking.sh",),
        container="roman-lmc-variability-ranking",
        image=FALLBACK_IMAGE,
        params=(
            dict(name="min_period_h", flag="--min-period-h", type="float", default=.45, min=.2, max=6,
                 label="Shortest period", unit="hours", help="Shorter periods take longer to search."),
            dict(name="max_period_h", flag="--max-period-h", type="float", default=12, min=1, max=48,
                 label="Longest period", unit="hours", help="Each epoch spans about 21 hours."),
            dict(name="min_points", flag="--min-points", type="int", default=40, min=24, max=400,
                 label="Fewest measurements", unit="points", help="Stars with fewer are skipped."),
            dict(name="review_percent", flag="--review-percent", type="float", default=1, min=.1, max=5,
                 label="Review the top", unit="%", help="Share of ranked stars considered for the review list."),
            dict(name="max_shared_trend", flag="--max-shared-trend", type="float", default=.5, min=.1, max=1,
                 label="Shared trend limit", unit="", help="Drops stars that follow the whole field this closely."),
            dict(name="seed", flag="--seed", type="int", default=20261222, min=0, max=2**31-1,
                 label="Random seed", unit="", help="Changes the shuffles and injected signals."),
        ),
    ),
    "stars": dict(
        title="Check stars in the pixels",
        detail="Two-PSF difference images for chosen stars, compared with ordinary stars in the same frames. Exploratory.",
        note="About 3 minutes per star, up to 8 when the computer is busy. Works for the 380 bright WFI09 stars whose stamps are on this computer.",
        argv=("scripts/run_roman_lmc_star_checks.sh",),
        container="roman-lmc-star-checks",
        image=FALLBACK_IMAGE,
        params=(
            dict(name="stars", flag="--stars", type="stars", default="WFI09-243430, WFI09-244831",
                 label="Stars", help=f"Up to {MAX_STARS} names such as WFI09-243430, separated by commas."),
            dict(name="window_minutes", flag="--window-minutes", type="float", default=15, min=6, max=60,
                 label="Neighbor window", unit="minutes", help="Frames this close decide whether a frame is high or low."),
            dict(name="controls", flag="--controls", type="int", default=30, min=10, max=60,
                 label="Control stars", unit="stars", help="More controls give a better comparison and take longer."),
        ),
    ),
    "watch": dict(
        title="Watch the whole Roman archive",
        detail="Ask MAST what is new in every program, and map where the same sky was photographed more than once. Reads the catalog only.",
        note="About 3 minutes the first time and under 1 minute after that, depending on MAST. Needs the internet. Downloads no images.",
        argv=("scripts/watch_mast_archive.sh",),
        ok_codes=(0, 2),
        params=(
            dict(name="limit", flag="--limit", type="int", default=15, min=5, max=25,
                 label="Regions to list", unit="per group", help="The saved report always holds all of them."),
        ),
    ),
    "releases": dict(
        title="Check for new LMC releases",
        detail="Ask MAST for LMC images this project has not listed yet, in any program. Reads the catalog only.",
        note="1 to 2 minutes, depending on MAST. Needs the internet. Downloads no images and does not change the saved inventory.",
        argv=("scripts/check_mast_lmc_releases.sh",),
        ok_codes=(0, 2),
        params=(),
    ),
}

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
    hidden = {"flag"}
    return [
        dict(id=key, title=row["title"], detail=row["detail"], note=row["note"],
             params=[{k: v for k, v in item.items() if k not in hidden} for item in row["params"]])
        for key, row in CATALOG.items()
    ]


def _value(item, raw):
    """One checked setting. Raises ValueError with a message for the person who typed it."""
    label = item["label"]
    if item["type"] == "bool":
        if not isinstance(raw, bool):
            raise ValueError(f"{label} must be on or off")
        return raw
    if item["type"] == "stars":
        names = [name.upper() for name in re.split(r"[\s,;]+", str(raw)) if name]
        names = list(dict.fromkeys(names))
        if not 1 <= len(names) <= MAX_STARS:
            raise ValueError(f"{label}: give 1 to {MAX_STARS} names")
        for name in names:
            if not STAR_RE.fullmatch(name):
                raise ValueError(f"{label}: {name[:40]} has no stamps here. Use names such as WFI09-243430")
        return ",".join(names)
    try:
        number = float(raw) if not isinstance(raw, bool) else math.nan
    except (TypeError, ValueError):
        number = math.nan
    if not math.isfinite(number) or (item["type"] == "int" and number != int(number)):
        kind = "a whole number" if item["type"] == "int" else "a number"
        raise ValueError(f"{label} must be {kind}")
    if not item["min"] <= number <= item["max"]:
        raise ValueError(f"{label} must be between {item['min']} and {item['max']}")
    return int(number) if item["type"] == "int" else number


def settings(job_id, given=None):
    """Checked values for every setting of a scan, with defaults filled in."""
    items = CATALOG[job_id]["params"]
    given = {} if given is None else given
    if not isinstance(given, dict):
        raise ValueError("Settings must be a set of names and values")
    unknown = sorted(set(given) - {item["name"] for item in items})
    if unknown:
        raise ValueError(f"Unknown setting: {str(unknown[0])[:40]}")
    values = {item["name"]: _value(item, given.get(item["name"], item["default"])) for item in items}
    if job_id == "ranking" and values["max_period_h"] < 1.5*values["min_period_h"]:
        raise ValueError("Longest period must be at least 1.5 times the shortest period")
    return values


def arguments(job_id, values):
    """Command-line words for the settings. Lists are passed straight to the script, never through a shell."""
    words = []
    for item in CATALOG[job_id]["params"]:
        value = values[item["name"]]
        if item["type"] == "bool":
            words += [item["flag"]] if value else []
        else:
            words += [item["flag"], str(value)]
    return words


def machine_load():
    try:
        return dict(load=round(os.getloadavg()[0], 1), cores=os.cpu_count() or 1)
    except OSError:
        return None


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


def _container(state):
    return (state or {}).get("container", CONTAINER)


def _container_paused(container=CONTAINER):
    if not container:
        return None
    proc = _docker("inspect", "-f", "{{.State.Paused}}", container)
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


def _log_tail(path, limit=120):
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
    good = CATALOG.get(state.get("job"), {}).get("ok_codes", (0,))
    state["status"] = "succeeded" if code in good else "failed"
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
    if state.get("job", "search") != "search":
        # The other scans keep no shared ledger. Their sealed archive is the proof that they finished.
        archived = results.newest(state["job"])
        return 0 if archived and archived >= re.sub(r"[-:]", "", started) else None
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
        machine=machine_load(),
    )
    if state:
        payload["log"] = _log_tail(state.get("log_path"))
        if state.get("status") == "failed":
            payload["error"] = _error_message(payload["log"])
    if busy and not payload["error"]:
        payload["error"] = busy
    return payload


def start(job_id, given=None):
    if not enabled():
        raise PermissionError("Scans from the dashboard are off in view-only mode.")
    if job_id not in CATALOG:
        raise ValueError("Unknown job")
    values = settings(job_id, given)
    with _LOCK:
        return _start_locked(job_id, values)


def _start_locked(job_id, values):
    state = _refresh(_read_state())
    if state and state.get("status") in {"running", "paused"}:
        raise ValueError("A scan is already running")
    spec = CATALOG[job_id]
    repo = repo_root()
    script = repo.joinpath(*spec["argv"][:1])
    if not script.is_file():
        raise FileNotFoundError(f"Missing {script}")
    job_key = datetime.now(timezone.utc).strftime("%Y%m%dT%H%M%SZ") + "-" + job_id
    log_path = job_dir() / f"{job_key}.log"
    argv = [str(repo / spec["argv"][0]), *spec["argv"][1:], *arguments(job_id, values)]
    image = None
    if spec.get("image"):
        image = spec["image"]
        if not _image_present(image):
            raise FileNotFoundError(f"The science Docker image is not on this computer, or Docker is not running (need {image}).")
    elif spec.get("container"):
        image = resolve_image()
    env = os.environ.copy()
    env.update(
        OMP_NUM_THREADS="1",
        OPENBLAS_NUM_THREADS="1",
        MKL_NUM_THREADS="1",
        COPYFILE_DISABLE="1",
        PYTHONUNBUFFERED="1",
    )
    if job_id == "search":
        env["ROMAN_DISCOVERY_IMAGE"] = image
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
        container=spec.get("container"),
        params=values,
    )
    _write_state(payload)
    return payload


def cancel():
    if not enabled():
        raise PermissionError("Scans from the dashboard are off in view-only mode.")
    with _LOCK:
        return _cancel_locked()


def _cancel_locked():
    global _PROC
    state = _refresh(_read_state())
    if not state or state.get("status") not in {"running", "paused"}:
        raise ValueError("No scan is running")
    pid = int(state["pid"])
    container = _container(state)
    if _container_paused(container) is True:
        _docker("unpause", container)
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
    if _container_paused(container) is not None:
        _docker("rm", "-f", container)      # its launcher is gone, so nothing else will stop it
    state["status"] = "failed"
    state["returncode"] = -15
    state["paused_at"] = None
    state["finished_at"] = _now()
    _write_state(state)
    return state


def pause():
    if not enabled():
        raise PermissionError("Scans from the dashboard are off in view-only mode.")
    with _LOCK:
        state = _refresh(_read_state())
        if not state or state.get("status") != "running":
            raise ValueError("No scan is running")
        container = _container(state)
        frozen = _container_paused(container)
        if frozen is False:
            proc = _docker("pause", container)
            if proc is None or proc.returncode != 0:
                _signal_group(state["pid"], signal.SIGSTOP)
        elif frozen is None:
            _signal_group(state["pid"], signal.SIGSTOP)
        if _container_paused(container) is not True and not _stopped(state["pid"]):
            raise OSError("Could not pause the scan")
        state["status"] = "paused"
        state["paused_at"] = _now()
        _write_state(state)
        return state


def resume():
    if not enabled():
        raise PermissionError("Scans from the dashboard are off in view-only mode.")
    with _LOCK:
        return _resume_locked()


def _resume_locked():
    state = _refresh(_read_state())
    if not state or state.get("status") != "paused":
        raise ValueError("No scan is paused")
    container = _container(state)
    frozen = _container_paused(container)
    if frozen is True:
        proc = _docker("unpause", container)
        if proc is not None and proc.returncode != 0:
            raise OSError((proc.stderr or proc.stdout or "docker unpause failed").strip())
    _signal_group(state["pid"], signal.SIGCONT)
    state["status"] = "running"
    state["paused_at"] = None
    _write_state(state)
    return state
