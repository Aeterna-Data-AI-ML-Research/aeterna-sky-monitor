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
DATASET_RE = re.compile(r"^[a-z0-9][a-z0-9-]{2,60}$")
TRACKS_RE = re.compile(r"^configs/tracks-[a-z0-9-]+\.json$")
STAMP_RE = re.compile(r"^[JM][0-9]+\.[0-9]{5}[+-][0-9]+\.[0-9]{5}$")
RUN_RE = re.compile(r"^\d{8}T\d{6}Z$")
MAX_STARS = 4
SCHEMA_IMAGE = "sha256:8c55677e2dd29ae4d8fdbcf1c9bfe6be4b9e0ff696ea999a835db57f3bc9017b"
SWEEP = Path(os.environ.get("ROMAN_17DET_STORAGE_ROOT", "/Volumes/RomanSweep"))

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
    "catalog_rank": dict(
        title="Rank stars in a long series",
        detail="Rank official catalog measurements from one long series, and test the few-visit method on the same series. Opens no images.",
        note="Uses catalogs already on this computer. The result is exploratory and promotes nothing.",
        argv=("scripts/run_roman_catalog_search.sh", "rank"),
        container="roman-catalog-search",
        image=FALLBACK_IMAGE,
        params=(
            dict(name="dataset", type="choice", place="positional", default="1098-f129-wfi09-a",
                 label="Series", help="A frozen list whose catalogs are already on this computer."),
        ),
    ),
    "few_visit": dict(
        title="Search a field seen a few times",
        detail="Frozen few-visit search over one or more catalog lists. Opens no images.",
        note="Every catalog of each chosen list must already be on this computer.",
        argv=("scripts/run_roman_catalog_search.sh", "few-visit"),
        container="roman-catalog-search",
        image=FALLBACK_IMAGE,
        params=(
            dict(name="datasets", type="datasets", place="positional",
                 default="1400-f087-deep-a, 1400-f106-deep-a, 1400-f129-deep-a, 1400-f146-deep-a, 1400-f213-deep-a",
                 label="Lists", help="One or more frozen list names, separated by commas."),
        ),
    ),
    "movers": dict(
        title="Search for moving objects",
        detail="Find objects that move across a series with fixed pointing. Opens no images.",
        note="Uses the catalogs of one frozen list already on this computer.",
        argv=("scripts/run_roman_catalog_search.sh", "movers"),
        container="roman-catalog-search",
        image=FALLBACK_IMAGE,
        params=(
            dict(name="dataset", type="choice", place="positional", default="1083-f106-wfi09-a",
                 label="Series", help="A frozen list with a fixed pointing."),
        ),
    ),
    "movers_again": dict(
        title="Look for those tracks again",
        detail="Check a frozen moving-object list in later series of the same field.",
        note="Needs the frozen track file and the catalogs of each later series.",
        argv=("scripts/run_roman_catalog_search.sh", "movers-again"),
        container="roman-catalog-search",
        image=FALLBACK_IMAGE,
        params=(
            dict(name="tracks", type="choice", place="env", env="TRACKS", default="configs/tracks-1083-f106-wfi09-a.json",
                 label="Frozen tracks", help="A track list saved under configs."),
            dict(name="datasets", type="datasets", place="positional", default="1083-f158-wfi09-a, 1083-f146-wfi09-a",
                 label="Later series", help="One or more frozen lists, separated by commas."),
        ),
    ),
    "stamp_checks": dict(
        title="Check stars or tracks in the images",
        detail="Cut out the pixels around chosen catalog stars, or around the predicted places of moving objects.",
        note="The first step needs the internet if the cutouts are not already here. The check itself is offline.",
        argv=("scripts/run_roman_stamp_checks.sh",),
        container="roman-stamp-check",
        image=FALLBACK_IMAGE,
        needs_network=True,
        params=(
            dict(name="run", type="text", place="positional", default="20270101T141004Z",
                 label="Catalog run", help="A finished folder name from the catalog search."),
            dict(name="max_mb", type="int", place="positional", default=200, min=1, max=20000,
                 label="Download limit", unit="MB", help="Stop if the cutouts would exceed this."),
            dict(name="names", type="stamps", place="positional", default="J135.77512-69.78605, J135.95719-69.84988",
                 label="Stars or objects", help="Names from that run, such as J135.77512-69.78605. Do not mix stars and moving objects."),
        ),
    ),
    "known_asteroids": dict(
        title="Match known asteroids",
        detail="Ask whether known asteroids stood at the places of a frozen moving-object list.",
        note="Several minutes. Needs the internet. Sends only a sky position, a time, and the telescope.",
        argv=("scripts/match_known_asteroids.py",),
        needs_network=True,
        params=(
            dict(name="tracks", type="choice", place="positional", default="configs/tracks-1083-f106-wfi09-a.json",
                 label="Frozen tracks", help="A track list saved under configs."),
        ),
    ),
    "star_catalogs": dict(
        title="Search catalogs around ranked stars",
        detail="Look through the 25-catalog roster around ranked LMC stars. Downloads no photos.",
        note="Needs the internet. Leave the names blank to use the default ranked stars.",
        argv=("scripts/run_roman_lmc_star_check_catalogs.sh",),
        container="roman-lmc-star-check-catalogs",
        image=FALLBACK_IMAGE,
        needs_network=True,
        params=(
            dict(name="stars", type="text", place="positional", default="",
                 label="Stars", help="Optional names such as WFI09-243430, separated by commas. Blank uses the script default."),
        ),
    ),
    "class_search": dict(
        title="Search for eclipses and periodic stars",
        detail="Sprint B class search on the LMC commissioning field. Flares stay off.",
        note="Needs the RomanSweep archive and both pinned images. Writes a new run; it does not replace an archived receipt.",
        argv=("scripts/run_dashboard_class_search.sh",),
        image=FALLBACK_IMAGE,
        params=(
            dict(name="config", type="choice", place="positional", default="configs/lmc_commissioning_m.json",
                 label="Survey plan", help="The frozen Sprint B configuration."),
        ),
    ),
    "nonperiodic": dict(
        title="Search for non-periodic changes",
        detail="Scan the LMC photos already on this computer for changes that are not a repeating cycle.",
        note="Offline. Uses photos and earlier discovery files already on this computer.",
        argv=("scripts/run_roman_lmc_nonperiodic.sh",),
        image=FALLBACK_IMAGE,
        params=(
            dict(name="mode", type="choice", place="positional", default="scan",
                 label="Mode", help="Scan the LMC photos, or replay the OGLE control."),
        ),
    ),
    "stellar": dict(
        title="Search stellar light curves",
        detail="Catalog, search, and follow up stellar light curves from the 17-detector sweep.",
        note="Needs the RomanSweep archive. The catalog steps need the internet.",
        argv=("scripts/run_dashboard_stellar_search.sh",),
        image=FALLBACK_IMAGE,
        needs_network=True,
        params=(),
    ),
    "transits": dict(
        title="Search for repeating transits",
        detail="Replay the frozen LMC transit benchmark from an archived overnight run.",
        note="Needs the pinned finder image and an earlier overnight archive.",
        argv=("scripts/run_dashboard_transits.sh",),
        image=PINNED_IMAGE,
        params=(
            dict(name="mode", type="choice", place="positional", default="transits",
                 label="Search", help="The frozen transit benchmark, or the bright-star transit screen."),
            dict(name="continue_from", type="text", place="positional", default="20261211T043401Z",
                 label="Earlier overnight run", help="An archived run under outputs/roman-lmc-night."),
        ),
    ),
    "offcenter": dict(
        title="Search off-center sources",
        detail="Extract, search, or check sources that do not sit on the usual star positions.",
        note="Offline. A search or check needs the earlier extract run it continues.",
        argv=("scripts/run_roman_lmc_offcenter.sh",),
        image=FALLBACK_IMAGE,
        params=(
            dict(name="stage", type="choice", place="positional", default="search",
                 label="Stage", help="Extract a new set, or search and check an earlier extract."),
            dict(name="parent", type="text", place="positional", default="20261215T074759Z",
                 label="Earlier run", help="Required for search, vet, and diagnose. Leave the extract stage without it."),
        ),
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
        path.mkdir(parents=True, exist_ok=True)
    return path


def state_path():
    return job_dir() / STATE_NAME


def _choices(item):
    if item.get("choices"):
        return list(item["choices"])
    root = repo_root()
    if item["name"] == "dataset" or item["type"] == "datasets" or (item["name"] == "datasets"):
        folder = root / "configs" / "datasets"
        if folder.is_dir():
            return sorted(path.stem for path in folder.glob("*.json") if not path.name.startswith("._"))
    if item["name"] == "tracks":
        return sorted(f"configs/{path.name}" for path in (root / "configs").glob("tracks-*.json") if not path.name.startswith("._"))
    if item["name"] == "config":
        return ["configs/lmc_commissioning_m.json", "configs/known_objects_19.json"]
    if item["name"] == "mode" and item.get("default") == "scan":
        return ["scan", "control"]
    if item["name"] == "mode" and item.get("default") == "transits":
        return ["transits", "bright"]
    if item["name"] == "stage":
        return ["extract", "search", "vet", "diagnose"]
    return []


def catalog():
    hidden = {"flag", "place", "env"}
    rows = []
    for key, row in CATALOG.items():
        params = []
        for item in row["params"]:
            shown = {k: v for k, v in item.items() if k not in hidden}
            if item["type"] == "choice":
                shown["choices"] = _choices(item)
            params.append(shown)
        rows.append(dict(id=key, title=row["title"], detail=row["detail"], note=row["note"], params=params))
    return rows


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
    if item["type"] in {"text", "choice", "datasets", "stamps"}:
        text = str(raw).strip()
        if item["type"] == "choice":
            allowed = _choices(item) or [item["default"]]
            if text not in allowed and text != item["default"]:
                raise ValueError(f"{label}: choose one of the listed values")
            return text
        if item["type"] == "datasets":
            names = [name for name in re.split(r"[\s,;]+", text) if name]
            names = list(dict.fromkeys(names))
            if not 1 <= len(names) <= 8:
                raise ValueError(f"{label}: give 1 to 8 list names")
            for name in names:
                if not DATASET_RE.fullmatch(name):
                    raise ValueError(f"{label}: {name[:40]} is not a frozen list name")
            return " ".join(names)
        if item["type"] == "stamps":
            names = [name for name in re.split(r"[\s,;]+", text) if name]
            names = list(dict.fromkeys(names))
            if not names:
                raise ValueError(f"{label}: give at least one name")
            kind = names[0][:1]
            for name in names:
                if not STAMP_RE.fullmatch(name) or name[:1] != kind:
                    raise ValueError(f"{label}: use star names or moving-object names, not a mix")
            return " ".join(names)
        if item["name"] in {"run", "parent", "continue_from"} and text and not RUN_RE.fullmatch(text):
            raise ValueError(f"{label}: use a run name such as 20270101T141004Z")
        if item["name"] == "tracks" and not TRACKS_RE.fullmatch(text):
            raise ValueError(f"{label}: use a file such as configs/tracks-1083-f106-wfi09-a.json")
        if item["name"] == "stars" and text:
            names = [name.upper() for name in re.split(r"[\s,;]+", text) if name]
            for name in names:
                if not STAR_RE.fullmatch(name):
                    raise ValueError(f"{label}: {name[:40]} is not a ranked star name")
            return " ".join(names)
        return text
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
        if item.get("place") == "env":
            continue
        value = values[item["name"]]
        if item.get("place") == "positional":
            if item["name"] == "parent" and values.get("stage") == "extract":
                continue
            if item["name"] == "stars" and not value:
                continue
            words += str(value).split()
        elif item["type"] == "bool":
            words += [item["flag"]] if value else []
        else:
            words += [item["flag"], str(value)]
    return words


def _need_network(reason):
    if os.environ.get("ROMAN_NETWORK_DISABLED") == "1":
        raise ConnectionError(f"{reason} Needs the internet, and network use is turned off.")
    import socket
    try:
        socket.create_connection(("1.1.1.1", 443), timeout=3).close()
    except OSError as exc:
        raise ConnectionError(f"{reason} The internet is not reachable from this computer.") from exc


def preflight(job_id, values):
    """Refuse a launch before the script starts when a required input is missing."""
    spec = CATALOG[job_id]
    root = repo_root()
    if spec.get("needs_network"):
        _need_network(spec["title"] + ".")
    datasets = []
    if "dataset" in values:
        datasets.append(values["dataset"])
    if "datasets" in values:
        datasets.extend(values["datasets"].split())
    for name in datasets:
        if not (root / "configs" / "datasets" / f"{name}.json").is_file():
            raise FileNotFoundError(f"No frozen list named {name}")
        if not (root / "data" / "roman-datasets" / name / "cat" / "manifest.json").is_file():
            raise FileNotFoundError(f"Fetch the catalogs of {name} first")
    if "tracks" in values and not (root / values["tracks"]).is_file():
        raise FileNotFoundError(f"Missing frozen tracks {values['tracks']}")
    if job_id == "stamp_checks":
        source = root / "outputs" / "roman-catalog-search" / values["run"]
        if not (source / "SHA256SUMS").is_file():
            raise FileNotFoundError(f"No sealed catalog run named {values['run']}")
    if job_id == "class_search":
        if not (root / values["config"]).is_file():
            raise FileNotFoundError(f"Missing survey plan {values['config']}")
        if not (SWEEP / "archives").is_dir():
            raise FileNotFoundError("Class search needs the RomanSweep archive")
        if not _image_present(SCHEMA_IMAGE):
            raise FileNotFoundError(f"The schema Docker image is not on this computer (need {SCHEMA_IMAGE}).")
    if job_id == "stellar":
        if not (SWEEP / ".roman-17det-storage").is_file() or not (SWEEP / "work" / "20261211T134603Z" / "progress.sqlite3").is_file():
            raise FileNotFoundError("Stellar search needs the RomanSweep archive")
    if job_id == "transits":
        prior = root / "outputs" / "roman-lmc-night" / values["continue_from"]
        if not prior.is_dir():
            raise FileNotFoundError(f"No overnight run named {values['continue_from']}")
    if job_id == "offcenter" and values["stage"] != "extract":
        parent = root / "outputs" / "roman-lmc-offcenter" / values["parent"]
        if not parent.is_dir():
            raise FileNotFoundError(f"No off-center run named {values['parent']}")
    if job_id == "nonperiodic":
        for path in (root / "tmp" / "roman-lmc-discovery", root / "outputs" / "roman-lmc-discovery",
                     root / "outputs" / "roman-independent-transits" / "metadata"):
            if not path.exists():
                raise FileNotFoundError(f"Non-periodic search needs {path.relative_to(root)}")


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


def _progress(state, lines):
    """A short live summary for the progress modal."""
    useful = [line.strip() for line in lines if line.strip()]
    latest = useful[-1] if useful else "Waiting for the first output."
    stats = []
    if state.get("status") == "succeeded" and state.get("job") in results.KINDS:
        try:
            saved = results.load(state["job"])
        except (OSError, ValueError, KeyError):
            saved = None
        if saved and saved.get("run"):
            stats = saved.get("stats") or []
            if saved.get("note"):
                latest = saved["note"]
    return dict(latest=latest[:240], lines=len(useful), stats=stats)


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
        progress=None,
    )
    if state:
        payload["log"] = _log_tail(state.get("log_path"))
        payload["progress"] = _progress(state, payload["log"])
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
    preflight(job_id, values)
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
    for item in spec["params"]:
        if item.get("place") == "env":
            env[item["env"]] = str(values[item["name"]])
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
