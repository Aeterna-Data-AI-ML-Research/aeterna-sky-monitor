"""HTTP API and UI for Aeterna Sky Monitor."""
from __future__ import annotations

import json
import sqlite3
from pathlib import Path

from fastapi import FastAPI, HTTPException, Request
from fastapi.concurrency import run_in_threadpool
from fastapi.middleware.trustedhost import TrustedHostMiddleware
from fastapi.responses import FileResponse, JSONResponse
from fastapi.staticfiles import StaticFiles

import browser
import jobs
import results
import sources

STATIC = Path(__file__).resolve().parent / "static"
app = FastAPI(title="Aeterna Sky Monitor")
# Without this, a website could point its own name at this computer and read or start scans from the user's browser.
app.add_middleware(TrustedHostMiddleware, allowed_hosts=["127.0.0.1", "localhost"])


def fail(exc):
    if isinstance(exc, (ValueError, FileNotFoundError, ConnectionError)):
        raise HTTPException(status_code=400, detail=str(exc)) from exc
    raise HTTPException(status_code=503, detail=str(exc)) from exc


def require_local(request: Request):
    """Block cross-site form posts. Browsers will not add this header without a preflight."""
    if request.headers.get("x-aeterna-request") != "1":
        raise HTTPException(
            status_code=403,
            detail="This action only runs from the local dashboard.",
        )


@app.get("/api/health")
def health():
    discovery, verification = browser.roots()
    payload = dict(
        ok=browser.sqlite_path().is_file(),
        discovery=str(discovery),
        verification=str(verification),
        sqlite=str(browser.sqlite_path()),
        jobs=jobs.enabled(),
    )
    if not payload["ok"]:
        return JSONResponse(payload, status_code=503)
    return payload


@app.get("/api/dashboard")
def dashboard(since: str = "", until: str = "", preset: str = "all"):
    try:
        return browser.dashboard(since or None, until or None, preset or None)
    except (ValueError, FileNotFoundError, sqlite3.OperationalError, OSError) as exc:
        fail(exc)


@app.get("/api/scoreboard")
def scoreboard():
    return browser.scoreboard()


@app.get("/api/search")
def search(q: str = "", bucket: str = "", limit: int = 80):
    try:
        return dict(results=browser.search(q, bucket, limit))
    except (ValueError, FileNotFoundError, sqlite3.OperationalError, OSError) as exc:
        fail(exc)


@app.get("/api/star/{candidate_id}")
def star(candidate_id: str):
    try:
        return browser.star_record(candidate_id)
    except (ValueError, FileNotFoundError, sqlite3.OperationalError, OSError) as exc:
        fail(exc)


@app.get("/api/jobs")
def job_status():
    try:
        return jobs.status()
    except (ValueError, FileNotFoundError, sqlite3.OperationalError, OSError) as exc:
        fail(exc)


@app.post("/api/jobs/stop")
def job_cancel(request: Request):
    require_local(request)
    try:
        return jobs.cancel()
    except PermissionError as exc:
        raise HTTPException(status_code=403, detail=str(exc)) from exc
    except (ValueError, OSError) as exc:
        fail(exc)


@app.post("/api/jobs/pause")
def job_pause(request: Request):
    require_local(request)
    try:
        return jobs.pause()
    except PermissionError as exc:
        raise HTTPException(status_code=403, detail=str(exc)) from exc
    except (ValueError, OSError) as exc:
        fail(exc)


@app.post("/api/jobs/resume")
def job_resume(request: Request):
    require_local(request)
    try:
        return jobs.resume()
    except PermissionError as exc:
        raise HTTPException(status_code=403, detail=str(exc)) from exc
    except (ValueError, OSError) as exc:
        fail(exc)


@app.get("/api/sources")
def source_status():
    return sources.status()


@app.post("/api/sources/check")
def source_check(request: Request):
    require_local(request)
    try:
        return sources.start_check()
    except sources.ArchiveError as exc:
        fail(exc)


@app.get("/api/sources/available")
def source_available(offset: int = 0, limit: int = 40, program: str = "", detector: str = "", status: str = ""):
    return sources.available(offset, limit, program, detector, status)


@app.get("/api/sources/detector")
def source_detector(program: str, detector: str, filter: str = "F146"):
    try:
        return sources.detector_view(program, detector, filter)
    except ValueError as exc:
        fail(exc)


@app.post("/api/sources/download")
async def source_download(request: Request):
    require_local(request)
    files = []
    raw = await request.body()
    if raw:
        try:
            body = json.loads(raw)
        except json.JSONDecodeError as exc:
            raise HTTPException(status_code=400, detail="Choose at least one file") from exc
        if isinstance(body, dict) and isinstance(body.get("files"), list):
            files = body["files"]
    try:
        return sources.start_download(files)
    except (sources.ArchiveError, ValueError) as exc:
        fail(exc)


@app.post("/api/sources/stop")
def source_stop(request: Request):
    require_local(request)
    return sources.stop()


@app.get("/api/results/{kind}")
def saved_results(kind: str, run: str = ""):
    try:
        return results.load(kind, run)
    except (ValueError, KeyError, OSError) as exc:
        fail(exc)


@app.post("/api/jobs")
async def job_start(request: Request, job: str = "search"):
    require_local(request)
    given = {}
    raw = await request.body()
    if raw:
        try:
            body = json.loads(raw)
        except ValueError as exc:
            raise HTTPException(status_code=400, detail="The settings could not be read") from exc
        given = body.get("params", {}) if isinstance(body, dict) else body
    try:
        return await run_in_threadpool(jobs.start, job, given)
    except PermissionError as exc:
        raise HTTPException(status_code=403, detail=str(exc)) from exc
    except (ValueError, FileNotFoundError, OSError) as exc:
        fail(exc)


@app.get("/api/tables")
def tables():
    return dict(tables=list(browser.TABLES))


@app.get("/api/tables/{name}")
def table(name: str, q: str = "", limit: int = 50, offset: int = 0):
    try:
        return browser.table_rows(name, limit=limit, offset=offset, query=q)
    except (ValueError, FileNotFoundError, sqlite3.OperationalError, OSError) as exc:
        fail(exc)


@app.get("/")
def home():
    return FileResponse(STATIC / "index.html")


app.mount("/static", StaticFiles(directory=STATIC), name="static")
