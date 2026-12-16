"""HTTP API and UI for the local Roman discovery ledger."""
from __future__ import annotations

from pathlib import Path

from fastapi import FastAPI, HTTPException
from fastapi.responses import FileResponse
from fastapi.staticfiles import StaticFiles

import browser

STATIC = Path(__file__).resolve().parent / "static"
app = FastAPI(title="Roman discovery browser")


def fail(exc):
    raise HTTPException(status_code=400, detail=str(exc)) from exc


@app.get("/api/health")
def health():
    discovery, verification = browser.roots()
    return dict(
        ok=browser.sqlite_path().is_file(),
        discovery=str(discovery),
        verification=str(verification),
        sqlite=str(browser.sqlite_path()),
    )


@app.get("/api/scoreboard")
def scoreboard():
    return browser.scoreboard()


@app.get("/api/search")
def search(q: str = "", bucket: str = "", limit: int = 80):
    try:
        return dict(results=browser.search(q, bucket, limit))
    except ValueError as exc:
        fail(exc)


@app.get("/api/star/{candidate_id}")
def star(candidate_id: str):
    try:
        return browser.star_record(candidate_id)
    except ValueError as exc:
        fail(exc)


@app.get("/api/tables")
def tables():
    return dict(tables=list(browser.TABLES))


@app.get("/api/tables/{name}")
def table(name: str, q: str = "", limit: int = 50, offset: int = 0):
    try:
        return browser.table_rows(name, limit=limit, offset=offset, query=q)
    except ValueError as exc:
        fail(exc)


@app.get("/")
def home():
    return FileResponse(STATIC / "index.html")


app.mount("/static", StaticFiles(directory=STATIC), name="static")
