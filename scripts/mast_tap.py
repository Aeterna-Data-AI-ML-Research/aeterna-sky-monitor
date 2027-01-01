"""Small client for the public MAST catalog service. Reads catalog rows only, never image files."""
from __future__ import annotations

import csv
import io
import re
from datetime import datetime, timedelta, timezone
from urllib.error import HTTPError, URLError
from urllib.parse import urlencode
from urllib.request import Request, urlopen

TAP = "https://mast.stsci.edu/vo-tap/api/v0.1/caom/sync"
MJD_EPOCH = datetime(1858, 11, 17, tzinfo=timezone.utc)


class QueryIncomplete(RuntimeError):
    """MAST returned a truncated or unusable catalog page."""


def mjd_to_utc(value):
    return MJD_EPOCH + timedelta(days=float(value))


def _server_message(exc):
    """The service's own explanation, without markup. An unreadable body must not hide the status code."""
    try:
        text = exc.read(2000).decode("utf-8", "replace")
    except Exception:
        return ""
    words = " ".join(re.sub(r"<[^>]*>", " ", text).split())
    return f": {words[:200]}" if words else ""


def http_get(url, timeout=90, headers=None, opener=urlopen):
    request = Request(url, headers=headers or {"Accept": "text/csv"})
    try:
        with opener(request, timeout=timeout) as response:
            return response.read()
    except HTTPError as exc:
        raise QueryIncomplete(f"HTTP {exc.code} for {url.split('?', 1)[0]}{_server_message(exc)}") from None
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
