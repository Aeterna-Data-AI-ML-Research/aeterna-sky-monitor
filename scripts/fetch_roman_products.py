#!/usr/bin/env python3
"""Download the official MAST products of a frozen exposure list, for any Roman program, filter and detector.

    fetch_roman_products.py configs/datasets/1098-f129-wfi09-a.json --pick 5
    fetch_roman_products.py configs/datasets/1098-f129-wfi09-a.json --max-total-mb 1500

Files go to data/roman-datasets/<dataset>/<product>/ with a manifest of sizes and checksums. A second
run rechecks each local file against the MAST digest and fetches anything missing or stale. Nothing
is fetched beyond the byte limit.
"""
from __future__ import annotations

import argparse
import hashlib
import json
import re
import shutil
import sys
import threading
import time
from concurrent.futures import ThreadPoolExecutor
from datetime import datetime, timezone
from http.client import HTTPException
from pathlib import Path
from urllib.error import HTTPError
from urllib.parse import quote, urljoin, urlsplit
from urllib.request import HTTPRedirectHandler, Request, build_opener

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / "scripts"))

from watch_mast_archive import load_dataset, write_whole  # noqa: E402

RETRIEVE = "https://mast.stsci.edu/search/roman/api/v0.1/retrieve_product?product_name="
DOWNLOAD_INFO = "https://mast.stsci.edu/search/roman/api/v0.1/get_product_dl_info?product_name="
SHA256_HEX = re.compile(r"^[0-9a-f]{64}$")
MD5_HEX = re.compile(r"^[0-9a-f]{32}$")
OUT = ROOT / "data/roman-datasets"
MIB = 1 << 20
FILE_CAP = 300 * MIB      # The project's limit for any single transfer.
KEEP_FREE = 10 << 30      # Bytes of disk that must stay free.
CHUNK = 1 << 18
WORKERS = 4
ATTEMPTS = 4
MARK = b"PAR1"            # First and last bytes of a Parquet file.
PRODUCTS = {"cat": "_cat.parquet"}


class FetchError(RuntimeError):
    """A download that cannot be trusted or must not continue."""


class _NoRedirect(HTTPRedirectHandler):
    def redirect_request(self, *args, **kwargs):
        return None


_OPENER = build_opener(_NoRedirect)


def open_url(url, headers=None, timeout=60):
    """One request without following redirects, so the storage host can be checked first."""
    return _OPENER.open(Request(url, headers=headers or {}), timeout=timeout)


def _digest(payload, name, pattern):
    checksums = payload.get("checksums") if isinstance(payload.get("checksums"), dict) else {}
    value = payload.get(name) or checksums.get(name) or payload.get(name.upper())
    if not value:
        return None
    value = str(value).strip().strip('"').lower()
    if pattern.fullmatch(value) is None:
        raise FetchError(f"MAST returned a malformed {name} digest")
    return value


def archive_digests(product, opener=open_url):
    """MAST-supplied SHA-256 and MD5. An ETag is never a content hash."""
    try:
        with opener(DOWNLOAD_INFO + quote(product)) as response:
            payload = json.loads(response.read().decode())
    except (HTTPError, OSError, ValueError) as error:
        raise FetchError(f"{product}: MAST download info failed ({type(error).__name__})") from None
    if not isinstance(payload, dict):
        raise FetchError(f"{product}: MAST download info was not an object")
    sha256, md5 = _digest(payload, "sha256", SHA256_HEX), _digest(payload, "md5", MD5_HEX)
    if not sha256 and not md5:
        raise FetchError(f"{product}: MAST supplied no SHA-256 or MD5 digest")
    return sha256, md5


def signed_url(product, opener=open_url):
    """The short-lived storage link MAST issues for a product, and its address without the signature."""
    url = RETRIEVE + quote(product)
    try:
        with opener(url, {"Range": "bytes=0-0"}):
            raise FetchError(f"{product}: MAST gave no storage link")
    except HTTPError as error:
        target = error.headers.get("Location") if error.code in (301, 302, 303, 307, 308) else None
        if not target:
            raise
    parts = urlsplit(urljoin(url, target))
    if parts.scheme != "https" or not (parts.hostname or "").endswith(".amazonaws.com") \
            or parts.path.rsplit("/", 1)[-1] != product:
        raise FetchError(f"{product}: MAST sent an unexpected storage link")
    if parts.port == 443:
        parts = parts._replace(netloc=parts.hostname)     # The signature covers the bare host name.
    return parts.geturl(), f"{parts.hostname}{parts.path}"


class Budget:
    """Bytes this run may still download, shared by all workers."""

    def __init__(self, limit):
        self.left, self.lock = limit, threading.Lock()

    def take(self, size, product):
        with self.lock:
            if size > self.left:
                raise FetchError(f"{product}: {size/MIB:.0f} MiB would pass the limit set for this run")
            self.left -= size

    def give_back(self, size):
        with self.lock:
            self.left += size


def sha256_file(path):
    digest = hashlib.sha256()
    with path.open("rb") as stream:
        for block in iter(lambda: stream.read(MIB), b""):
            digest.update(block)
    return digest.hexdigest()


def download(product, folder, budget, opener=open_url, sleep=time.sleep):
    """Fetch one product beside its final name, check it, then rename it into place."""
    staged = folder / f"{product}.part"
    for attempt in range(1, ATTEMPTS + 1):
        taken = 0
        try:
            sha256_archive, md5_archive = archive_digests(product, opener)
            url, address = signed_url(product, opener)
            with opener(url, {"Accept-Encoding": "identity"}) as response:
                size = int(response.headers.get("Content-Length") or 0)
                if not 0 < size <= FILE_CAP:
                    raise FetchError(f"{product}: size {size} is missing or above {FILE_CAP//MIB} MiB")
                budget.take(size, product)
                taken = size
                etag = (response.headers.get("ETag") or "").strip('"')
                sha, md5, got = hashlib.sha256(), hashlib.md5(usedforsecurity=False), 0
                with staged.open("wb") as stream:
                    for block in iter(lambda: response.read(CHUNK), b""):
                        got += len(block)
                        if got > size:
                            break
                        stream.write(block)
                        sha.update(block)
                        md5.update(block)
            if got != size:
                raise OSError(f"{product}: received {got} of {size} bytes")
            if sha256_archive and sha.hexdigest() != sha256_archive:
                raise FetchError(f"{product}: SHA-256 does not match the MAST digest")
            if md5_archive and not sha256_archive and md5.hexdigest() != md5_archive:
                raise FetchError(f"{product}: MD5 does not match the MAST digest")
            with staged.open("rb") as stream:
                head = stream.read(4)
                stream.seek(-4, 2)
                if head != MARK or stream.read(4) != MARK:
                    raise FetchError(f"{product}: not a Parquet file")
            staged.replace(folder / product)
            return dict(product=product, bytes=size, sha256=sha.hexdigest(), etag=etag, address=address)
        except FetchError:
            staged.unlink(missing_ok=True)
            raise
        except (HTTPError, HTTPException, OSError) as error:
            staged.unlink(missing_ok=True)
            budget.give_back(taken)
            code = getattr(error, "code", None)
            if code in (400, 404) or attempt == ATTEMPTS:
                # The link's signature is a credential, so only the product name is ever printed.
                raise FetchError(f"{product}: {f'HTTP {code}' if code else type(error).__name__}"
                                 f" after {attempt} attempt{'s' * (attempt > 1)}") from None
            sleep(2 ** attempt)


def spread(items, count):
    """Evenly spaced picks that include the first and last item."""
    if count is None or count >= len(items):
        return list(items)
    if count == 1:
        return [items[0]]
    return [items[round(k * (len(items) - 1) / (count - 1))] for k in range(count)]


def intact(path, row):
    return path.is_file() and path.stat().st_size == row["bytes"] and sha256_file(path) == row["sha256"]


def fetch(dataset_path, kind="cat", pick=None, limit=1500 * MIB, out=OUT, opener=open_url, step=lambda text: None,
          sleep=time.sleep):
    dataset = load_dataset(dataset_path)
    folder = out / dataset["name"] / kind
    folder.mkdir(parents=True, exist_ok=True)
    if shutil.disk_usage(folder).free < KEEP_FREE + limit:
        raise FetchError("Not enough free disk space for this download")
    path = folder / "manifest.json"
    manifest = json.loads(path.read_text()) if path.is_file() else dict(
        schema="roman-products-1", dataset=dataset["name"], exposures_sha256=dataset["exposures_sha256"],
        product=kind, files={})
    if manifest["exposures_sha256"] != dataset["exposures_sha256"]:
        raise FetchError(f"{folder} holds files of a different exposure list")
    products = [row["obs_id"] + PRODUCTS[kind] for row in spread(dataset["exposures"], pick)]
    needed = []
    for name in products:
        row = manifest["files"].get(name)
        local = folder / name
        if row is None or not intact(local, row):
            needed.append(name)
            continue
        sha256_archive, md5_archive = archive_digests(name, opener)
        if sha256_archive and row["sha256"] != sha256_archive:
            needed.append(name)
        elif md5_archive and not sha256_archive:
            digest = hashlib.md5(usedforsecurity=False)
            with local.open("rb") as stream:
                for block in iter(lambda: stream.read(MIB), b""):
                    digest.update(block)
            if digest.hexdigest() != md5_archive:
                needed.append(name)
    step(f"{len(products)} products wanted, {len(products)-len(needed)} already here and intact")
    budget, failures, lock, stop = Budget(limit), [], threading.Lock(), threading.Event()

    def one(name):
        if stop.is_set():
            return
        try:
            row = download(name, folder, budget, opener, sleep)
        except FetchError as error:
            with lock:
                failures.append(str(error))
            stop.set()
            return
        with lock:
            manifest["files"][name] = dict(row, fetched_at=datetime.now(timezone.utc).strftime("%Y-%m-%dT%H:%M:%SZ"))
            write_whole(path, json.dumps(manifest, indent=1, sort_keys=True) + "\n")
            done = sum(name in manifest["files"] for name in products)
            if done % 25 == 0 or done == len(products):
                step(f"{done} of {len(products)} products, {(limit-budget.left)/1e6:,.0f} MB this run")

    with ThreadPoolExecutor(WORKERS) as pool:
        list(pool.map(one, needed))
    if failures:
        raise FetchError("; ".join(failures[:3]) + ". Files already fetched are kept; run again to continue")
    return dict(folder=folder, products=len(products), fetched=len(needed), bytes=limit - budget.left)


def parse_args(argv=None):
    parser = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    parser.add_argument("dataset", type=Path)
    parser.add_argument("--product", choices=sorted(PRODUCTS), default="cat")
    parser.add_argument("--pick", type=int, help="Fetch only this many, evenly spread over the list")
    parser.add_argument("--max-total-mb", type=int, default=100, help="Stop before this many MiB in one run")
    args = parser.parse_args(argv)
    if args.pick is not None and args.pick < 1 or args.max_total_mb < 1:
        parser.error("--pick and --max-total-mb must be at least 1")
    return args


def main(argv=None):
    args = parse_args(argv)
    try:
        done = fetch(args.dataset, args.product, args.pick, args.max_total_mb * MIB,
                     step=lambda text: print(text, file=sys.stderr, flush=True))
    except (FetchError, OSError, ValueError) as error:
        print(f"Download stopped: {error}", file=sys.stderr)
        return 1
    print(f"{done['folder']}: {done['products']} products, {done['fetched']} fetched now, {done['bytes']/1e6:,.1f} MB")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
