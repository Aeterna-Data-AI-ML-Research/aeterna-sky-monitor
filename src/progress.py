"""Store a durable history of pilot runs and their checkpoints in SQLite."""

import hashlib
import json
import os
import re
import sqlite3
import time
from contextlib import closing, contextmanager
from pathlib import Path


SCHEMA = """
CREATE TABLE IF NOT EXISTS runs (
    id INTEGER PRIMARY KEY,
    job TEXT NOT NULL,
    status TEXT NOT NULL CHECK (status IN ('running', 'succeeded', 'failed')),
    started_at TEXT NOT NULL DEFAULT (strftime('%Y-%m-%dT%H:%M:%fZ', 'now')),
    finished_at TEXT
);
CREATE TABLE IF NOT EXISTS events (
    id INTEGER PRIMARY KEY,
    run_id INTEGER NOT NULL REFERENCES runs(id),
    stage TEXT NOT NULL,
    status TEXT NOT NULL CHECK (status IN ('started', 'succeeded', 'failed')),
    recorded_at TEXT NOT NULL DEFAULT (strftime('%Y-%m-%dT%H:%M:%fZ', 'now')),
    details TEXT NOT NULL
);
CREATE INDEX IF NOT EXISTS events_by_run ON events (run_id, id);
"""

PARK_SCHEMA = """
CREATE TABLE IF NOT EXISTS possible_leads_needs_data (
    lead_id TEXT PRIMARY KEY,
    ra_deg REAL NOT NULL,
    dec_deg REAL NOT NULL,
    visits_available INTEGER NOT NULL,
    visits_needed INTEGER NOT NULL,
    updated_utc TEXT NOT NULL
);
"""

RECEIPTS_SCHEMA = """
CREATE TABLE IF NOT EXISTS receipts (
    lead_id TEXT NOT NULL,
    run_id TEXT NOT NULL,
    receipt_path TEXT NOT NULL,
    receipt_sha256 TEXT NOT NULL,
    PRIMARY KEY (lead_id, run_id)
);
"""

SHA256_HEX = re.compile(r'^[a-f0-9]{64}$')
MD5_HEX = re.compile(r'^[a-f0-9]{32}$')
SQLITE_SIDECARS = ('-wal', '-shm', '-journal')
MAX_ASDF_BYTES = 300_000_000


def unique_pairs(pairs, message='Duplicate JSON key or manifest entry'):
    pairs = list(pairs)
    obj = dict(pairs)
    if len(obj) != len(pairs):
        raise ValueError(message)
    return obj


def load_json(path):
    obj = json.loads(Path(path).read_text(), object_pairs_hook=unique_pairs)
    json.dumps(obj, allow_nan=False)
    return obj


def file_sha256(path):
    with Path(path).open('rb') as stream:
        return hashlib.file_digest(stream, 'sha256').hexdigest()


def parse_sha256sums(text, *, single_name=False):
    rows = []
    for line in text.splitlines():
        if not line:
            continue
        if '  ' not in line:
            raise ValueError('SHA256SUMS lines must be "digest  filename"')
        checksum, name = line.split('  ', 1)
        if not SHA256_HEX.fullmatch(checksum) or not name or name.startswith('*'):
            raise ValueError(f'Invalid SHA256SUMS entry for {name!r}')
        path = Path(name)
        if path.is_absolute() or '..' in path.parts or name.startswith('/') or '\\' in name:
            raise ValueError(f'SHA256SUMS path is not a relative artifact name: {name}')
        if single_name and path.name != name:
            raise ValueError(f'SHA256SUMS path is not a single relative filename: {name}')
        rows.append((name, checksum))
    return unique_pairs(rows, 'Duplicate SHA256SUMS entry')


def sealed_path(root, name):
    root = Path(root).resolve()
    path = (root / name)
    if path.is_symlink() or not path.is_file():
        raise ValueError(f'Missing or changed evidence {name}')
    resolved = path.resolve()
    if not resolved.is_relative_to(root):
        raise ValueError(f'SHA256SUMS path escaped the sealed directory: {name}')
    return resolved


def is_sqlite_sidecar(name):
    return any(name.endswith(suffix) for suffix in SQLITE_SIDECARS)


def sealed_files(root, hashes, *, single_name=True):
    root = Path(root)
    names = {p.name for p in root.iterdir()
             if p.name != 'SHA256SUMS' and not p.name.startswith('.') and not is_sqlite_sidecar(p.name)}
    if single_name and names != set(hashes):
        raise ValueError('SHA256SUMS must list every delivered artifact except itself')
    checked = {}
    for name, checksum in hashes.items():
        path = sealed_path(root, name)
        if file_sha256(path) != checksum:
            raise ValueError(f'Missing or changed evidence {name}')
        checked[name] = path
    return checked


def sqlite_sidecars(path):
    path = Path(path)
    return [path.with_name(path.name + suffix) for suffix in SQLITE_SIDECARS
            if path.with_name(path.name + suffix).exists()]


def require_checkpointed_sqlite(path):
    leftover = sqlite_sidecars(path)
    if leftover:
        raise ValueError('Use a checkpointed SQLite snapshot')


def write_sha256sums(root):
    """Seal every regular file under root. SQLite sidecars and SHA256SUMS itself are not artifacts."""
    root = Path(root)
    artifacts = []
    sqlite_files = []
    sidecars = []
    for path in sorted(root.rglob('*')):
        if not path.is_file() or path.name == 'SHA256SUMS':
            continue
        if is_sqlite_sidecar(path.name):
            sidecars.append(path)
            continue
        if path.suffix in {'.sqlite3', '.sqlite'}:
            sqlite_files.append(path)
        artifacts.append(path)
    if sidecars:
        raise ValueError(f'SQLite sidecar is not a sealed artifact: {sidecars[0].name}')
    for path in sqlite_files:
        require_checkpointed_sqlite(path)
    text = ''.join(f'{file_sha256(path)}  {path.relative_to(root)}\n' for path in artifacts)
    (root / 'SHA256SUMS').write_text(text)
    return text


def network_disabled():
    value = os.environ.get('ROMAN_NETWORK_DISABLED')
    if value is None:
        return False
    return value.strip().lower() in {'1', 'true', 'yes'}


def archive_receipt(payload):
    if not isinstance(payload, dict) or 'url' not in payload:
        raise ValueError('Archive download info did not include a URL')
    checksums = payload.get('checksums') if isinstance(payload.get('checksums'), dict) else {}
    sha256 = payload.get('sha256') or checksums.get('sha256') or payload.get('SHA256')
    md5 = payload.get('md5') or checksums.get('md5') or payload.get('MD5')
    etag = payload.get('etag') or payload.get('ETag')
    if sha256:
        sha256 = str(sha256).strip().lower().strip('"')
        if not SHA256_HEX.fullmatch(sha256):
            raise ValueError('Archive SHA-256 is not a 64-hex digest')
    if md5:
        md5 = str(md5).strip().lower().strip('"')
        if not MD5_HEX.fullmatch(md5):
            raise ValueError('Archive MD5 is not a 32-hex digest')
    if etag is not None:
        etag = str(etag).strip().strip('"') or None
    return dict(url=payload['url'], sha256=sha256 or None, md5=md5 or None, etag=etag)


def _md5(body=None, path=None):
    digest = hashlib.md5()
    if body is not None:
        digest.update(body)
        return digest.hexdigest()
    with Path(path).open('rb') as stream:
        for block in iter(lambda: stream.read(1 << 20), b''):
            digest.update(block)
    return digest.hexdigest()


def verify_archive_digest(digest_sha256, receipt, *, body=None, path=None):
    """Compare a local SHA-256 to the archive digest. An ETag is never a digest."""
    if not receipt or not (receipt.get('sha256') or receipt.get('md5')):
        raise ValueError('Archive supplied no SHA-256 or MD5 digest')
    expected = receipt.get('sha256')
    if expected:
        if digest_sha256 != expected:
            raise ValueError('Local SHA-256 does not match the archive-supplied digest')
        return
    if body is None and path is None:
        raise ValueError('Archive MD5 cannot be checked without the file bytes')
    if _md5(body, path) != receipt['md5']:
        raise ValueError('Local MD5 does not match the archive-supplied digest')


@contextmanager
def checkpoint_transaction(path):
    # Reopen for each checkpoint so a Docker bind mount can refresh file handles
    # between long-running measurements on an external disk.
    for attempt in range(4):
        try:
            connection = sqlite3.connect(path, timeout=30)
            break
        except sqlite3.OperationalError as exc:
            if attempt == 3 or exc.sqlite_errorcode != sqlite3.SQLITE_CANTOPEN or not path.exists():
                raise
            # A newly written SQLite file can be briefly unavailable through the Docker bind mount.
            time.sleep(0.25 * 2**attempt)
    with closing(connection) as database:
        database.execute('PRAGMA foreign_keys = ON')
        mode = database.execute('PRAGMA journal_mode = DELETE').fetchone()
        if mode is None or str(mode[0]).lower() != 'delete':
            raise sqlite3.OperationalError(f'Could not set DELETE journal mode: {mode}')
        with database:
            yield database


@contextmanager
def progress_run(path, job):
    """Yield a checkpoint writer; a failed checkpoint makes the run fail."""
    if path is None:
        yield lambda *args, **details: None
        return

    path.parent.mkdir(parents=True, exist_ok=True)
    with checkpoint_transaction(path) as database:
        database.executescript(SCHEMA)
        run_id = database.execute('INSERT INTO runs (job, status) VALUES (?, ?)',
                                  (job, 'running')).lastrowid
    failed = False

    def record(stage, status, **details):
        nonlocal failed
        failed |= status == 'failed'
        with checkpoint_transaction(path) as database:
            database.execute('INSERT INTO events (run_id, stage, status, details) '
                             'VALUES (?, ?, ?, ?)',
                             (run_id, stage, status, json.dumps(details, allow_nan=False)))

    def finish():
        with checkpoint_transaction(path) as database:
            database.execute("UPDATE runs SET status = ?, "
                             "finished_at = strftime('%Y-%m-%dT%H:%M:%fZ', 'now') WHERE id = ?",
                             ('failed' if failed else 'succeeded', run_id))

    try:
        yield record
    except BaseException as exc:
        try:
            record('exception', 'failed', error_type=type(exc).__name__)
            finish()
        except sqlite3.Error as logging_error:
            exc.add_note(f'SQLite could not record the failure: {logging_error}')
        raise
    else:
        finish()
