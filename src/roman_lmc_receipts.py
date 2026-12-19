"""Register completed local LMC verification batches. Uses only the standard library."""
import json
import re
import sqlite3
import sys
from contextlib import closing
from pathlib import Path

from progress import (PARK_SCHEMA, RECEIPTS_SCHEMA, checkpoint_transaction, file_sha256,
                      load_json, parse_sha256sums, require_checkpointed_sqlite, sealed_files)

NAME = re.compile(r"[A-Za-z0-9][A-Za-z0-9_-]*")


def require(ok, message):
    if not ok:
        raise ValueError(message)


def check_db(db):
    require(db.execute("PRAGMA integrity_check").fetchall() == [("ok",)]
            and not db.execute("PRAGMA foreign_key_check").fetchall(), "SQLite integrity failure")


def readonly(path):
    require_checkpointed_sqlite(path)
    return closing(sqlite3.connect(path.resolve().as_uri() + "?mode=ro&immutable=1", uri=True))


def identify(catalog, batch):
    """Replace any inherited IDs before producing evidence, including on a replay."""
    require(NAME.fullmatch(batch), "Invalid batch ID")
    seen = set()
    leads = []
    for row in catalog["leads"]:
        key = row["candidate_id"]
        require(NAME.fullmatch(key) and key == f"{row['patch']}-{row['source']}" and key not in seen,
                f"Invalid or duplicate candidate {key}")
        seen.add(key)
        ids = row["discovery_visit_ids"] + row["holdout_visit_ids"]
        require(row["discovery_visit_ids"] and all(isinstance(v, str) and v for v in ids)
                and len(ids) == len(set(ids)), f"Invalid or overlapping visit IDs for {key}")
        leads.append(dict(row, run_id=f"{batch}-{key}"))
        leads[-1].pop("input_sha256", None)
    require(leads, "Empty batch")
    return dict(catalog, batch_id=batch, leads=leads)


def validate_final(folder, lead, schema_sha):
    """Check the exported bytes against both seals and the verifier's own validation event."""
    source = folder / "input"
    out = folder / "verification"
    for directory in (source, out):
        sealed_files(directory, parse_sha256sums((directory / "SHA256SUMS").read_text(), single_name=True))
        with readonly(directory / "progress.sqlite3") as db:
            check_db(db)
    plan = load_json(source / "run.json")
    path = out / "gate_receipt.json"
    data = load_json(path)
    sha = file_sha256(path)
    key, run_id = lead["candidate_id"], lead["run_id"]
    for obj in (plan, data):
        require((obj["candidate_id"], obj["run_id"]) == (key, run_id), f"Identity mismatch for {key}")
    require(data["icrs_coords"] == plan["icrs_coords"] == {k: lead[k] for k in ("ra_deg", "dec_deg", "epoch_year")}
            and plan["input_sha256"] == lead["input_sha256"]
            and data["policy_revision"] == plan["policy_revision"],
            f"Plan mismatch for {key}")
    with readonly(out / "progress.sqlite3") as db:
        events = db.execute(
            "SELECT e.details FROM events e JOIN runs r ON r.id=e.run_id "
            "WHERE r.status='succeeded' AND e.stage='receipt_validated' AND e.status='succeeded'"
        ).fetchall()
    require(len(events) == 1, f"Missing or ambiguous validation event for {key}")
    event = json.loads(events[0][0])
    expected = dict(sha256=sha, candidate_id=key, verification_run_id=run_id,
                    schema_sha256=schema_sha, plan_sha256=file_sha256(source / "run.json"),
                    source_manifest_sha256=file_sha256(source / "SHA256SUMS"))
    require(all(event.get(k) == v for k, v in expected.items()), f"Invalid validation event for {key}")
    return sha, data["stage_7_decision"]["tier"]


def register(root, ledger, schema):
    """Only a complete, independently checked export can update the dashboard ledger."""
    root = root.resolve()
    hashes = parse_sha256sums((root / "SHA256SUMS").read_text())
    # macOS adds AppleDouble metadata for each file on the external volume.
    names = {str(p.relative_to(root)) for p in root.rglob("*")
             if not p.name.startswith("._") and p.is_file() and p != root / "SHA256SUMS"}
    require(names == set(hashes), "Incomplete batch seal")
    sealed_files(root, hashes, single_name=False)
    catalog = load_json(root / "leads.json")
    require(catalog["roster_sha256"] == hashes["roster.json"], "Roster hash mismatch")
    original = identify(load_json(root / "roster.json"), root.name)
    require(original["leads"] == [{k: v for k, v in row.items() if k != "input_sha256"}
                                  for row in catalog["leads"]], "Roster differs from replay")
    require(catalog["batch_id"] == root.name, "Batch/run ID mismatch")
    rows = load_json(root / "producer_summary.json")
    require(len(rows) == len(catalog["leads"]), "Incomplete results")
    expected = []
    for lead, row in zip(catalog["leads"], rows, strict=True):
        key, run_id = lead["candidate_id"], lead["run_id"]
        sha, tier = validate_final(root / key, lead, file_sha256(schema))
        path = str(root / key / "verification/gate_receipt.json")
        require((row["candidate_id"], row["run_id"], row["receipt_sha256"], row["receipt_path"], row["tier"])
                == (key, run_id, sha, path, tier), f"Producer mismatch for {key}")
        expected.append((key, run_id, path, sha))
    with readonly(root / "progress.sqlite3") as src:
        check_db(src)
        require(sorted(src.execute("SELECT lead_id,run_id,receipt_path,receipt_sha256 FROM receipts"))
                == sorted(expected), "Receipt index mismatch")
        parked = src.execute("SELECT lead_id,ra_deg,dec_deg,visits_available,visits_needed,updated_utc "
                             "FROM possible_leads_needs_data").fetchall()
    require({p[0] for p in parked} == {r["candidate_id"] for r in rows if r["bucket"] == "parked"},
            "Parked candidate mismatch")
    with checkpoint_transaction(ledger) as db:
        db.execute("BEGIN IMMEDIATE")
        db.execute(PARK_SCHEMA)
        db.execute(RECEIPTS_SCHEMA)
        # Preserve the historical input pointers separately. Never replace an earlier final decision.
        db.execute("CREATE TABLE IF NOT EXISTS legacy_receipt_manifests AS SELECT * FROM receipts WHERE 0")
        for key, run_id, path, sha in expected:
            where = " WHERE lead_id=? AND receipt_path LIKE '%/input/SHA256SUMS'"
            db.execute("INSERT INTO legacy_receipt_manifests SELECT * FROM receipts" + where, (key,))
            db.execute("DELETE FROM receipts" + where, (key,))
            db.execute("DELETE FROM possible_leads_needs_data WHERE lead_id=?", (key,))
        db.executemany("INSERT INTO receipts(lead_id,run_id,receipt_path,receipt_sha256) VALUES (?,?,?,?)", expected)
        db.executemany("INSERT INTO possible_leads_needs_data VALUES (?,?,?,?,?,?)", parked)
        check_db(db)
        for key, run_id, path, sha in expected:
            require(db.execute("SELECT receipt_path,receipt_sha256 FROM receipts WHERE lead_id=? AND run_id=?",
                               (key, run_id)).fetchone() == (path, sha), f"Ledger mismatch for {key}")
    print(f"Verified and registered {len(expected)} final receipts for {root.name}")


if __name__ == "__main__":
    register(*map(Path, sys.argv[1:]))
