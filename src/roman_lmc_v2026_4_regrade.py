"""Offline v2026.4 regrade of sealed inputs. Writes new receipts only."""
from __future__ import annotations

import json
import os
import shutil
import sqlite3
from datetime import datetime, timezone
from pathlib import Path

from progress import RECEIPTS_SCHEMA, checkpoint_transaction, file_sha256
from roman_verification import POLICY_REVISION, STAGES, verify

ROOT = Path(__file__).resolve().parents[1]
ALLOWED = {"run.json", "progress.sqlite3", *(key + ".json" for key in STAGES)}
OLD = {
    "WFI09-2986": ("TIER_3_EXPLORATORY", ROOT / "outputs/roman-verification/20261219T092152Z-2986-regrade/input"),
    "WFI09-180283": ("TIER_3_EXPLORATORY", ROOT / "outputs/roman-verification-pair/20261213T230833Z/180283/input"),
    "WFI09-184508": ("TIER_3_EXPLORATORY", ROOT / "outputs/roman-verification-pair/20261213T230833Z/184508/input"),
    "B1-81101": ("TIER_4_REJECTED", ROOT / "outputs/roman-b181101/20261214T134640Z/verified-run/input"),
}


def load(path):
    return json.loads(Path(path).read_text())


def dump(path, obj):
    Path(path).write_text(json.dumps(obj, indent=2, allow_nan=False, sort_keys=True) + "\n")


def reason(receipt):
    decision = receipt["stage_7_decision"]
    statuses = ", ".join(f"{k.split('_', 2)[-1]}={receipt[k]['status']}" for k in STAGES)
    extra = decision.get("classification_status") or ""
    return f"{decision['tier']} ({extra}); {statuses}".replace("stage_", "")


def seal_copy(src, dest, run_id, candidate_id):
    dest.mkdir(parents=True)
    for name in ALLOWED:
        path = src / name
        if path.is_file():
            shutil.copy2(path, dest / name)
    plan = load(dest / "run.json")
    plan["schema_version"] = "2026.4"
    plan["policy_revision"] = POLICY_REVISION
    plan["run_id"] = run_id
    plan["candidate_id"] = candidate_id
    plan.setdefault("requires_morphology", False)
    dump(dest / "run.json", plan)
    files = sorted(p for p in dest.iterdir() if p.is_file() and p.name in ALLOWED)
    (dest / "SHA256SUMS").write_text("".join(f"{file_sha256(p)}  {p.name}\n" for p in files))
    return dest


def compact(text, n=120):
    text = " ".join(str(text or "").split())
    if len(text) <= n:
        return text
    return text[:n].rsplit(" ", 1)[0].rstrip(".,;:")


def one_line(receipt, old_tier):
    decision = receipt["stage_7_decision"]
    new = decision["tier"]
    failed = next((receipt[k].get("reason", "") for k in STAGES if receipt[k]["status"] == "FAIL"), "")
    weak = next((receipt[k].get("reason", "") for k in STAGES[1:5]
                 if receipt[k]["status"] in {"SKIPPED", "UNDERPOWERED", "UNAVAILABLE"}), "")
    warn = next((receipt[k].get("reason", "") for k in STAGES if receipt[k]["status"] == "WARN"), "")
    if new == "TIER_4_REJECTED":
        if "share the" in failed and "trial period" in failed:
            why = "Stage 1 FAIL: shared patch trial period"
        elif "comparison power" in failed or "comparison stars" in failed.lower():
            why = "Stage 1 FAIL: shared comparison-star power"
        else:
            why = "FAIL: " + failed
    elif new == "UNVERIFIED":
        if "UTC" in weak:
            why = "Core UNAVAILABLE: UTC photometry; predecessor history not rebuilt"
        elif "30-minute" in weak:
            why = "Core UNAVAILABLE: archived predecessor checks lack 30-min clean history"
        elif "persistence history is unavailable" in weak:
            why = "Core UNAVAILABLE: full target-pixel persistence history missing"
        else:
            why = "Core stages 1–4 skipped, underpowered, or unavailable"
    elif new == "TIER_2_VERIFIED":
        why = "Stages 0–5 clear single-epoch bars; Stage 6 PASS; class is orthogonal"
    elif new == "TIER_1_CONFIRMED":
        why = "Stages 0–6 all PASS (multi-epoch); class is orthogonal"
    elif new == "TIER_3_EXPLORATORY":
        why = "Unresolved scientific WARN: " + warn if warn else "Unresolved scientific WARN"
    elif new == old_tier:
        why = "Same scientific outcome under v2026.4 bars"
    else:
        why = decision["recommended_next_action"]
    return compact(why)


def main():
    os.environ.setdefault("ROMAN_NETWORK_DISABLED", "1")
    batch = datetime.now(timezone.utc).strftime("%Y%m%dT%H%M%SZ") + "-v20264-regrade"
    out = ROOT / "outputs/roman-verification" / batch
    work = ROOT / "tmp/roman-verification" / batch
    out.mkdir(parents=True, exist_ok=False)
    work.mkdir(parents=True, exist_ok=False)
    targets = dict(OLD)
    sprint = ROOT / "outputs/roman-verification/20261218T092605Z-sprint1"
    summary = load(sprint / "producer_summary.json")
    for row in summary:
        key = row["candidate_id"]
        targets[key] = (row["tier"], sprint / key / "input")
    rows = []
    for key, (old_tier, src) in targets.items():
        run_id = f"{batch}-{key}"
        sealed = seal_copy(src, work / key / "input", run_id, key)
        receipt = verify(sealed, work / key / "verification")
        dest = out / key
        shutil.copytree(work / key / "verification", dest)
        sha = file_sha256(dest / "gate_receipt.json")
        decision = receipt["stage_7_decision"]
        rows.append(dict(
            candidate_id=key, old_tier=old_tier, new_tier=decision["tier"],
            classification=decision.get("classification_status") or "UNCLASSIFIED",
            reason=one_line(receipt, old_tier),
            run_id=run_id, receipt_path=str(dest / "gate_receipt.json"), receipt_sha256=sha,
        ))
        print(f"{key:28} {old_tier:22} -> {decision['tier']:22} {decision.get('classification_status')}")
    dump(out / "comparison.json", rows)
    lines = [
        "# v2026.4 offline regrade", "",
        f"Batch `{batch}`. Archived v2026.2.* receipts were not modified.", "",
        "| Target | Old Tier (v2026.2.3) | New Tier (v2026.4) | Classification Status | 1-Line Reason |",
        "| --- | --- | --- | --- | --- |",
    ]
    for row in rows:
        lines.append(f"| {row['candidate_id']} | {row['old_tier']} | {row['new_tier']} | "
                     f"{row['classification']} | {row['reason']} |")
    (out / "comparison.md").write_text("\n".join(lines) + "\n")
    ledger = ROOT / "tmp/roman-lmc-discovery/progress.sqlite3"
    with checkpoint_transaction(ledger) as db:
        db.executescript(RECEIPTS_SCHEMA)
        db.executemany(
            "INSERT INTO receipts(lead_id, run_id, receipt_path, receipt_sha256) VALUES (?,?,?,?)",
            [(r["candidate_id"], r["run_id"], r["receipt_path"], r["receipt_sha256"]) for r in rows],
        )
    print(out / "comparison.md")
    return rows


if __name__ == "__main__":
    main()
