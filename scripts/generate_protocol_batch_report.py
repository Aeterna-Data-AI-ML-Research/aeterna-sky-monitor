"""Build a human-first protocol batch report from sealed gate receipts.

Reads `leads.json` and each lead's `gate_receipt.json`. Never writes into
receipt directories, SHA256SUMS, or archived science outputs.
"""
from __future__ import annotations

import argparse
import hashlib
import json
from collections import Counter
from pathlib import Path

STAGES = (
    "stage_0_provenance",
    "stage_1_hygiene",
    "stage_2_persistence",
    "stage_3_localization",
    "stage_4_timing_gp",
    "stage_5_multiband_physics",
    "stage_6_catalog_novelty",
)

HEADLINE_BUCKETS = (
    ("Confirmed", ("TIER_1A_CONFIRMED_VARIABLE", "TIER_1B_CLASSIFIED_DISCOVERY", "TIER_1_CONFIRMED")),
    ("Exploratory", ("TIER_3_EXPLORATORY",)),
    ("Rejected", ("TIER_4_REJECTED",)),
    ("Unverified", ("UNVERIFIED",)),
)

DISPOSITION_EN = {
    "PENDING_INDEPENDENT_SIGNAL_REVIEW": (
        "that still needs an independent look at the signal",
        "that still need an independent look at the signal",
    ),
    "PENDING_DATASET_Q_PHOTOMETRY": (
        "that is still waiting for Dataset Q photometry",
        "that are still waiting for Dataset Q photometry",
    ),
    "PERSISTENCE_FOLLOWUP_NEEDED": (
        "that still needs a persistence follow-up",
        "that still need a persistence follow-up",
    ),
}

STATUS_NEXT = {
    "UNVERIFIED": "Freeze this lead's files and run Stages 1–6.",
    "TIER_3_EXPLORATORY": "Keep internally; resolve open warnings before promotion.",
    "TIER_4_REJECTED": "Archive the rejection cause; do not rediscover the same hypothesis.",
    "TIER_1A_CONFIRMED_VARIABLE": "Human review as a confirmed variable (subtype provisional).",
    "TIER_1B_CLASSIFIED_DISCOVERY": "Human review before any public release.",
    "TIER_2_PRIORITY_HOLD": "Verify the preregistration before a new epoch.",
    "TIER_1_CONFIRMED": "Human review before any public release.",
}

GOOD_TIERS = {
    "TIER_1B_CLASSIFIED_DISCOVERY",
    "TIER_1A_CONFIRMED_VARIABLE",
    "TIER_1_CONFIRMED",
    "TIER_2_PRIORITY_HOLD",
    "TIER_3_EXPLORATORY",
}
VERIFIED_TIERS = {
    "TIER_1B_CLASSIFIED_DISCOVERY",
    "TIER_1A_CONFIRMED_VARIABLE",
    "TIER_1_CONFIRMED",
    "TIER_2_PRIORITY_HOLD",
}
RANK = {
    "TIER_1B_CLASSIFIED_DISCOVERY": 0,
    "TIER_1A_CONFIRMED_VARIABLE": 1,
    "TIER_1_CONFIRMED": 2,
    "TIER_2_PRIORITY_HOLD": 3,
    "TIER_3_EXPLORATORY": 4,
}

DEFAULT_STORE_DOCS = Path(
    "/Users/mz/Library/Application Support/Cursor/AgentStores/"
    "cursor_agent_stores/bc-a03b52d0-38b8-4b9f-b265-3c2aa0dafe5b/files/docs"
)


def sha256(path: Path) -> str:
    digest = hashlib.sha256()
    with path.open("rb") as handle:
        for chunk in iter(lambda: handle.read(1 << 20), b""):
            digest.update(chunk)
    return digest.hexdigest()


def load(path: Path):
    return json.loads(path.read_text())


def cell(text) -> str:
    return str(text).replace("|", " / ").replace("\n", " ")


def field_label(rows) -> str:
    patches = {row["lead"].get("patch", "") for row in rows}
    ids = [row["lead"]["candidate_id"] for row in rows]
    if all(item.startswith("wfi09-") or str(row["lead"].get("patch", "")).startswith("wfi09")
           for item, row in zip(ids, rows)):
        return "Roman WFI09 in the Large Magellanic Cloud (LMC)"
    if patches == {""}:
        return "the current discovery field"
    return ", ".join(sorted(p for p in patches if p)) or "the current discovery field"


def patch_counts(rows) -> str:
    def nice(name: str) -> str:
        if name.startswith("wfi09-"):
            return name[6:]
        return name

    counts = Counter(nice(row["lead"].get("patch") or "unspecified") for row in rows)
    parts = [f"{n} {name}" for name, n in counts.items()]
    if len(parts) == 1:
        return parts[0]
    if len(parts) == 2:
        return f"{parts[0]} and {parts[1]}"
    return ", ".join(parts[:-1]) + f", and {parts[-1]}"


def headline_counts(rows) -> tuple[dict[str, int], str]:
    tiers = Counter(row["decision"]["tier"] for row in rows)
    mapped = {}
    used = set()
    bits = []
    for label, names in HEADLINE_BUCKETS:
        n = sum(tiers[name] for name in names)
        mapped[label] = n
        used.update(names)
        bits.append(f"**{label} {n}**")
    leftover = {name: n for name, n in tiers.items() if name not in used}
    extra = ""
    if leftover:
        extra = " · " + " · ".join(f"**{name} {n}**" for name, n in leftover.items())
    return mapped, " / ".join(bits) + extra


def english_list(items: list[str]) -> str:
    if not items:
        return ""
    if len(items) == 1:
        return items[0]
    if len(items) == 2:
        return f"{items[0]} and {items[1]}"
    return ", ".join(items[:-1]) + f", and {items[-1]}"


def disposition_sentence(rows) -> str:
    counts = Counter(row["lead"].get("disposition") for row in rows)
    parts = []
    for code, n in counts.items():
        pair = DISPOSITION_EN.get(code)
        if pair is None:
            phrase = (code or "unspecified").replace("_", " ").lower()
        else:
            phrase = pair[0] if n == 1 else pair[1]
        noun = "lead" if n == 1 else "leads"
        parts.append(f"{n} {noun} {phrase}")
    return "The discovery screen still flags " + english_list(parts) + "."


def stop_sentence(rows) -> str:
    skipped = sum(
        1 for row in rows
        if any(row["receipt"][k]["status"] == "SKIPPED" for k in STAGES[1:])
    )
    failed = [row for row in rows if row["decision"]["tier"] == "TIER_4_REJECTED"]
    bits = []
    if skipped == len(rows) and all(row["receipt"]["stage_0_provenance"]["status"] != "PASS" for row in rows):
        bits.append(
            "Verification stopped at the first gate (file provenance): none of these leads "
            "had a candidate-specific freeze of their files or a complete product history, "
            "so later stages (hygiene through catalog novelty) were never run."
        )
    elif skipped:
        bits.append(
            f"{skipped} of {len(rows)} leads did not finish every protocol stage."
        )
    if failed:
        noun = "lead" if len(failed) == 1 else "leads"
        bits.append(f"{len(failed)} {noun} hit a hard rejection.")
    bits.append(disposition_sentence(rows))
    return " ".join(bits)


def archived_ready(lead: dict) -> str:
    parts = []
    if lead.get("confirmation_curve"):
        parts.append("Independent curve on disk")
    else:
        parts.append("No independent curve")
    if lead.get("q_followup"):
        parts.append("Dataset Q photometry still needed")
    return "; ".join(parts)


def visit_summary(rows) -> str:
    groups = {}
    for row in rows:
        disc = len(row["lead"].get("discovery_visit_ids") or [])
        hold = len(row["lead"].get("holdout_visit_ids") or [])
        groups.setdefault((disc, hold), 0)
        groups[(disc, hold)] += 1
    parts = [f"{n} with {disc}/{hold} discovery/holdout visits" for (disc, hold), n in groups.items()]
    return english_list(parts)


def archived_summary(rows, batch: Path) -> str:
    n = len(rows)
    curves = sum(1 for row in rows if row["lead"].get("confirmation_curve"))
    q_needed = sum(1 for row in rows if row["lead"].get("q_followup"))
    bits = [
        f"Discovery and holdout visit lists are already on disk for all {n} leads "
        f"({visit_summary(rows)}).",
        f"{curves} of {n} already have an independent confirmation curve archived.",
    ]
    if q_needed:
        noun = "lead still needs" if q_needed == 1 else "leads still need"
        bits.append(
            f"{q_needed} {noun} Dataset Q photometry before that confirmation curve exists."
        )
    bits.append(
        "Sealed Stage 0 input packages and protocol receipts are on disk; "
        "earlier protocol receipts were not rewritten."
    )
    return " ".join(bits)


def recommended_next(rows, mapped: dict[str, int]) -> str:
    n = len(rows)
    if mapped.get("Unverified") == n:
        ready = sum(1 for row in rows if row["lead"].get("confirmation_curve"))
        extra = ""
        if 0 < ready < n:
            extra = f" Start with the {ready} that already have an independent confirmation curve."
        return (
            "Freeze each lead's files and finish Stages 1–6 (hygiene through catalog novelty) "
            "before assigning a verification tier." + extra
        )
    if mapped.get("Rejected") == n:
        return "Archive each rejection cause and do not rediscover the same hypothesis without new evidence."
    if mapped.get("Confirmed"):
        return "Send confirmed leads to human review before any public release; keep the rest internal."
    return "Resolve open gates on a per-lead basis before promotion."


def next_step(row) -> str:
    tier = row["decision"]["tier"]
    return STATUS_NEXT.get(tier) or row["decision"].get("recommended_next_action", "")


def coordinates(lead: dict) -> str:
    return f"{lead['ra_deg']:.4f}, {lead['dec_deg']:.4f}"


def period_finding(row) -> str:
    rec = row["receipt"]
    fits = rec.get("stage_2_persistence", {}).get("per_detector_fits") or []
    if fits:
        p = fits[0]["period_hr"]
        amp = fits[0]["semiamplitude_pct"]
        return (
            f"{p['value']:.3f} h trial, {amp['value']:.2f}% semi-amplitude "
            f"(Stage 2 {rec['stage_2_persistence']['status']})"
        )
    period = row["lead"].get("period_hours")
    if period:
        return f"Discovery trial period {period:.3f} h (Stage 2 {rec['stage_2_persistence']['status']})"
    return f"No period reported (Stage 2 {rec['stage_2_persistence']['status']})"


def pixel_finding(row) -> str:
    reason = row["receipt"]["stage_3_localization"].get("reason") or ""
    status = row["receipt"]["stage_3_localization"]["status"]
    for part in reason.split(". "):
        if "centroid shift" in part.lower() or "pixel offset" in part.lower():
            return f"{part.rstrip('.')} (Stage 3 {status})"
    if reason:
        return f"{reason.split('.')[0]} (Stage 3 {status})"
    return f"Stage 3 {status}"


def catalog_finding(row) -> str:
    s6 = row["receipt"]["stage_6_catalog_novelty"]
    known = s6.get("known_variable_matches_within_association_cone")
    nearest = s6.get("nearest_catalog_source_arcsec")
    if s6["status"] == "SKIPPED":
        return "Catalog novelty was not run."
    bits = [f"Stage 6 {s6['status']}"]
    if known is not None:
        bits.append(f"{known} known variable(s) inside 2″")
    if nearest is not None:
        bits.append(f"nearest source {nearest:.2f}″")
    return "; ".join(bits)


def tier1_gap(row) -> str:
    rec = row["receipt"]
    tier = row["decision"]["tier"]
    if tier in VERIFIED_TIERS:
        return "Human review before any public release."
    missing = []
    if rec["stage_0_provenance"]["status"] != "PASS":
        missing.append("a candidate-specific file freeze (Stage 0 PASS)")
    for key, label in (
        ("stage_1_hygiene", "BJD_TDB hygiene"),
        ("stage_2_persistence", "holdout persistence"),
        ("stage_3_localization", "native phased DIA"),
        ("stage_4_timing_gp", "a correlated-noise GP"),
        ("stage_6_catalog_novelty", "a complete catalog novelty audit"),
    ):
        if rec[key]["status"] != "PASS":
            missing.append(label)
    if rec["stage_5_multiband_physics"]["status"] == "FAIL":
        missing.append("multiband physics")
    if not missing:
        return "Resolve remaining open warnings."
    return "Still needs " + missing[0] + " for Tier 1."


def rank_key(row):
    rec = row["receipt"]
    tier = row["decision"]["tier"]
    persist = 0 if rec["stage_2_persistence"]["status"] == "PASS" else 1
    nearest = rec["stage_6_catalog_novelty"].get("nearest_catalog_source_arcsec")
    nearest = 99.0 if nearest is None else nearest
    return (RANK.get(tier, 9), persist, nearest, row["lead"]["candidate_id"])


def reject_why(rows) -> str:
    rejected = [r for r in rows if r["decision"]["tier"] == "TIER_4_REJECTED"]
    if not rejected:
        return "none"
    parts = []
    for row in rejected:
        rec = row["receipt"]
        cause = next(
            (f"{k} {rec[k]['status']}: {rec[k].get('reason', '')}" for k in STAGES
             if rec[k]["status"] == "FAIL"),
            "hard FAIL",
        )
        parts.append(f"{row['lead']['candidate_id']} ({cause})")
    return english_list(parts)


def load_rows(root: Path, batch: Path):
    catalog = load(batch / "leads.json")
    rows = []
    for lead in catalog["leads"]:
        run = root / "tmp/roman-verification" / lead["run_id"]
        receipt_path = run / "gate_receipt.json"
        sums = run / "SHA256SUMS"
        if not receipt_path.is_file() or not sums.is_file():
            raise FileNotFoundError(lead["run_id"])
        listed = {}
        for line in sums.read_text().splitlines():
            digest_hex, name = line.split("  ", 1)
            listed[name] = digest_hex
            if sha256(run / name) != digest_hex:
                raise ValueError(f"checksum mismatch {lead['run_id']} {name}")
        receipt = load(receipt_path)
        if receipt["candidate_id"] != lead["candidate_id"]:
            raise ValueError(lead["candidate_id"])
        rows.append(dict(
            lead=lead,
            receipt=receipt,
            decision=receipt["stage_7_decision"],
            run=run,
            listed=listed,
        ))
    return catalog, rows


def render(root: Path, batch: Path, catalog: dict, rows: list) -> str:
    n = len(rows)
    mapped, _headline = headline_counts(rows)
    policy = rows[0]["receipt"].get("policy_revision", "unknown")
    digest = rows[0]["receipt"]["stage_0_provenance"].get("docker_image_digest", "")
    field = field_label(rows)
    verified = [r for r in rows if r["decision"]["tier"] in VERIFIED_TIERS]
    good3 = [r for r in rows if r["decision"]["tier"] == "TIER_3_EXPLORATORY"]
    rejected = [r for r in rows if r["decision"]["tier"] == "TIER_4_REJECTED"]
    unverified = [r for r in rows if r["decision"]["tier"] == "UNVERIFIED"]
    survivors = sorted(
        [r for r in rows if r["decision"]["tier"] in GOOD_TIERS],
        key=rank_key,
    )

    lines = [
        f"# {n} open leads on {field} — protocol check",
        "",
        "## Executive Summary",
        "",
        f"- **Tested:** {n} open variable-star leads on {field} ({patch_counts(rows)}), "
        "using archived light curves, cutouts, and local catalogs. No new downloads.",
        f"- **Verified (Tier 1–2):** {len(verified)}.",
        f"- **Good exploratory leads that survived (Tier 3):** {len(good3)}.",
        f"- **Rejected (Tier 4):** {len(rejected)}"
        + (f" — {reject_why(rows)}." if rejected else ".")
        + (f" **Unverified (stages skipped):** {len(unverified)}." if unverified else ""),
        "",
        "## Verified & Good Leads Only (Tier 1–3)",
        "",
    ]
    if not survivors:
        lines.append(
            "No lead reached Tier 1–3. Rejected and unverified cases are in the appendix."
        )
        lines.append("")
    else:
        lines.extend([
            "Ranked strongest first. Stage 0 is still only a retrospective warning, "
            "so none of these can be Tier 1 until a candidate-specific freeze exists.",
            "",
            "| Rank | Lead | Status | Period / signal | Pixel offset | Catalog | Needed for Tier 1 |",
            "|---:|---|---|---|---|---|---|",
        ])
        for i, row in enumerate(survivors, 1):
            status = row["decision"]["tier"]
            link = f"[{status}]({row['run'] / 'gate_receipt.json'})"
            lines.append(
                f"| {i} | {cell(row['lead']['candidate_id'])} | {link} | "
                f"{cell(period_finding(row))} | {cell(pixel_finding(row))} | "
                f"{cell(catalog_finding(row))} | {cell(tier1_gap(row))} |"
            )
        lines.append("")

    lines.extend([
        "<details>",
        "<summary>Technical &amp; Audit Appendix</summary>",
        "",
        "### How this was run",
        "",
        "Science producer: `src/roman_lmc_open_leads_verify.py` on archived discovery "
        "light curves, native cutouts, and local catalog receipts. A Stage 0 `WARN` "
        "(no prior freeze) no longer skips Stages 1–6. Missing BJD_TDB, phased DIA, "
        "GP, or forced color is `UNAVAILABLE`, not `SKIPPED`. Finalizer: "
        "`bash scripts/run_roman_verification.sh INPUT_DIRECTORY NEW_RUN_ID` "
        f"with image `roman-verification:2026.2` (`{digest}`). "
        f"Policy revision on these receipts: `{policy}`.",
        "",
        f"Discovery screen SHA-256: `{catalog.get('vetting_sha256', '')}` "
        f"(`{catalog.get('vetting_path', '')}`).",
        "",
        f"Sealed inputs: `{batch / 'inputs'}`.",
        "",
        f"Receipts: `{root / 'tmp/roman-verification'}/<run-id>/`.",
        "",
        "### Rejected (Tier 4)",
        "",
    ])
    if not rejected:
        lines.append("None.")
        lines.append("")
    else:
        lines.extend([
            "| Lead | Status | Cause |",
            "|---|---|---|",
        ])
        for row in rejected:
            rec = row["receipt"]
            cause = next(
                (f"{k}: {rec[k].get('reason', '')}" for k in STAGES if rec[k]["status"] == "FAIL"),
                "",
            )
            lines.append(f"| {row['lead']['candidate_id']} | TIER_4_REJECTED | {cell(cause)} |")
        lines.append("")
    lines.extend(["### Unverified (missing stages)", ""])
    if not unverified:
        lines.append("None.")
        lines.append("")
    else:
        lines.extend([
            "| Lead | Status | Next step |",
            "|---|---|---|",
        ])
        for row in unverified:
            lines.append(
                f"| {row['lead']['candidate_id']} | UNVERIFIED | "
                f"{cell(next_step(row))} |"
            )
        lines.append("")
    lines.extend([
        "### Gate statuses",
        "",
        "| Lead | 0 | 1 | 2 | 3 | 4 | 5 | 6 |",
        "|---|---|---|---|---|---|---|---|",
    ])
    for row in rows:
        rec = row["receipt"]
        statuses = " | ".join(rec[k]["status"] for k in STAGES)
        lines.append(f"| {row['lead']['candidate_id']} | {statuses} |")

    lines.extend([
        "",
        "### Receipt files",
        "",
        "| Lead | Run ID | gate_receipt SHA-256 | summary |",
        "|---|---|---|---|",
    ])
    for row in rows:
        lead = row["lead"]
        rec_hash = row["listed"]["gate_receipt.json"]
        summary = row["run"] / "summary.md"
        lines.append(
            f"| {lead['candidate_id']} | `{lead['run_id']}` | `{rec_hash}` | [{summary.name}]({summary}) |"
        )

    lines.extend([
        "",
        "### Integrity",
        "",
        "Each run directory was checked with its own `SHA256SUMS` before this report was written. "
        "Re-check with `shasum -a 256 --check SHA256SUMS` in that directory. "
        "This report does not modify receipts, hashes, or archived science outputs.",
        "",
        "</details>",
        "",
    ])
    return "\n".join(lines)


def write_report(text: str, paths: list[Path]):
    for path in paths:
        path.parent.mkdir(parents=True, exist_ok=True)
        path.write_text(text)
        print(path, sha256(path))


def main(argv=None):
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument(
        "batch",
        type=Path,
        help="Batch directory containing leads.json (and usually inputs/)",
    )
    parser.add_argument(
        "--root",
        type=Path,
        default=Path("/Volumes/pics/kaggle/roman"),
        help="Repository root (receipts live under tmp/roman-verification/)",
    )
    parser.add_argument(
        "--extra",
        action="append",
        default=[],
        type=Path,
        help="Additional markdown output path (repeatable)",
    )
    parser.add_argument(
        "--store-docs",
        type=Path,
        default=DEFAULT_STORE_DOCS,
        help="User-facing docs directory for protocol-14-leads.md",
    )
    args = parser.parse_args(argv)
    root = args.root.resolve()
    batch = args.batch if args.batch.is_absolute() else root / args.batch
    catalog, rows = load_rows(root, batch)
    text = render(root, batch, catalog, rows)
    outputs = [
        batch / "protocol-14-leads.md",
        root / "tmp/roman-lmc-discovery/protocol-14-leads.md",
        args.store_docs / "protocol-14-leads.md",
        *args.extra,
    ]
    write_report(text, outputs)


if __name__ == "__main__":
    main()
