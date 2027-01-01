"""Build a tiny human screening report. Never writes into receipts or SHA256SUMS."""
from __future__ import annotations

import argparse
import hashlib
import json
import sys
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]


def sha256(path: Path) -> str:
    digest = hashlib.sha256()
    with path.open("rb") as handle:
        for chunk in iter(lambda: handle.read(1 << 20), b""):
            digest.update(chunk)
    return digest.hexdigest()


def load_screening(batch: Path, root: Path) -> dict:
    for path in (
        batch / "screening.json",
        root / "tmp/roman-lmc-discovery/screening.json",
    ):
        if path.is_file():
            return json.loads(path.read_text())
    raise FileNotFoundError(f"No screening.json next to {batch}")


def render_screening(doc: dict) -> str:
    sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "src"))
    from roman_lmc_open_leads_verify import render_screening as render
    return render(doc)


def write_report(text: str, paths: list[Path]):
    for path in paths:
        path.parent.mkdir(parents=True, exist_ok=True)
        path.write_text(text)
        print(path, sha256(path))


def main(argv=None):
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("batch", type=Path, help="Batch directory containing screening.json")
    parser.add_argument("--root", type=Path, default=ROOT)
    parser.add_argument("--extra", action="append", default=[], type=Path)
    parser.add_argument("--store-docs", type=Path, help="Optional extra directory for a copy of the report")
    parser.add_argument("--print", dest="show", action="store_true", help="Print the report")
    args = parser.parse_args(argv)
    root = args.root.resolve()
    batch = args.batch if args.batch.is_absolute() else root / args.batch
    doc = load_screening(batch, root)
    text = render_screening(doc)
    outputs = [
        batch / "protocol-14-leads.md",
        root / "tmp/roman-lmc-discovery/protocol-14-leads.md",
        *args.extra,
    ]
    if args.store_docs is not None:
        outputs.append(args.store_docs / "protocol-14-leads.md")
    write_report(text, outputs)
    print(text, end="" if text.endswith("\n") else "\n")


if __name__ == "__main__":
    main()
