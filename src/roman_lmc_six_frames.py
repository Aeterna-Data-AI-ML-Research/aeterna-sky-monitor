"""Extract six fixed 31-pixel WFI09 scenes sequentially from the local 45-frame archive."""
from pathlib import Path
import hashlib
import json
import sys

from progress import file_sha256, parse_sha256sums

BLIND45 = Path("outputs/roman-wfi09-blind45/20261214T110711Z")
SPRINT1 = Path("outputs/roman-verification/20261218T092605Z-sprint1")
DETECTOR = "WFI09"
STAMP = 31
MAX_ORIGIN = 4088 - STAMP


def load_targets(summary=SPRINT1 / "producer_summary.json", sums=SPRINT1 / "SHA256SUMS"):
    """The six Sprint 1 Tier 3 rows, hashed against that run's SHA256SUMS."""
    hashes = parse_sha256sums(sums.read_text())
    name = summary.name
    if hashes.get(name) != file_sha256(summary):
        raise ValueError(f"{summary} does not match SHA256SUMS")
    sources = [r for r in json.loads(summary.read_text()) if r.get("tier") == "TIER_3_EXPLORATORY"]
    if len(sources) != 6:
        raise ValueError("Expected six Tier 3 exploratory sources")
    return sources


def verify_manifest(base=BLIND45):
    manifest = base / "manifest.json"
    hashes = parse_sha256sums((base / "SHA256SUMS").read_text())
    if hashes.get("manifest.json") != file_sha256(manifest):
        raise ValueError("manifest.json does not match SHA256SUMS")
    frames = json.loads(manifest.read_text())
    if len(frames) != 45:
        raise ValueError("Expected 45 archived frames")
    return frames


def read_sized_blob(stream, dest, expected, label):
    digest = hashlib.sha256()
    remaining = expected
    with dest.open("wb") as output:
        while remaining:
            buf = stream.read(min(remaining, 2**20))
            if not buf:
                raise OSError(label)
            output.write(buf)
            digest.update(buf)
            remaining -= len(buf)
    return digest.hexdigest()


def main():
    import asdf
    import numpy as np

    sources = load_targets()
    frames = verify_manifest()
    sky = np.array([(r["ra_deg"], r["dec_deg"]) for r in sources])
    native = Path("native.asdf")
    out = []
    for row in frames:
        size = int(sys.stdin.buffer.readline())
        digest = read_sized_blob(sys.stdin.buffer, native, size, row["visit"])
        if digest != row["sha256"]:
            raise ValueError(row["visit"])
        with asdf.open(native, lazy_load=True) as handle:
            im = handle["roman"]
            meta = im["meta"]
            if str(meta["observation"]["visit_id"]) != row["visit"] or meta["instrument"]["detector"] != DETECTOR:
                raise ValueError(row["visit"])
            xy = np.array(meta["wcs"].invert(*sky.T, with_bounding_box=False)).T
            origin = np.rint(xy).astype(int) - STAMP // 2
            data = {}
            for name in ("data", "err", "dq"):
                array = np.asarray(im[name])
                fill = 1 if name == "dq" else np.nan
                data[name] = np.stack([
                    array[y:y + STAMP, x:x + STAMP].copy() if 0 <= x <= MAX_ORIGIN and 0 <= y <= MAX_ORIGIN
                    else np.full((STAMP, STAMP), fill, dtype=array.dtype)
                    for x, y in origin
                ])
            out.append(dict(visit=row["visit"], sha=row["sha256"], origin=origin, xy=xy, **data))
            if len(out) % 5 == 0:
                print("Verified full frames", len(out), file=sys.stderr)
    np.savez_compressed(
        "six.npz",
        keys_order=[r["candidate_id"] for r in sources],
        **{key: np.array([row[key] for row in out]) for key in out[0]},
    )


if __name__ == "__main__":
    main()
