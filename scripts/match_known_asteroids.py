#!/usr/bin/env python3
"""Stage M4 of the moving-object track: were known asteroids at the places of a frozen track list?

    match_known_asteroids.py configs/tracks-1083-f106-wfi09-a.json

Roman's own position comes from JPL Horizons, and JPL's small-body identification service computes
where every known object stood as seen from there. Only a sky position, a time and the telescope's
place are sent. The precise answer takes several minutes.
"""
from __future__ import annotations

import argparse
import json
import math
import sys
from datetime import datetime, timezone
from pathlib import Path
from urllib.error import HTTPError
from urllib.parse import urlencode
from urllib.request import urlopen

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / "scripts"))

from watch_mast_archive import separation, write_whole  # noqa: E402

HORIZONS = "https://ssd.jpl.nasa.gov/api/horizons.api"
IDENTIFY = "https://ssd-api.jpl.nasa.gov/sb_ident.api"
ROMAN = "-211"
OUT = ROOT / "outputs/roman-known-asteroids"
TIMEOUT = 560
MARGIN = 0.05                 # Degrees added around the tracks.
MAX_OFF_ARCSEC = 5.0
MAX_SPEED_OFF = 0.1           # Share of the track's speed.
MJD = 2400000.5


class LookupFailed(RuntimeError):
    """An answer that cannot be used. It never means that no known object is there."""


def ask(url, query, opener=urlopen):
    try:
        with opener(url + "?" + urlencode(query), timeout=TIMEOUT) as response:
            return json.loads(response.read().decode())
    except HTTPError as error:
        raise LookupFailed(f"JPL answered HTTP {error.code}") from None
    except (OSError, ValueError) as error:
        raise LookupFailed(f"JPL gave no usable answer ({type(error).__name__})") from None


def telescope_state(mjd, opener=urlopen):
    """Roman's place and velocity relative to the Sun, in au and au per day, in the sky's own frame."""
    answer = ask(HORIZONS, dict(
        format="json", COMMAND=f"'{ROMAN}'", OBJ_DATA="'NO'", MAKE_EPHEM="'YES'", EPHEM_TYPE="'VECTORS'",
        CENTER="'500@10'", REF_PLANE="'FRAME'", OUT_UNITS="'AU-D'", VEC_TABLE="'2'", TLIST=f"'{mjd + MJD:.6f}'",
        CSV_FORMAT="'YES'"), opener)
    try:
        row = answer["result"].split("$$SOE")[1].split("$$EOE")[0].strip().splitlines()[0]
        state = [float(value) for value in row.split(",")[2:8]]
    except (KeyError, IndexError, ValueError):
        raise LookupFailed("JPL has no position for Roman at that time") from None
    if len(state) != 6 or not 0.9 < math.hypot(*state[:3]) < 1.1:
        raise LookupFailed("JPL's position for Roman is not plausible")
    return state


def sexagesimal(value, hours=False):
    sign, value = "M" if value < 0 else "", abs(value) / (15 if hours else 1)
    total = round(value * 3600, 2)
    return f"{sign}{int(total // 3600):02d}-{int(total % 3600 // 60):02d}-{total % 60:05.2f}"


def angle(text):
    """Degrees from JPL's "20:14:26.33" or "-19 54'32.5\\""."""
    negative = text.strip().startswith("-")
    parts = [float(part) for part in text.replace("'", " ").replace('"', " ").replace(":", " ").replace("-", " ").split()]
    value = sum(part / 60 ** k for k, part in enumerate(parts)) * (15 if ":" in text else 1)
    return -value if negative else value


def known_objects(ra, dec, half, mjd, opener=urlopen):
    """Known asteroids and comets inside a square field at one moment, from fully integrated orbits."""
    state = telescope_state(mjd, opener)
    answer = ask(IDENTIFY, {
        "two-pass": "true", "suppress-first-pass": "true", "obs-time": f"{mjd + MJD:.6f}",
        "xobs": ",".join(f"{value:.12e}" for value in state), "fov-ra-center": sexagesimal(ra, True),
        "fov-dec-center": sexagesimal(dec), "fov-ra-hwidth": f"{half:.4f}", "fov-dec-hwidth": f"{half:.4f}"}, opener)
    if "n_second_pass" not in answer:
        raise LookupFailed("JPL did not finish the precise calculation")
    rows = []
    for row in answer.get("data_second_pass") or []:
        rows.append(dict(name=row[0], ra=angle(row[1]), dec=angle(row[2]), magnitude_v=float(row[6]) if row[6] not in (None, "n.a.") else None,
                         ra_rate=float(row[7]), dec_rate=float(row[8])))
    if len(rows) != int(answer["n_second_pass"]):
        raise LookupFailed("JPL's list is incomplete")
    return rows


def compare(track, known, mjd):
    """The nearest known object at the same moment, and whether place and motion both agree."""
    turn = math.radians(track["angle_deg"])
    east, north = track["rate_arcsec_per_hour"] * math.sin(turn), track["rate_arcsec_per_hour"] * math.cos(turn)
    hours = 24 * (mjd - track["time_mjd"])
    dec = track["dec_deg"] + north * hours / 3600
    ra = track["ra_deg"] + east * hours / 3600 / math.cos(math.radians(dec))
    out = dict(name=track["name"], result="NO_KNOWN_OBJECT", nearest=None)
    ranked = sorted((3600 * separation(ra, dec, row["ra"], row["dec"]), row["name"], row) for row in known)
    if ranked:
        off, name, row = ranked[0]
        slip = math.hypot(row["ra_rate"] - east, row["dec_rate"] - north) / track["rate_arcsec_per_hour"]
        out.update(nearest=name, off_arcsec=round(off, 1), speed_off_percent=round(100 * slip, 1))
        if off <= MAX_OFF_ARCSEC and slip <= MAX_SPEED_OFF:
            out["result"] = "KNOWN"
    return out


def match(path, opener=urlopen):
    frozen = json.loads(Path(path).read_text())
    if frozen.get("schema") != "frozen-tracks-1" or not frozen["tracks"]:
        raise ValueError(f"{path} is not a frozen track list")
    tracks = frozen["tracks"]
    mjd = sum(row["time_mjd"] for row in tracks) / len(tracks)
    ra = sum((row["ra_deg"] - tracks[0]["ra_deg"] + 180) % 360 - 180 for row in tracks) / len(tracks) + tracks[0]["ra_deg"]
    dec = sum(row["dec_deg"] for row in tracks) / len(tracks)
    half = MARGIN + max(separation(ra, dec, row["ra_deg"], row["dec_deg"]) for row in tracks)
    known = known_objects(ra % 360, dec, half, mjd, opener)
    return dict(schema="known-asteroids-1", tracks=str(path), checked_at=datetime.now(timezone.utc).strftime("%Y-%m-%dT%H:%M:%SZ"),
                time_mjd=round(mjd, 6), ra_deg=round(ra % 360, 5), dec_deg=round(dec, 5), half_width_deg=round(half, 4),
                known_in_field=known, tracks_checked=[compare(row, known, mjd) for row in tracks])


def main(argv=None):
    parser = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    parser.add_argument("tracks", type=Path)
    args = parser.parse_args(argv)
    try:
        result = match(args.tracks)
    except (LookupFailed, OSError, ValueError, KeyError) as error:
        print(f"Known-object check failed: {error}", file=sys.stderr)
        return 1
    OUT.mkdir(parents=True, exist_ok=True)
    path = OUT / f"{args.tracks.stem}-{result['checked_at'].replace('-', '').replace(':', '')}.json"
    write_whole(path, json.dumps(result, indent=1) + "\n")
    for row in result["tracks_checked"]:
        print(f"{row['name']}: {row['result']}, nearest {row['nearest']} at {row.get('off_arcsec')} arcsec")
    print(path.relative_to(ROOT))
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
