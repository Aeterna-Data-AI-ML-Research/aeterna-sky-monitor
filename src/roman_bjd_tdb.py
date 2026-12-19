"""BJD_TDB from Roman WFI spacecraft ephemerides.

Archived 12 October 2024 Sprint 15 headers (for example
``r0100801001001007001_0001_wfi01_f146``) store:

* ``ephemeris_reference_frame: EME2000``
* ``spatial_{x,y,z}``, ``velocity_{x,y,z}``, ``time`` (MJD UTC), ``type``
* no origin or units keys in the ephemeris mapping

Those state vectors have |r| ≈ 1.495e8 km (≈ 1 au from the SSB) and
|v| ≈ 30 km/s. The same files sit ≈ 1.49e6 km from Earth's barycenter,
which is the Sun–Earth L2 distance, so the origin is SSB, not geocentric,
and the units are kilometres / km s⁻¹.

EME2000 is the Earth mean equator and equinox of J2000.0. It is not ICRS.
This module applies the IAU 2000 frame bias (IERS Conventions 2010,
Table 5.1c) from J2000/EME2000 into ICRS, then the geometric light-time
in BCRS. ICRS/BCRS states are left unrotated. Unknown frames raise.
"""

from __future__ import annotations

import math
import re

C_KM_S = 299792.458
# IERS Conventions 2010 Table 5.1c, milliarcseconds → radians.
_MAS = math.pi / (180.0 * 3600.0 * 1000.0)
_DA0 = -14.6 * _MAS
_XI0 = -16.6170 * _MAS
_ETA0 = -6.8192 * _MAS
# ICRS → mean J2000/EME2000 (small-angle). EME2000 → ICRS is the transpose.
_ICRS_TO_J2000 = (
    (1.0, _DA0, -_XI0),
    (-_DA0, 1.0, -_ETA0),
    (_XI0, _ETA0, 1.0),
)
_J2000_TO_ICRS = (
    (1.0, -_DA0, _XI0),
    (_DA0, 1.0, _ETA0),
    (-_XI0, -_ETA0, 1.0),
)
ICRS_FRAMES = {"ICRS", "ICRS/BCRS", "BCRS"}
J2000_FRAMES = {"EME2000", "J2000", "FK5"}
SSB_ORIGINS = {"SSB", "BARYCENTER", "BCRS", "ICRS"}
GEO_ORIGINS = {"GEOCENTER", "GEO", "ITRS", "GCRS", "EARTH"}
# 5e6 km sits between L2-from-Earth (~1.5e6 km) and 0.03 au.
GEO_RADIUS_KM = 5_000_000.0
METRE_RADIUS = 1e10


class UnsupportedEphemerisFrame(ValueError):
    """Roman state vector is not ICRS, J2000, or EME2000."""


def parse_ephemeris_mapping(raw: bytes) -> dict[str, str]:
    match = re.search(rb"\n    ephemeris: \{([^}]+)\}", raw)
    if not match:
        raise ValueError("No Roman ASDF ephemeris mapping")
    return dict(item.strip().split(": ", 1) for item in match[1].decode().split(","))


def parse_exposure_window(raw: bytes) -> tuple[str, str]:
    block = raw.split(b"\n    exposure:")[1]
    start, end = (re.search(rb"\n      " + key + rb": !time/\S+ (\S+)", block)[1].decode()
                  for key in (b"start_time", b"end_time"))
    return start, end


def normalize_frame(frame: str) -> str:
    name = str(frame).strip()
    if name in ICRS_FRAMES:
        return "ICRS"
    if name in J2000_FRAMES:
        return "EME2000"
    raise UnsupportedEphemerisFrame(
        f"Unsupported ephemeris_reference_frame {frame!r}. "
        "Accepted frames are ICRS, ICRS/BCRS, BCRS, J2000, FK5, and EME2000."
    )


def _dot(row, vec):
    return row[0] * vec[0] + row[1] * vec[1] + row[2] * vec[2]


def _rotate(matrix, vec):
    return (_dot(matrix[0], vec), _dot(matrix[1], vec), _dot(matrix[2], vec))


def eme2000_to_icrs(vector):
    """Rotate a J2000/EME2000 cartesian vector into ICRS (IAU 2000 frame bias)."""
    return _rotate(_J2000_TO_ICRS, tuple(float(x) for x in vector))


def infer_units_km(position) -> float:
    radius = math.sqrt(sum(float(x) * float(x) for x in position))
    if radius >= METRE_RADIUS:
        return 0.001
    return 1.0


def infer_origin(position_km) -> str:
    radius = math.sqrt(sum(float(x) * float(x) for x in position_km))
    return "GEOCENTER" if radius < GEO_RADIUS_KM else "SSB"


def icrs_barycentric_state(position, velocity, frame, origin=None):
    """Return SSB ICRS position (km) and velocity (km/s)."""
    scale = infer_units_km(position)
    pos = tuple(float(x) * scale for x in position)
    vel = tuple(float(x) * scale for x in velocity)
    kind = normalize_frame(frame)
    if kind == "EME2000":
        pos = eme2000_to_icrs(pos)
        vel = eme2000_to_icrs(vel)
    label = (origin or infer_origin(pos)).upper()
    if label in GEO_ORIGINS:
        raise ValueError(
            "Geocentric Roman states need an explicit SSB origin; archived "
            "EME2000 headers are barycentric (SSB, km)."
        )
    if label not in SSB_ORIGINS:
        raise ValueError(f"Unsupported ephemeris origin {origin!r}")
    return pos, vel


def geometric_light_time_s(position_km, ra_deg, dec_deg) -> float:
    ra, dec = math.radians(ra_deg), math.radians(dec_deg)
    los = (math.cos(ra) * math.cos(dec), math.sin(ra) * math.cos(dec), math.sin(dec))
    return _dot(position_km, los) / C_KM_S


def midpoint_bjd_tdb(start_utc, end_utc, position, velocity, frame, ra_deg, dec_deg,
                     state_mjd, origin=None) -> float:
    """Barycentric JD (TDB) of the exposure midpoint plus geometric light-time."""
    from astropy.time import Time

    window = Time([[start_utc, end_utc]], scale="utc")
    mid = window[0, 0] + 0.5 * (window[0, 1] - window[0, 0])
    dt_s = 86400.0 * (float(mid.utc.mjd) - float(state_mjd))
    if abs(dt_s) >= 300:
        raise ValueError(f"Ephemeris epoch is {dt_s:.3f} s from the exposure midpoint")
    raw = (position[0] + dt_s * velocity[0],
           position[1] + dt_s * velocity[1],
           position[2] + dt_s * velocity[2])
    pos, _ = icrs_barycentric_state(raw, velocity, frame, origin)
    return float(mid.tdb.jd) + geometric_light_time_s(pos, ra_deg, dec_deg) / 86400.0


def bjd_tdb_from_headers(paths, los):
    """Vector BJD_TDB and ephemeris types for Roman ASDF header files.

    ``los`` is the ICRS cartesian unit vector toward the target. Returned
    Julian dates match ``roman_lmc_sprint10.bjd`` for ICRS/BCRS states and
    apply the EME2000→ICRS frame bias otherwise.
    """
    from astropy.time import Time
    import numpy as np

    starts, ends, states, pos, vel, frames, times = [], [], [], [], [], [], []
    for path in paths:
        raw = path.read_bytes() if hasattr(path, "read_bytes") else open(path, "rb").read()
        fields = parse_ephemeris_mapping(raw)
        start, end = parse_exposure_window(raw)
        starts.append(start)
        ends.append(end)
        states.append(fields["type"])
        frames.append(fields["ephemeris_reference_frame"])
        times.append(float(fields["time"]))
        pos.append([float(fields[f"spatial_{axis}"]) for axis in "xyz"])
        vel.append([float(fields[f"velocity_{axis}"]) for axis in "xyz"])
    window = Time(np.column_stack([starts, ends]), scale="utc")
    mid = window[:, 0] + 0.5 * (window[:, 1] - window[:, 0])
    pos = np.asarray(pos, float)
    vel = np.asarray(vel, float)
    dt = 86400.0 * (mid.utc.mjd - np.asarray(times, float))
    if np.max(np.abs(dt)) >= 300:
        raise ValueError("Ephemeris epoch is more than 300 s from an exposure midpoint")
    propagated = pos + dt[:, None] * vel
    rotated = np.empty_like(propagated)
    for i, frame in enumerate(frames):
        rotated[i], _ = icrs_barycentric_state(propagated[i], vel[i], frame)
    delay = rotated @ np.asarray(los, float) / C_KM_S
    return mid.tdb.jd + delay / 86400.0, states
