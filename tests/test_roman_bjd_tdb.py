"""EME2000 / J2000 BJD_TDB conversion. No Roman pixels are opened."""
import importlib.util
import math
import unittest

from roman_bjd_tdb import (
    UnsupportedEphemerisFrame, eme2000_to_icrs, geometric_light_time_s,
    icrs_barycentric_state, infer_origin, infer_units_km, midpoint_bjd_tdb,
    normalize_frame,
)

# Archived Sprint 15 header r0100801001001007001_0001_wfi01_f146.asdf
EME2000 = dict(
    frame="EME2000",
    position=(129396386.69129635, 68787613.68322362, 29738975.936470997),
    velocity=(-15.66486836240455, 23.641542968522273, 10.330030399978126),
    time=61337.381944444445,
    start="2026-10-24T09:09:59.655",
    end="2026-10-24T09:11:02.905",
)
TARGET = (80.19952655394724, -69.1455055942107)
# Independent Astropy 8.0.3 FK5→ICRS geometric delay on the propagated state.
ASTROPY_LIGHT_TIME_S = 13.94620629974201
ASTROPY_BJD_TDB = 2461337.883268619


class FrameBias(unittest.TestCase):
    def test_eme2000_is_not_a_string_alias(self):
        rotated = eme2000_to_icrs(EME2000["position"])
        delta = math.dist(rotated, EME2000["position"])
        self.assertGreater(delta, 1.0)
        self.assertLess(delta, 50.0)
        self.assertEqual(normalize_frame("EME2000"), "EME2000")
        self.assertEqual(normalize_frame("J2000"), "EME2000")
        self.assertEqual(normalize_frame("ICRS/BCRS"), "ICRS")

    def test_icrs_state_is_unrotated(self):
        pos, vel = icrs_barycentric_state(EME2000["position"], EME2000["velocity"], "ICRS/BCRS")
        self.assertEqual(pos, EME2000["position"])
        self.assertEqual(vel, EME2000["velocity"])

    def test_unknown_frame_raises(self):
        with self.assertRaises(UnsupportedEphemerisFrame) as caught:
            normalize_frame("TEME")
        self.assertIn("TEME", str(caught.exception))
        with self.assertRaises(UnsupportedEphemerisFrame):
            icrs_barycentric_state(EME2000["position"], EME2000["velocity"], "GCRF")

    def test_ssb_km_inferred_from_archived_header(self):
        self.assertEqual(infer_units_km(EME2000["position"]), 1.0)
        self.assertEqual(infer_origin(EME2000["position"]), "SSB")
        metres = tuple(1000.0 * x for x in EME2000["position"])
        pos, _ = icrs_barycentric_state(metres, tuple(1000.0 * x for x in EME2000["velocity"]), "EME2000")
        km, _ = icrs_barycentric_state(EME2000["position"], EME2000["velocity"], "EME2000")
        self.assertLess(math.dist(pos, km), 1e-6)

    def test_geocentric_without_ssb_origin_raises(self):
        geo = (7000.0, 0.0, 0.0)
        self.assertEqual(infer_origin(geo), "GEOCENTER")
        with self.assertRaisesRegex(ValueError, "Geocentric"):
            icrs_barycentric_state(geo, (0.0, 7.5, 0.0), "EME2000")


@unittest.skipUnless(importlib.util.find_spec("astropy"), "astropy is not installed")
class AstropyBcrs(unittest.TestCase):
    def test_eme2000_matches_astropy_to_sub_millisecond(self):
        from astropy.time import Time
        from astropy.coordinates import FK5, ICRS, CartesianRepresentation, CartesianDifferential
        from astropy import units as u

        bjd = midpoint_bjd_tdb(
            EME2000["start"], EME2000["end"], EME2000["position"], EME2000["velocity"],
            EME2000["frame"], TARGET[0], TARGET[1], EME2000["time"])
        window = Time([[EME2000["start"], EME2000["end"]]], scale="utc")
        mid = window[0, 0] + 0.5 * (window[0, 1] - window[0, 0])
        dt = 86400.0 * (float(mid.utc.mjd) - EME2000["time"])
        xyz = tuple(p + dt * v for p, v in zip(EME2000["position"], EME2000["velocity"]))
        data = CartesianRepresentation(*(u.Quantity(xyz, u.km))).with_differentials(
            CartesianDifferential(*(u.Quantity(EME2000["velocity"], u.km / u.s))))
        cart = FK5(data, equinox="J2000").transform_to(ICRS()).cartesian
        astropy_pos = (cart.x.to_value(u.km), cart.y.to_value(u.km), cart.z.to_value(u.km))
        ours, _ = icrs_barycentric_state(xyz, EME2000["velocity"], "EME2000")
        delay = geometric_light_time_s(ours, *TARGET)
        astropy_delay = geometric_light_time_s(astropy_pos, *TARGET)
        self.assertLess(abs(delay - astropy_delay), 0.001)
        self.assertLess(abs(delay - ASTROPY_LIGHT_TIME_S), 0.001)
        self.assertLess(abs((bjd - ASTROPY_BJD_TDB) * 86400.0), 0.001)
        naive = geometric_light_time_s(xyz, *TARGET)
        self.assertGreater(abs(delay - naive), 0.0)


if __name__ == "__main__":
    unittest.main()
