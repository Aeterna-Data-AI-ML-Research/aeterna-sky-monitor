"""Catalog light curves and the few-visit search, on made-up catalogs with a known answer."""
import hashlib
import json
import sys
import tempfile
import unittest
from dataclasses import replace
from pathlib import Path
from unittest import mock

import numpy as np
import pyarrow as pa
import pyarrow.parquet as pq

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT/"src"))

import roman_catalog_photometry as phot  # noqa: E402
import roman_catalog_ranking as ranking  # noqa: E402
import roman_few_visit as few  # noqa: E402

RULES = few.load_rules(ROOT/"configs/few_visit_v1.json")
SATURATED = 2
MINUTE = 1/1440


def deep_field_times():
    """Twelve epochs in five filters, each with three exposures ten minutes apart."""
    times, filters, start = [], [], 61400.
    for name, epochs in (("F087", 2), ("F106", 2), ("F129", 2), ("F213", 3), ("F146", 3)):
        for _ in range(epochs):
            times += [start+10*k*MINUTE for k in range(3)]
            filters += [name]*3
            start += .2
    return np.array(times), np.array(filters)


class Field:
    """A made-up field written as official-style catalogs."""

    def __init__(self, folder, times, filters, stars=1500, variables=(), seed=1, ra=359.99):
        rng = np.random.default_rng(seed)
        self.folder, self.times, self.filters = Path(folder), times, filters
        self.ra, self.dec = ra+rng.uniform(0, .06, stars), -30+rng.uniform(0, .05, stars)
        self.mag = rng.uniform(18.6, 24.9, stars)
        self.flux = 10**(.4*(phot.AB_ZERO-self.mag))
        self.variables = dict(variables)
        self.x, self.y = (self.ra-ra)/.06*4000+40, (self.dec+30)/.05*4000+40
        cat = self.folder/"field/cat"
        cat.mkdir(parents=True)
        exposures, files = [], {}
        for j, (start, name) in enumerate(zip(times, filters)):
            obs = f"r01400{j:014d}_0001_wfi09_{name.lower()}"
            truth = self.flux.copy()
            for i, shape in self.variables.items():
                truth[i] *= shape(j)
            error = np.hypot(.003*truth, 8.)
            seen = rng.random(stars) > .03
            offset = 1+.01*np.sin(j)
            def measured(scale):
                return ((truth+rng.normal(0, error*scale))*offset)[seen].astype(np.float32)
            # Faint positions scatter as in real catalogs, often by more than the match radius.
            jitter = rng.normal(0, 1, (2, stars))*np.where(self.mag > 24, .025, .004)/3600
            flags = np.zeros(stars, np.int32)
            flags[:20] = SATURATED
            columns = dict(
                ra_psf=((self.ra+jitter[0]+2e-3/3600) % 360)[seen], dec_psf=(self.dec+jitter[1])[seen],
                x_psf=self.x[seen].astype(np.float32), y_psf=self.y[seen].astype(np.float32),
                psf_flux=measured(1), psf_flux_err=error[seen].astype(np.float32),
                aper02_flux=measured(1.1), aper02_flux_err=(1.1*error)[seen].astype(np.float32),
                image_flags=flags[seen], psf_flags=np.zeros(seen.sum(), np.int32),
                is_extended=np.zeros(seen.sum(), bool), nn_distance=np.full(seen.sum(), 2., np.float32))
            path = cat/f"{obs}_cat.parquet"
            pq.write_table(pa.table(columns), path)
            files[path.name] = dict(product=path.name, bytes=path.stat().st_size, sha256=phot.sha256_file(path))
            exposures.append(dict(obs_id=obs, t_min=float(start), exptime=294., ra=ra, dec=-30.))
        digest = hashlib.sha256(json.dumps(exposures, sort_keys=True, separators=(",", ":")).encode()).hexdigest()
        self.dataset = self.folder/"field.json"
        self.dataset.write_text(json.dumps(dict(
            schema="roman-dataset-1", name="field", filter="F146", detector="WFI09", exposures=exposures,
            count=len(exposures), exposures_sha256=digest)))
        (cat/"manifest.json").write_text(json.dumps(dict(exposures_sha256=digest, files=files)))
        self.cat = cat

    def series(self, min_points=5):
        _dataset, ready = phot.verified_exposures(self.dataset, self.cat)
        for row, name in zip(ready, self.filters, strict=True):
            row["filter"] = name                      # One list per filter in real use.
        return phot.assemble(ready, RULES, min_points)

    def rows(self, series, which):
        out = []
        for i in which:
            far = np.hypot((series.ra-self.ra[i]+180) % 360-180, series.dec-self.dec[i])*3600
            out.append(int(np.argmin(far)) if far.min() < .05 else None)
        return out


def epoch_change(size, seed):
    """A different brightness in every epoch of three exposures."""
    levels = np.random.default_rng(seed).normal(0, size, 100)
    return lambda j: 1+levels[j//3]


class CatalogSeries(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        cls.folder = tempfile.TemporaryDirectory()
        cls.addClassCleanup(cls.folder.cleanup)
        times, filters = deep_field_times()
        rng = np.random.default_rng(5)
        cls.changing = np.arange(100, 130)
        cls.field = Field(cls.folder.name, times, filters,
                          variables={int(i): epoch_change(.15, int(i)) for i in cls.changing})
        cls.raw = cls.field.series()
        cls.series, cls.report = phot.calibrate(cls.raw, RULES, rng)
        cls.result = few.search(cls.series, RULES, rng)

    def test_sources_are_matched_once_across_zero_right_ascension(self):
        rows = [row for row in self.field.rows(self.raw, range(20, 1500)) if row is not None]
        self.assertGreater(len(rows), 1450)
        self.assertEqual(len(set(rows)), len(rows))
        self.assertLess(len(self.raw.ra), 1510)
        self.assertGreater(np.median(self.raw.good.sum(1)), 32)

    def test_saturated_measurements_are_dropped(self):
        everything = self.field.series(min_points=0)
        rows = self.field.rows(everything, range(20))
        self.assertNotIn(None, rows)
        self.assertFalse(everything.good[rows].any())
        self.assertTrue(everything.good[self.field.rows(everything, [40])].any())
        self.assertGreaterEqual(self.raw.rejected["image_flags"], 20*30)

    def test_a_missing_catalog_stops_the_search(self):
        manifest = self.field.cat/"manifest.json"
        whole = manifest.read_text()
        self.addCleanup(manifest.write_text, whole)
        part = json.loads(whole)
        part["files"].pop(sorted(part["files"])[3])
        manifest.write_text(json.dumps(part))
        with self.assertRaisesRegex(ValueError, "1 of 36 catalogs"):
            phot.verified_exposures(self.field.dataset, self.field.cat)
        self.assertEqual(len(phot.verified_exposures(self.field.dataset, self.field.cat, partial=True)[1]), 35)

    def test_split_entries_are_joined_and_real_pairs_are_kept(self):
        anchor = np.array([[0., 0], [.1, 0], [5, 0], [5.1, 0], [9, 0]])
        count = np.array([6., 2, 8, 8, 4])
        present = np.zeros((5, 8), bool)
        present[0, :6], present[1, 6:], present[2:4], present[4, :4] = True, True, True, True
        total, number = phot.merge(anchor, anchor*count[:, None], count, present)
        self.assertEqual(sorted(number), [4, 8, 8, 8])
        np.testing.assert_allclose(sorted((total/number[:, None])[:, 0]), [.025, 5, 5.1, 9])

    def test_exposure_offsets_are_removed(self):
        mag = phot.star_magnitude(self.series)
        bright = mag < 21
        def spread(series):
            level = phot.filter_means(series.flux, series.good, series.filters)
            return float(np.nanmedian(phot.scatter(series.flux/level-1, series.good)[bright]))
        self.assertLess(spread(self.series), .75*spread(self.raw))
        self.assertFalse(self.report["primary"]["tilt_used"])

    def test_changing_stars_are_found_and_steady_ones_are_not(self):
        passed = {row["row"] for row in self.result["candidates"] if row["passed"]}
        rows = self.field.rows(self.series, self.changing)
        bright = [row for i, row in zip(self.changing, rows) if self.field.mag[i] < 22.5]
        self.assertGreaterEqual(sum(row in passed for row in bright), .85*len(bright))
        self.assertLessEqual(len(passed-set(rows)), 3)
        self.assertEqual(self.result["state"], "OK")
        self.assertLess(self.result["shuffled_expected"], 2)
        low, high = RULES["held_out_share_limits"]
        self.assertTrue(low <= self.result["held_out_share_below_5_percent"] <= high)

    def test_the_size_of_the_change_is_recovered(self):
        sizes = [row["change_percent"] for row in self.result["candidates"] if row["passed"] and row["magnitude"] < 22.5]
        self.assertTrue(9 < np.median(sizes) < 21, np.median(sizes))

    def test_the_receipt_follows_its_schema(self):
        try:
            from jsonschema import Draft202012Validator
        except ImportError:
            self.skipTest("jsonschema is not installed here")
        schema = json.loads((ROOT/"docs/protocols/few_visit_schema.json").read_text())
        dataset = json.loads(self.field.dataset.read_text())
        record = few.receipt(self.result, [dataset], self.field.times, "20270101T000000Z", "sha256:"+"a"*64,
                             ROOT/"configs/few_visit_v1.json")
        Draft202012Validator(schema).validate(json.loads(json.dumps(record)))
        self.assertEqual(record["stages"]["F2"], "PASS")
        self.assertTrue(all(row["grade"] == "FEW_VISIT_CANDIDATE" for row in record["candidates"]))
        poor = few.receipt(dict(self.result, held_out_share_below_5_percent=.3), [dataset], self.field.times,
                           "20270101T000000Z", "sha256:"+"a"*64, ROOT/"configs/few_visit_v1.json")
        self.assertEqual((poor["stages"]["F1"], poor["candidates"]), ("FAIL", []))
        Draft202012Validator(schema).validate(json.loads(json.dumps(poor)))

    def test_altered_files_are_refused(self):
        path = next(self.field.cat.glob("r*.parquet"))
        kept = path.read_bytes()
        try:
            path.write_bytes(kept+b"x")
            with self.assertRaisesRegex(ValueError, "recorded checksum"):
                phot.verified_exposures(self.field.dataset, self.field.cat)
        finally:
            path.write_bytes(kept)
        edited = json.loads(self.field.dataset.read_text())
        edited["exposures"][0]["t_min"] += 1
        other = Path(self.folder.name)/"edited.json"
        other.write_text(json.dumps(edited))
        with self.assertRaisesRegex(ValueError, "not an intact"):
            phot.verified_exposures(other, self.field.cat)


class Statistic(unittest.TestCase):
    def setUp(self):
        self.times, self.filters = deep_field_times()
        self.labels = few.epoch_labels(self.times, self.filters, 30)
        self.rng = np.random.default_rng(3)

    def test_epochs_do_not_cross_filters(self):
        self.assertEqual(len(np.unique(self.labels)), 12)
        close = few.epoch_labels(np.array([0., MINUTE, 2*MINUTE]), np.array(["F087", "F106", "F087"]), 30)
        self.assertEqual(len(np.unique(close)), 2)

    def test_steady_sources_have_standard_scores(self):
        weight = np.full((4000, 36), 1/.01**2)
        out = few.epoch_statistic(self.rng.normal(0, .01, (4000, 36)), weight, self.labels, self.filters, 10)
        self.assertAlmostEqual(float(out["score"].mean()), 0, delta=.06)
        self.assertAlmostEqual(float(out["score"].std()), 1, delta=.06)
        self.assertEqual(set(out["epochs"].tolist()), {12})

    def test_one_bad_exposure_is_not_more_significant_than_its_shuffles(self):
        change = self.rng.normal(0, .01, (800, 36))
        change[:, 7] += np.where(np.arange(800) < 200, .2, 0)
        weight = np.full(change.shape, 1/.01**2)
        score = few.epoch_statistic(change, weight, self.labels, self.filters, 10)["score"]
        null = few.null_scores(change, weight, self.labels, self.filters, 10, 50, self.rng)
        p = few.pooled_p(score, null, np.linspace(19, 20, 800)[self.rng.permutation(800)], 400)
        self.assertEqual(int((few.benjamini_hochberg(p) <= .05).sum()), 0)

    def test_changing_stars_do_not_hide_each_other(self):
        change = self.rng.normal(0, .01, (900, 36))
        change[:90] += self.rng.normal(0, .15, (90, 12))[:, self.labels]
        weight = np.full(change.shape, 1/.01**2)
        score = few.epoch_statistic(change, weight, self.labels, self.filters, 10)["score"]
        null = few.null_scores(change, weight, self.labels, self.filters, 10, 200, self.rng)
        q = few.benjamini_hochberg(few.pooled_p(score, null, np.linspace(19, 20, 900)[self.rng.permutation(900)], 400))
        self.assertGreaterEqual(int((q[:90] <= .05).sum()), 88)
        self.assertLessEqual(int((q[90:] <= .05).sum()), 10)

    def test_single_exposure_epochs_are_underpowered(self):
        times, filters = np.arange(6)*.2, np.array(["F146"]*6)
        self.assertFalse(few.shufflable(few.epoch_labels(times, filters, 30), filters))
        self.assertTrue(few.shufflable(self.labels, self.filters))

    def test_false_discovery_rate(self):
        np.testing.assert_allclose(few.benjamini_hochberg(np.array([.01, .04, .03, .5])), [.04, .16/3, .16/3, .5])
        self.assertEqual(len(few.benjamini_hochberg(np.array([]))), 0)


class SharedExposureVeto(unittest.TestCase):
    def series(self, wrong):
        times, filters = deep_field_times()
        rng = np.random.default_rng(8)
        mag = rng.uniform(18.6, 23, 1200)
        flux = 10**(.4*(phot.AB_ZERO-mag))[:, None]*np.ones(36)
        error = np.hypot(.003*flux, 8.)
        flux = flux+rng.normal(0, error)
        for j, factor in wrong.items():
            flux[:60, j] *= factor                        # These exposures misread part of the field.
        ones = np.ones_like(flux)
        series = phot.Series(flux, error, flux+rng.normal(0, .3*error), error, ones > 0, 100*ones, 100*ones,
                             rng.uniform(10, 10.1, 1200), rng.uniform(1, 1.1, 1200), np.zeros(1200, bool),
                             np.full(1200, 2.), times, filters, [f"e{k}" for k in range(36)], {})
        return series, rng

    def force(self, series, rng, bad):
        """Search while the first 60 sources look significant for as long as any bad exposure is present."""
        real = few.scored

        def scored(flux, *args):
            out = real(flux, *args)
            if any(np.isclose(flux[:60], series.flux[:60, j:j+1]).any(1).all() for j in bad):
                out["p"][:60] = 1e-9
            return out
        with mock.patch.object(few, "scored", scored):
            return few.search(series, RULES, rng)

    def test_one_bad_exposure_makes_no_candidate(self):
        series, rng = self.series({4: 1.5})
        result = few.search(series, RULES, rng)
        self.assertEqual([row for row in result["candidates"] if row["passed"]], [])

    def test_the_exposure_behind_many_candidates_is_removed(self):
        series, rng = self.series({4: 1.5})
        result = self.force(series, rng, [4])
        self.assertEqual(result["vetoed"], ["e4"])
        self.assertEqual(result["candidates"], [])

    def test_nothing_is_graded_when_single_exposures_keep_making_candidates(self):
        series, rng = self.series({4: 1.8, 13: 1.6, 22: 1.45, 31: 1.3})
        result = self.force(series, rng, [4, 13, 22, 31])
        self.assertEqual((result["state"], result["candidates"]), ("UNDERPOWERED", []))
        self.assertEqual(len(result["vetoed"]), few.MAX_VETO_ROUNDS)


class Power(unittest.TestCase):
    def test_the_smallest_p_matches_what_shuffles_can_give(self):
        null = np.zeros((200, 1000), np.float32)
        p = few.pooled_p(np.full(1000, 9.), null, np.arange(1000.), 400)
        self.assertAlmostEqual(p.min(), few.smallest_p(null, 400, 1000))

    def test_a_field_too_large_for_one_star_to_stand_out_is_underpowered(self):
        series, rng = SharedExposureVeto().series({})
        self.assertEqual(few.search(series, RULES, rng)["state"], "OK")
        few_shuffles = dict(RULES, shuffles=20)
        self.assertEqual(few.search(series, few_shuffles, rng)["state"], "UNDERPOWERED")

    def test_planted_changes_do_not_help_each_other(self):
        quiet = np.linspace(.01, 1, 1000)
        result = dict(rows=np.arange(1020), p=np.r_[quiet, np.full(20, 4e-4)],
                      candidates=[dict(row=i, passed=True, p=4e-4) for i in range(1000, 1020)])
        self.assertTrue((few.benjamini_hochberg(result["p"])[1000:] <= .05).all())
        sizes = {i: 5. for i in range(1000, 1020)}
        self.assertEqual(few.found_alone(result, sizes, RULES), set())
        result["candidates"][0]["p"] = 1e-6
        self.assertEqual(few.found_alone(result, sizes, RULES), {1000})


class LongSeries(unittest.TestCase):
    def test_a_shared_trend_is_removed_and_noise_is_left_alone(self):
        rng = np.random.default_rng(4)
        noise = np.full((600, 120), .004)
        quiet = rng.normal(0, noise)
        usable, bright = np.ones(noise.shape, bool), np.ones(600, bool)
        _same, record = ranking.remove_trends(quiet, noise, usable, bright, rng)
        self.assertEqual([row["used"] for row in record], [False])
        drift = .01*np.sin(np.arange(120)/7)
        cleaned, record = ranking.remove_trends(quiet+rng.normal(1, .5, 600)[:, None]*drift, noise, usable, bright, rng)
        self.assertTrue(record[0]["used"])
        self.assertLess(cleaned.std(), 1.03*quiet.std())

    def test_a_periodic_star_leads_the_ranking(self):
        rng = np.random.default_rng(6)
        times = 61392+np.arange(150)*6*MINUTE
        change = rng.normal(0, .005, (400, 150))
        change[17] += .03*np.sin(2*np.pi*24*(times-times[0])/3)
        ones = np.ones_like(change)
        series = phot.Series(ones, ones, ones, ones, ones > 0, ones, ones, rng.uniform(10, 10.1, 400), rng.uniform(1, 1.1, 400),
                             np.zeros(400, bool), np.full(400, 2.), times, np.array(["F129"]*150), [str(k) for k in range(150)], {})
        rows = ranking.rank(series, change, ones > 0, rng, shuffles=20)
        self.assertEqual(rows[0]["star"]["row"], 17)
        self.assertAlmostEqual(rows[0]["period_h"], 3, delta=.15)

    def test_draws_follow_the_deep_field_pattern(self):
        rng = np.random.default_rng(7)
        hours = np.arange(0, 48, 5/60)
        blocks = np.floor(hours/ranking.BLOCK_H).astype(int)
        for _ in range(20):
            chosen, names = ranking.draw_exposures(hours, blocks, blocks % 2 == 1, rng)
            self.assertEqual(len(set(chosen.tolist())), len(chosen))
            self.assertTrue((blocks[chosen] % 2 == 1).all())
            labels = few.epoch_labels(hours[chosen]/24, names, RULES["epoch_gap_minutes"])
            self.assertEqual(len(np.unique(labels)), 12)
            self.assertTrue(24 <= len(chosen) <= 36)

    def test_planted_signals_are_grouped_by_size(self):
        rows = few.recovered_by_size([(.5, False), (1, True), (1.9, False), (30, True)])
        self.assertEqual([(r['rms_percent'], r['planted'], r['recovered'], r['share']) for r in rows],
                         [('0-1', 1, 0, 0), ('1-2', 2, 1, .5), ('2-4', 0, 0, None), ('4-8', 0, 0, None), ('above 8', 1, 1, 1)])

    def test_methods_are_compared_at_equal_false_alarms(self):
        score = np.array([9., 8, 7, 6, 5, 4, 3])
        ordinary = np.array([True, False, True, False, True, False, True])
        self.assertAlmostEqual(ranking.caught(score, ~ordinary, ordinary, allowed=1), 1/3)
        self.assertAlmostEqual(ranking.caught(score, ~ordinary, ordinary, allowed=2), 2/3)
        self.assertIsNone(ranking.caught(score, ordinary & ~ordinary, ordinary))

    def test_doubtful_stars_are_noted(self):
        ones = np.ones((1, 4))
        series = phot.Series(ones, ones, ones, ones, ones > 0, 12*ones, 2000*ones, np.ones(1), np.ones(1), np.zeros(1, bool),
                             np.array([.2]), np.arange(4.), np.array(["F129"]*4), list("abcd"), {})
        self.assertEqual(ranking.notes(dict(score=10., aperture=2.), series, 0), "aperture disagrees; blend; detector edge")
        series.x[:], series.nearest[:] = 900, 2
        self.assertEqual(ranking.notes(dict(score=10., aperture=8.), series, 0), "")


class Cutting(unittest.TestCase):
    def test_taking_exposures_keeps_columns_aligned(self):
        ones = np.arange(12.).reshape(3, 4)
        series = phot.Series(*[ones.copy() for _ in range(4)], ones > 0, ones, ones, *[np.arange(3.) for _ in range(2)],
                             np.zeros(3, bool), np.arange(3.), np.arange(4.), np.array(list("abcd")), list("wxyz"), {})
        part = series.take(sources=np.array([2, 0]), exposures=np.array([False, True, False, True]))
        np.testing.assert_array_equal(part.flux, [[9, 11], [1, 3]])
        self.assertEqual((part.names, part.filters.tolist(), part.ra.tolist()), (["x", "z"], ["b", "d"], [2, 0]))
        self.assertIsNot(replace(part).flux, series.flux)


if __name__ == "__main__":
    unittest.main()
