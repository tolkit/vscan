"""The spike-in curve, the fit, and the depth arithmetic it feeds."""

from __future__ import annotations

import io
import os
import tempfile
import unittest

from vscan_classify.lod import (
    DepthPlan,
    HillFit,
    SpikeInPoint,
    fit_hill,
    limit_of_detection,
    plan_depth,
    read_spike_ins,
    write_results,
)


def hill_points(k: float, h: float, abundances, n: int = 2000):
    """Noise-free points from a known curve, for checking the fit recovers it."""
    points = []
    for abundance in abundances:
        recall = abundance**h / (k**h + abundance**h)
        points.append(SpikeInPoint(abundance, n, round(recall * n)))
    return points


class TestReadSpikeIns(unittest.TestCase):
    def test_replicates_at_one_abundance_are_pooled(self):
        tsv = (
            "abundance_molecules_per_gb\tn_spiked\tn_recovered\treplicate\n"
            "10\t100\t20\t1\n"
            "10\t100\t30\t2\n"
            "100\t100\t95\t1\n"
        )
        points = read_spike_ins(io.StringIO(tsv))
        self.assertEqual(len(points), 2)
        self.assertEqual(points[0].abundance, 10.0)
        self.assertEqual(points[0].n_spiked, 200)
        self.assertEqual(points[0].n_recovered, 50)
        self.assertEqual(points[0].n_replicates, 2)
        self.assertAlmostEqual(points[0].recall, 0.25)

    def test_points_come_back_in_abundance_order(self):
        tsv = (
            "abundance_molecules_per_gb\tn_spiked\tn_recovered\n"
            "1000\t10\t10\n5\t10\t0\n50\t10\t5\n"
        )
        points = read_spike_ins(io.StringIO(tsv))
        self.assertEqual([p.abundance for p in points], [5.0, 50.0, 1000.0])

    def test_recovering_more_than_was_spiked_is_refused(self):
        tsv = "abundance_molecules_per_gb\tn_spiked\tn_recovered\n10\t5\t6\n"
        with self.assertRaises(ValueError):
            read_spike_ins(io.StringIO(tsv))

    def test_a_short_abundance_column_name_is_accepted(self):
        tsv = "abundance\tn_spiked\tn_recovered\n10\t10\t5\n"
        self.assertEqual(read_spike_ins(io.StringIO(tsv))[0].abundance, 10.0)


class TestWilsonInterval(unittest.TestCase):
    def test_the_interval_stays_inside_zero_and_one_at_the_extremes(self):
        for recovered in (0, 50):
            low, high = SpikeInPoint(10.0, 50, recovered).wilson_interval()
            self.assertGreaterEqual(low, 0.0)
            self.assertLessEqual(high, 1.0)
            self.assertLess(low, high, "the interval is never empty")

    def test_more_observations_narrow_the_interval(self):
        thin_low, thin_high = SpikeInPoint(10.0, 10, 5).wilson_interval()
        thick_low, thick_high = SpikeInPoint(10.0, 1000, 500).wilson_interval()
        self.assertLess(thick_high - thick_low, thin_high - thin_low)

    def test_an_empty_point_has_no_interval(self):
        self.assertEqual(SpikeInPoint(10.0, 0, 0).wilson_interval(), (None, None))
        self.assertIsNone(SpikeInPoint(10.0, 0, 0).recall)


class TestHillFit(unittest.TestCase):
    def test_the_fit_recovers_a_known_curve(self):
        points = hill_points(100.0, 2.0, [1, 3, 10, 30, 100, 300, 1000, 3000])
        fit = fit_hill(points)
        self.assertIsNotNone(fit)
        self.assertAlmostEqual(fit.k, 100.0, delta=5.0)
        self.assertAlmostEqual(fit.h, 2.0, delta=0.2)
        self.assertLess(fit.sse, 1.0)

    def test_a_steep_curve_is_recovered_too(self):
        points = hill_points(50.0, 5.0, [1, 5, 20, 40, 50, 60, 100, 500])
        fit = fit_hill(points)
        self.assertAlmostEqual(fit.k, 50.0, delta=5.0)
        self.assertGreater(fit.h, 3.0)

    def test_the_curve_is_monotonic_and_bounded(self):
        fit = HillFit(k=100.0, h=2.0, sse=0.0, n_points=8)
        values = [fit.recall(a) for a in (0, 1, 10, 100, 1000, 10_000)]
        self.assertEqual(values[0], 0.0)
        self.assertEqual(values, sorted(values))
        self.assertLess(values[-1], 1.0)
        self.assertAlmostEqual(fit.recall(100.0), 0.5)

    def test_inverting_the_curve_round_trips(self):
        fit = HillFit(k=100.0, h=2.0, sse=0.0, n_points=8)
        for recall in (0.1, 0.5, 0.95):
            abundance = fit.abundance_for(recall)
            self.assertAlmostEqual(fit.recall(abundance), recall, places=6)

    def test_impossible_recalls_cannot_be_inverted(self):
        fit = HillFit(k=100.0, h=2.0, sse=0.0, n_points=8)
        self.assertIsNone(fit.abundance_for(0.0))
        self.assertIsNone(fit.abundance_for(1.0))

    def test_too_few_points_is_no_fit_rather_than_a_bad_one(self):
        self.assertIsNone(fit_hill(hill_points(100.0, 2.0, [1, 100])))
        self.assertIsNone(fit_hill([]))


class TestLimitOfDetection(unittest.TestCase):
    def test_the_empirical_limit_is_the_lowest_tested_abundance_that_passes(self):
        points = [
            SpikeInPoint(10.0, 100, 10),
            SpikeInPoint(100.0, 100, 80),
            SpikeInPoint(1000.0, 100, 96),
            SpikeInPoint(10_000.0, 100, 100),
        ]
        result = limit_of_detection(points, target_recall=0.95)
        self.assertEqual(result.lod_empirical, 1000.0)

    def test_the_fitted_limit_sits_near_the_empirical_one(self):
        points = hill_points(100.0, 3.0, [1, 10, 30, 100, 300, 1000, 3000])
        result = limit_of_detection(points, target_recall=0.95)
        self.assertIsNotNone(result.lod_fitted)
        self.assertGreater(result.lod_fitted, 100.0)
        self.assertFalse(result.extrapolated)
        self.assertAlmostEqual(result.lod50, 100.0, delta=6.0)

    def test_a_limit_beyond_the_tested_range_is_flagged_as_extrapolated(self):
        # Recall never gets near the target, so any limit is a guess.
        points = [
            SpikeInPoint(1.0, 200, 2),
            SpikeInPoint(10.0, 200, 20),
            SpikeInPoint(100.0, 200, 60),
        ]
        result = limit_of_detection(points, target_recall=0.95)
        self.assertTrue(result.extrapolated)
        self.assertIsNone(result.lod_empirical, "nothing tested reached the target")

    def test_the_summary_carries_the_spike_in_caveat(self):
        result = limit_of_detection(hill_points(100.0, 2.0, [10, 100, 1000]))
        summary = result.summary()
        self.assertIn("optimistic", summary["caveat"])
        self.assertEqual(summary["target_recall"], 0.95)
        self.assertEqual(summary["n_abundance_points"], 3)

    def test_no_points_is_handled_rather_than_crashing(self):
        result = limit_of_detection([])
        self.assertIsNone(result.lod_fitted)
        self.assertIsNone(result.lod_empirical)
        self.assertEqual(result.curve_rows(), [])

    def test_curve_rows_carry_the_interval_and_the_fit(self):
        result = limit_of_detection(hill_points(100.0, 2.0, [10, 100, 1000]))
        rows = result.curve_rows()
        self.assertEqual(len(rows), 3)
        for row in rows:
            self.assertTrue(row["ci_low"])
            self.assertTrue(row["ci_high"])
            self.assertTrue(row["fitted_recall"])


class TestDepthPlan(unittest.TestCase):
    def test_a_lower_expected_abundance_demands_more_depth(self):
        plans = plan_depth(
            lod_molecules_per_gb=1000.0,
            pilot_depth_gb=30.0,
            expected_abundances=[1000.0, 100.0, 10.0],
        )
        depths = [plan.required_depth_gb for plan in plans]
        # At the limit itself the pilot depth suffices; ten times rarer needs
        # ten times the depth.
        self.assertAlmostEqual(depths[0], 30.0)
        self.assertAlmostEqual(depths[1], 300.0)
        self.assertAlmostEqual(depths[2], 3000.0)

    def test_the_budget_turns_depth_into_a_sample_count(self):
        plan = DepthPlan(
            expected_abundance=100.0,
            required_depth_gb=20.0,
            cost_per_gb=25.0,
            budget=8900.0,
        )
        self.assertAlmostEqual(plan.cost_per_sample, 500.0)
        self.assertEqual(plan.n_samples, 17)

    def test_without_a_price_there_is_no_sample_count(self):
        plan = DepthPlan(expected_abundance=100.0, required_depth_gb=20.0)
        self.assertIsNone(plan.cost_per_sample)
        self.assertIsNone(plan.n_samples)

    def test_nonsense_inputs_are_refused(self):
        with self.assertRaises(ValueError):
            plan_depth(0.0, 30.0, [100.0])
        with self.assertRaises(ValueError):
            plan_depth(1000.0, 0.0, [100.0])
        with self.assertRaises(ValueError):
            plan_depth(1000.0, 30.0, [0.0])

    def test_the_plan_row_is_complete(self):
        row = DepthPlan(100.0, 20.0, cost_per_gb=25.0, budget=8900.0).to_row()
        self.assertEqual(row["required_depth_gb"], "20")
        self.assertEqual(row["n_samples"], "17")


class TestOutput(unittest.TestCase):
    def test_the_curve_summary_and_plan_are_written(self):
        result = limit_of_detection(
            hill_points(100.0, 3.0, [1, 10, 100, 1000]),
            target_recall=0.95,
            pilot_depth_gb=30.0,
        )
        plans = plan_depth(result.lod_fitted, 30.0, [50.0], cost_per_gb=25.0, budget=8900.0)
        with tempfile.TemporaryDirectory() as directory:
            written = write_results(directory, result, plans)
            for name in ("lod_curve", "lod_summary", "depth_plan"):
                self.assertTrue(os.path.exists(written[name]), name)
            with open(written["lod_curve"], encoding="utf-8") as handle:
                header = handle.readline().strip().split("\t")
            self.assertIn("abundance_molecules_per_gb", header)
            self.assertIn("fitted_recall", header)


if __name__ == "__main__":
    unittest.main()
