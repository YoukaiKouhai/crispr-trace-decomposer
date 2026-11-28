"""Numeric regression checks; runnable with unittest or pytest."""
import unittest

import numpy as np

from core.simulator import benchmark_fixture, simulate_fixture


class SimulatorTests(unittest.TestCase):
    def test_reconstruction_reproduces_reported_r2(self):
        result, _ = benchmark_fixture()
        fit = result["reconstruction"]
        observed, fitted = np.asarray(fit["observed"]), np.asarray(fit["fitted"])
        self.assertEqual(observed.shape, (4, len(fit["x"])))
        self.assertEqual(observed.shape, fitted.shape)
        self.assertEqual([fit["x"][0], fit["x"][-1]], result["window"])
        self.assertAlmostEqual(1 - np.sum((observed - fitted)**2) /
                               np.sum((observed - observed.mean())**2), result["r2"])

    def test_scan_sampling_and_seed(self):
        first = simulate_fixture()
        repeat = simulate_fixture()
        np.testing.assert_array_equal(first.mixed.scans, repeat.mixed.scans)
        np.testing.assert_array_equal(first.mixed.peaks, first.mixed.scans[first.mixed.locations])
        self.assertFalse(np.array_equal(first.mixed.scans, simulate_fixture(43).mixed.scans))

    def test_recovery_including_absent_classes(self):
        for seed in (42, 43, 44):
            with self.subTest(seed=seed):
                result, scores = benchmark_fixture(seed)
                error = [row["percent"] - scores["truth"].get(row["size"], 0.)
                         for row in result["spectrum"]]
                self.assertEqual(len(error), 11)
                self.assertAlmostEqual(scores["mae"], np.mean(np.abs(error)))
                self.assertAlmostEqual(scores["rmse"], np.sqrt(np.mean(np.square(error))))
                self.assertLess(max(np.abs(error)), 1.5)
