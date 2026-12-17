"""Checks against an independent assignment problem and manufactured wind windows."""

from datetime import datetime
import unittest

import numpy as np
from scipy.optimize import linear_sum_assignment

from matching import BASE, CLOCK, circular_cost, control, reference, table


class AxisComparison(unittest.TestCase):
    def test_distance(self):
        points = np.eye(8)
        for i in range(8):
            for j in range(8):
                direct = abs(i - j)
                arc = min(direct, 8 - direct)
                self.assertEqual(circular_cost(5 * points[i], points[j]), arc * 22.5)

    def test_assignment(self):
        rng = np.random.default_rng(11611)
        for n in (2, 8, 24, 43):
            for _ in range(25):
                p, q = rng.integers(0, 8, size=(2, n))
                a, b = (np.bincount(v, minlength=8) for v in (p, q))
                distances = np.abs(p[:, None] - q[None, :])
                costs = 22.5 * np.minimum(8 - distances, distances)
                match = linear_sum_assignment(costs)
                optimal = costs[match].mean()
                for r in range(8):
                    self.assertAlmostEqual(
                        circular_cost(np.roll(a, r), np.roll(b, r)), optimal
                    )
                self.assertAlmostEqual(circular_cost(b, a), optimal)

    def test_bad_bins(self):
        for arr in (
            np.zeros(8),
            np.full(8, np.nan),
            np.full(8, np.inf),
            [-1] * 8,
            np.arange(7),
        ):
            with self.assertRaises(ValueError):
                circular_cost(np.ones(8), arr)

    def test_opposites(self):
        observations = np.arange(108).reshape(18, 6)
        weights = observations[:16].sum(0)
        axis, _ = table({BASE: (None, observations, weights)}, BASE)
        reversed_rows = observations.copy()
        reversed_rows[:16] = np.roll(observations[:16], 8, axis=0)
        other, _ = table({BASE: (None, reversed_rows, weights)}, BASE)
        self.assertEqual(circular_cost(axis, other), 0.0)

    def test_reference(self):
        speeds = np.zeros(24)
        speeds[6:14] = [4, 5, 11, 7, 23, 27, 51, 2]
        directions = np.zeros(24)
        directions[6:14] = [10, 180, 360, 45, 225, 0, 359, 9]

        def obs(clock="standard"):
            return reference(speeds, directions, BASE, CLOCK[clock])

        axis, lower, upper, n = obs()
        self.assertEqual(n, 5)
        np.testing.assert_array_equal(axis, np.array([2, 0, 2, 0, 0, 0, 0, 1]) / 5)
        self.assertEqual((lower, upper), (2 / 8, 3 / 8))
        self.assertEqual(obs("inclusive")[2], 3 / 9)
        speeds[6] = -1
        self.assertIsNone(obs())
        self.assertIsNotNone(obs("late"))
        speeds[6] = 0
        directions[6:10] = 0
        self.assertIsNone(obs())
        self.assertIsNone(reference(speeds, directions[:10], BASE, CLOCK["standard"]))

    def test_calendar(self):
        days = [datetime(y, 9, d) for y in (2021, 2022) for d in [7, 6, 8]]
        mirror, peers = control(days[4], days)
        self.assertEqual(mirror, days[1])
        self.assertEqual(peers, (days[3], days[5]))
        self.assertRaises(ValueError, control, days[4], days[:-1])


if __name__ == "__main__":
    unittest.main()
