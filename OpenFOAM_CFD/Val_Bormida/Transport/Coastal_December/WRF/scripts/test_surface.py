"""Run with python -m unittest test_surface from the WRF scripts folder."""

import unittest

import numpy as np
from scipy.interpolate import RegularGridInterpolator

from surface_verification import eligible_donors, intervening_relief, scores


class TestSurface(unittest.TestCase):
    def test_geographical_buffer_inclusive(self):
        names = ["ME00338", "ME00200", "ME00045", "near", "far"]
        xy = np.array([[0, 0], [0, 9000], [25000, 0], [1000, 0], [5000, 14000]])
        mask = eligible_donors(names, xy)
        self.assertFalse(mask[:, :4].any())
        self.assertTrue(mask[:3, 4].all())
        self.assertFalse(np.diag(mask).any())

    def test_crest(self):
        points = np.array([[0, 0], [2000, 0], [1000, 0]])
        f = RegularGridInterpolator(
            ([0, 1000], [0, 1000, 2000]), [[100, 360, 120], [100, 360, 120]]
        )
        h = intervening_relief(points, f)
        self.assertEqual(h[0, 1], 240)
        self.assertEqual(h[0, 2], 0)
        np.testing.assert_array_equal(h, h.T)

    def test_direction_wrap_calms_and_missing(self):
        # 0.1 m/s hits the first calm, misses the second, one false alarm.
        obs = np.tile(np.nan, 96)
        obs[:4] = [0.0, 0.3, 1.0, 2.0]
        angle = np.full(96, 1.0)
        s = np.ones(96)
        s[:4] = [0.1, 1.0, 0.1, 2.0]
        v = -1j * s * np.exp(-1j * np.deg2rad(359.0))
        out = scores(obs, angle, np.stack([v, v]), np.arange(96) == 3)
        self.assertEqual(out["hours"], 4)
        self.assertEqual(out["calm_hits"], 1)
        self.assertEqual(out["missed_calms"], 1)
        self.assertEqual(out["false_calms"], 1)
        self.assertAlmostEqual(out["nmae"], 1.7 / 3.3)
        self.assertAlmostEqual(out["direction_mae_deg"], 2.0)

    def test_calm_denominator(self):
        x = np.zeros(96)
        out = scores(x, x, np.zeros((2, 96), complex), x > 0)
        self.assertIsNone(out["nmae"])
        self.assertIsNone(out["direction_mae_deg"])


if __name__ == "__main__":
    unittest.main()
