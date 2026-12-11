"""Checks on hourly support and wind from/to conversions in the archive comparison."""

import unittest
from arome_wind import innovation, interval_mean, polar, vec


class ArchiveWindTest(unittest.TestCase):
    def test_from_north_across_zero(self):
        speed, angle = interval_mean((1, 359), (1, 1))
        self.assertAlmostEqual(speed, 1)
        self.assertLess(min(angle, 360 - angle), 1e-8)
        self.assertAlmostEqual(vec((2, 90)).real, -2)

    def test_reversal_has_scalar_speed_and_no_bearing(self):
        self.assertEqual(interval_mean((3, 0), (3, 180)), (3, None))
        self.assertIsNone(interval_mean((3, 0), None))
        self.assertEqual(polar(0j), (0, None))

    def test_identical_background_and_calm_handling(self):
        self.assertEqual(innovation((2, 180), (3, 180), (3, 180)), (2, 180))
        self.assertIsNone(innovation((0.1, None), (3, 0), (2, 180)))
        updated = innovation((0, None), (3, 180), (3, 180))
        self.assertEqual(updated, (0, None))


if __name__ == "__main__":
    unittest.main()
