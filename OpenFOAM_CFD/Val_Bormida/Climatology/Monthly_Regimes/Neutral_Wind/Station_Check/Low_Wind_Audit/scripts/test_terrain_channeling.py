"""Regression checks for terrain axes, circular wind transport and common support."""

from math import sqrt
import unittest

import numpy as np
from rasterio.io import MemoryFile
from rasterio.transform import from_origin
from terrain_channeling import axis, cfd, component, report, transfer


class WindTest(unittest.TestCase):
    def test_synthetic_north_south_valley_and_convergence(self):
        x = (np.arange(51) - 25) * 100
        heights = np.tile(100 + (x / 1000) ** 2 * 100, (51, 1)).astype("float32")
        with (
            MemoryFile() as f,
            f.open(
                driver="GTiff",
                width=51,
                height=51,
                count=1,
                dtype="float32",
                crs="EPSG:32632",
                transform=from_origin(-2550, 2550, 100, 100),
            ) as ds,
        ):
            ds.write(heights, 1)
            fit = axis(ds, (0, 0), 2000, -0.5)
            self.assertAlmostEqual(fit["true_axis_deg_mod180"], 179.5)
            self.assertAlmostEqual(fit["elevation_fit_rmse_m"], 0, places=3)

    def test_component_wraparound_and_unresolved_bearing(self):
        self.assertAlmostEqual(component(2, 315, 0)[0], sqrt(2))
        self.assertEqual(component(2, 181, 0)[1], 180)
        self.assertIsNone(component(3, None, 30))
        self.assertEqual(component(0.3, None, 30), (0.3, None))

    def test_terrain_transfer_at_reference_and_across_north(self):
        self.assertEqual(transfer((3, 355), (2, 350), (4, 10)), (6, 15))
        self.assertEqual(transfer((0.2, None), (2, 350), (4, 10)), (0.4, None))
        f = {"boundary": [2, 350], "U_sha256": "a", "at_site": {"Dego": [1, 10]}}
        mag, bearing = cfd(4, 355, [f, f], "Dego")
        self.assertAlmostEqual(mag, 2)
        self.assertAlmostEqual(bearing, 15)
        self.assertIsNone(cfd(4, 70, [f], "Dego"))

    def test_same_hours_for_direction(self):
        rows = [
            (0, (1, 1), {"a": (1, 359), "b": (0.1, 50)}),
            (1, (1, 1), {"a": (1, 359), "b": (1, 3)}),
        ]
        self.assertEqual(
            report(rows)["identical_moving_direction_mae_deg"], {"a": 2, "b": 2}
        )
        self.assertEqual(report(rows)["identical_moving_hours"], 1)


if __name__ == "__main__":
    unittest.main()
