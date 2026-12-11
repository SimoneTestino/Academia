"""Analytical checks of signed face flux and row-major column order."""

import tempfile
import unittest
from pathlib import Path
import numpy as np
from diagnostics import boundary_flux, face_totals, radial_inventory, raster


class BalanceTests(unittest.TestCase):
    def test_native_signed_face_flux(self):
        counts = {"left": 1, "right": 2, "ground": 2}
        patches = "left {value uniform -3;} right {value nonuniform List<scalar> 2(1 2);} ground {value uniform 0;}"
        phi = "boundaryField {" + patches + "}"
        scalar = "boundaryField {left {value uniform 1;} right {type zeroGradient;} ground {type zeroGradient;}}"
        result = boundary_flux(phi, scalar, counts, {"right": np.array([4, 1])})
        self.assertEqual(result["fluid_relative_net_outflow"], 0)
        self.assertEqual(result["scalar_net_outward_advection_source_units"], 3)
        with tempfile.TemporaryDirectory() as name:
            path = Path(name) / "tracerFlux"
            path.write_text(
                "dimensions [0 0 0 0 0 0 0]; boundaryField {"
                + patches.replace("uniform -3", "uniform -2")
                + "}"
            )
            self.assertEqual(sum(face_totals(path, counts).values()), 1)

    def test_columns_and_inventory(self):
        xyz = np.array(
            [
                [750, 750, 50],
                [250, 750, 50],
                [250, 250, 10],
                [750, 250, 10],
                [750, 750, 10],
                [250, 250, 50],
                [250, 750, 10],
                [750, 250, 50],
            ]
        )
        volumes = np.array([2, 2, 4, 4, 4, 2, 4, 2])
        field = np.array([4, 3, 1, 2, 4, 1, 3, 2])
        col = raster(xyz, volumes, field, n=2, layers=2, edge_m=500)
        np.testing.assert_allclose(col * 500**2, [6, 12, 18, 24])
        src = np.zeros(8)
        src[0] = 1
        self.assertAlmostEqual(
            sum(
                row["fraction_of_domain_inventory"]
                for row in radial_inventory(xyz, xyz[0, :2], volumes, field)
            ),
            1,
        )
        with self.assertRaises(ValueError):
            raster(xyz[1:], volumes[1:], field[1:], n=2, layers=2, edge_m=500)


if __name__ == "__main__":
    unittest.main()
