"""Known-path tests of the camera transform, optical-depth integral and solid occlusion."""

import unittest
import numpy as np
from crosswind_volume import integrate


class Projection(unittest.TestCase):
    def setUp(self):
        self.camera = dict(
            origin_camera=[0, -10, 60],
            target=[0, 0, 60],
            forward=[0, 1, 0],
            up=[0, 0, 1],
            right=[1, 0, 0],
            width_px=41,
            height_px=41,
            width_m=4,
            stack_lip_uv=[0.5, 0.5],
        )
        self.axes = [np.linspace(-1, 1, 3), np.linspace(-1, 1, 3), np.linspace(59, 61, 3)]
        self.c = np.ones((3, 3, 3))

    def transmission(self, depth):
        screen_grid = np.arange(41)
        occluder = dict(x=screen_grid, y=screen_grid, depth=np.full((41, 41), depth))
        alpha, _ = integrate(
            self.axes, self.c, self.camera, occluder, cutoff=0.1, azimuth=90, step=0.37, gain=0.7
        )
        return alpha

    def test_known_slab(self):
        alpha = self.transmission(100.0)
        self.assertAlmostEqual(alpha[20, 20], 1 - np.exp(-0.7 * 0.9 * 2), places=6)
        self.assertEqual(alpha[0, 0], 0)

    def test_depth_through_slab(self):
        alpha = self.transmission(10.3)
        self.assertAlmostEqual(alpha[20, 20], 1 - np.exp(-0.7 * 0.9 * 1.3), places=6)

    def test_fully_occluded_slab(self):
        self.assertEqual(self.transmission(8.1).max(), 0)


class TerrainCoordinates(unittest.TestCase):
    def test_interpolation_uses_physical_elevation(self):
        import tempfile
        from pathlib import Path
        from physical_field import cartesian_field

        original_z = np.arange(6.0)
        physical_z = np.broadcast_to(original_z[:, None, None], (6, 2, 2)).copy()
        physical_z[:, 1, 1] = [1.0, 1.8, 2.6, 3.4, 4.2, 5.0]
        scalar = physical_z / 10
        solid = np.zeros_like(scalar, dtype=bool)
        solid[2:4, 0, 0] = True
        with tempfile.TemporaryDirectory() as tmp:
            case = Path(tmp) / "columns.npz"
            np.savez(
                case,
                x_m=[0.0, 1.0],
                y_m=[0.0, 1.0],
                z_m=original_z,
                C=scalar,
                solid=solid,
                z_physical_m=physical_z,
            )
            _, fixed_z = cartesian_field(case)
        self.assertTrue(np.isnan(fixed_z[0, 1, 1]))
        self.assertAlmostEqual(fixed_z[3, 1, 1], 0.3)
        self.assertTrue(np.isnan(fixed_z[2:4, 0, 0]).all())


if __name__ == "__main__":
    unittest.main()
