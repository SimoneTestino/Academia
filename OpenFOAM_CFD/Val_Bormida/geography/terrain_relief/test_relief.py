"""Small hand-calculated interpolation and topology tests (no network)."""

from pathlib import Path
import tempfile
import unittest

import numpy as np

from mesh import readback, write_mesh
from relief import evaluate, refined, sampled_axis


class DisplayTerrain(unittest.TestCase):
    def test_interpolation_on_two_distinct_faces(self):
        quad = np.array([[0, 40], [80, 0]])
        axis = np.array([0, 1])
        for x, y, z in [
            (0, 0, 0),
            (0.25, 0.25, 30),
            (0.75, 0.75, 30),
            (0.25, 0.75, 70),
            (1, 1, 0),
        ]:
            self.assertEqual(evaluate(quad, axis, axis, x, y), z)

    def test_sampling_preserves_supports_and_boundary(self):
        axis = sampled_axis(612, 100, 5200, 9600)
        fine = refined(axis, 5)
        self.assertTrue(set(axis).issubset(fine))
        self.assertEqual((fine[0], fine[-1]), (0, 611))
        self.assertLessEqual(np.diff(fine).max(), 5)
        self.assertTrue(set(range(52, 97)).issubset(fine))

    def test_two_triangle_file(self):
        with tempfile.TemporaryDirectory() as folder:
            out = Path(folder) / "q.glb"
            grid = np.array([[6, 40], [80, 9]], dtype="<i2")
            axis = np.array([0, 1])
            write_mesh(out, grid, axis, axis, [380000, 4855000, 380100, 4855100], 100)
            result = readback(out, grid, axis, axis, 100)
            self.assertEqual(
                (
                    result["triangles"],
                    result["boundary_edges"],
                    result["boundary_edges_interior"],
                ),
                (2, 4, 0),
            )


if __name__ == "__main__":
    unittest.main()
