"""Numerical cross-checks for the stationary Example 3 experiment."""

import io
from pathlib import Path
import unittest

import numpy as np

from src.audit import box_counts, response_blocks, write_table


class AuditTests(unittest.TestCase):
    def test_invariance_equation(self):
        # With one term the support fits strictly below the Nyquist frequency.
        # Differentiate the sampled solution spectrally and compare with the
        # original differential equation, using the product form of the input.
        n = 23
        u = np.concatenate(list(response_blocks(n, 1, block_rows=7)))
        phi = (1 + np.sqrt(5)) / 2
        k = np.fft.fftfreq(n, d=1 / n)
        omega = k[:, None] + phi * k[None, :]
        axes = (0, 1)
        du = np.fft.ifft2(1j * omega[..., None] * np.fft.fft2(u, axes=axes), axes=axes)

        theta = 2 * np.pi * np.arange(n) / n
        a, b = theta[:, None], theta[None, :]
        c = 10 ** (-2 / 3) / 7
        x, y, z = np.moveaxis(u, -1, 0)
        rhs = np.stack([
            -1.12 * x + 1.4 * y,
            x - y + z + c * np.cos(10 * a) + np.cos(b) / 25,
            -2.2 * y - 4.8 * z + c * np.cos(10 * b) * np.sin(a),
        ], axis=-1)
        np.testing.assert_allclose(du, rhs, atol=1e-14, rtol=0)

    def test_grid_refinement_preserves_common_phases(self):
        # At high modes the sampled phase wraps around both grids. The
        # underlying physical frequency must still agree at coincident nodes.
        coarse = np.concatenate(list(response_blocks(13, 10)))
        fine = np.concatenate(list(response_blocks(39, 10)))
        np.testing.assert_allclose(coarse, fine[::3, ::3], atol=1e-14, rtol=0)

    def test_occupied_cells_without_integer_packing(self):
        n = 71
        points = np.concatenate(list(response_blocks(n, 3))).reshape(-1, 3)
        expected = []
        for offset in (0, 0.5):
            row = []
            for level in range(10, 15):
                cells = np.floor(25 * points / 2 ** (-level / 2) + offset)
                row.append(len(set(map(tuple, cells))))
            expected.append(row)
        self.assertEqual(box_counts(n, 3), expected)

    def test_full_phase_grid_reproduces_csv(self):
        reference = Path(__file__).resolve().parents[1] / "data" / "example3.csv"
        stream = io.StringIO()
        write_table(stream)
        self.assertEqual(stream.getvalue(), reference.read_text(encoding="utf-8"))

    def test_invalid_parameters(self):
        for args in [(0, 3, 1), (10, -1, 1), (10, 2, 0)]:
            with self.subTest(args=args), self.assertRaises(ValueError):
                next(response_blocks(*args))


if __name__ == "__main__":
    unittest.main()
