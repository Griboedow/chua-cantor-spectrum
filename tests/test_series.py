"""Finite checks for the random series, independent of the dimension proof."""

from fractions import Fraction
from itertools import product
from math import floor, isqrt, sqrt
import unittest

import numpy as np

from src.audit import B
from src.series import make_series, resonant_indices, v


class SeriesTests(unittest.TestCase):
    def test_exact_grid_cells(self):
        # At n=2 both one-digit prefixes are exactly at half-steps.
        # The positive tail puts them strictly on the upper side.
        self.assertEqual(resonant_indices(2), (-7, -5))
        self.assertEqual(resonant_indices(3), (-14, -13, -10, -9))
        # At n=47 the first marker beyond the rounding bit is at bit 75,
        # invisible to a binary64 slope. Ties-to-even gives the wrong cell.
        integer = 2**47 + 2**44 + 2**35 + 2**20
        self.assertEqual(resonant_indices(47)[-1], -(integer + 1))
        # Brute-force longer prefixes with rational arithmetic, independently
        # of the bit shifts in resonant_indices. The next markers occur at
        # j=4,9,16. A truncated string can understate a true near-half slope.
        for n in (2, 3, 4, 5, 6, 10, 11, 12, 13, 23, 24, 25, 26, 27):
            depth = n // 3 + 3
            base = 1 + sum(Fraction(1, 8**j) for j in range(1, depth + 1)
                           if isqrt(j)**2 == j)
            expected = set()
            for bits in product((0, 1), repeat=depth):
                slope = base + sum(Fraction(4 * e, 8**j)
                                   for j, e in enumerate(bits, 1))
                expected.add(-floor(2**n * slope + Fraction(1, 2)))
            self.assertEqual(resonant_indices(n), tuple(sorted(expected)))

    def test_transfer(self):
        xi = np.array([[-7.5, -0.02, 0.0], [1e-6, 2.5, 72.0]])
        expected = np.array([np.linalg.solve(1j * w * np.eye(3) - B, [0, 0, 1])
                             for w in xi.flat]).reshape(2, 3, 3)
        np.testing.assert_allclose(v(xi), expected, atol=1e-14)
        np.testing.assert_allclose(v(0), [1.25, 1.0, -0.25])

    def test_seed_and_prefix(self):
        short = make_series(5, seed=123)
        again = make_series(5, seed=123)
        other = make_series(5, seed=124)
        long = make_series(9, seed=123, low_modes=12)
        np.testing.assert_array_equal(short.coefficients, again.coefficients)
        self.assertFalse(np.array_equal(short.coefficients, other.coefficients))
        keep = (long.m2 <= 2**5) & ((long.m2 > 0) | (long.m1 <= 5))
        for field in ('m1', 'm2', 'coefficients'):
            np.testing.assert_array_equal(getattr(short, field), getattr(long, field)[keep])

    def test_labelled_coefficients(self):
        s = make_series(7, seed=901, low_modes=4, scale=1)
        self.assertEqual((s.m1[0], s.m2[0], s.coefficients[0]), (0, 1, 1))
        np.testing.assert_array_equal(s.m1[s.m2 == 0], np.arange(1, 5))
        # Independent scalar draws in manuscript order, including two
        # different variables at (m1,m2)=(-11,8).
        for n in [0, *range(2, 8)]:
            stream = np.random.SeedSequence(901, spawn_key=(n,))
            rng = np.random.Generator(np.random.PCG64(stream))
            q = 2**n if n else 0
            indices = resonant_indices(n) if n else [0]
            block = q ** (-2/3) / (n * sqrt(len(indices))) if n else 1
            expected = []
            for p in indices:
                for k in range(1, (n or 4) + 1):
                    z = complex(rng.uniform(-1, 1), rng.uniform(-1, 1))
                    expected.append((p + k, block * 2**(-k) * z))
            m, c = zip(*expected)
            np.testing.assert_array_equal(s.m1[s.m2 == q], m)
            np.testing.assert_allclose(s.coefficients[s.m2 == q], c, rtol=1e-14)
        duplicate = s.coefficients[(s.m1 == -11) & (s.m2 == 8)]
        self.assertEqual(len(duplicate), 2)
        self.assertNotEqual(*duplicate)

    def test_steady_equation(self):
        s = make_series(8, seed=71)
        a = np.linspace(-1, 2, 9)[:, None]
        b = np.linspace(0, 4, 5)
        f = s.forcing(a, b)
        self.assertEqual(f.shape, (9, 5))
        for slope in (1.125244140625, np.sqrt(2), -0.5):
            state = s.response(a, b, slope)
            self.assertEqual(state.shape, (9, 5, 3))
            rhs = state @ B.T
            rhs[..., 2] += f
            h = 1e-6
            plus = s.response(a + h, b + slope * h, slope)
            minus = s.response(a - h, b - slope * h, slope)
            np.testing.assert_allclose((plus - minus) / (2 * h), rhs,
                                       atol=5e-10, rtol=0)
            np.testing.assert_allclose(state[0, 0], s.response(-1, 0, slope))

    def test_scale_and_bound(self):
        s = make_series(12, seed=1)
        unscaled = make_series(12, seed=1, scale=1)
        self.assertLess(s.x_bound, 0.323)
        self.assertLessEqual(1.25 * np.sum(np.abs(s.coefficients)), s.x_bound)
        self.assertAlmostEqual(s.forcing(0, 1), unscaled.forcing(0, 1) / 16)
        np.testing.assert_allclose(s.response(0, 1, 1.3),
                                   unscaled.response(0, 1, 1.3) / 16)


if __name__ == "__main__":
    unittest.main()
