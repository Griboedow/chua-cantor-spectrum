"""Finite exact checks of the slope coding in Sections 9.2 and 10.5."""

from fractions import Fraction as F
from itertools import product
from math import floor
import unittest

from src.spectrum import CantorSpectrum, radical_inverse, slope_interval


class SpectrumTests(unittest.TestCase):
    def setUp(self):
        self.s = CantorSpectrum()

    def test_dimension_table_and_endpoints(self):
        for t, x in [(F(5, 2), 0), (F(23, 10), F(8, 39)),
                     (F(21, 10), F(16, 33)), (2, F(2, 3))]:
            self.assertEqual(self.s.fiber(t), x)
            self.assertEqual(self.s.dimension(x), t)
        s = CantorSpectrum(F(3, 5))
        self.assertEqual(s.c, F(4, 5))
        self.assertEqual(s.dimension(0), F(8, 3))
        self.assertEqual(s.fiber(2), F(4, 5))

    def test_radical_inverse(self):
        self.assertEqual([radical_inverse(n) for n in range(1, 8)],
                         [F(i, 8) for i in (4, 2, 6, 1, 5, 3, 7)])
        for m in range(1, 9):
            count = 1 << m
            # One visit to each dyadic cell per full period of n modulo 2**m.
            for start in [1, count + 1]:
                cells = [floor(count * radical_inverse(n))
                         for n in range(start, start + count)]
                self.assertEqual(sorted(cells), list(range(count)))

    def test_first_two_blocks_exhaustively(self):
        # Positions 1..12 are 10zf, three ordinary digits, then 100zf.
        # Check all words against the directly computed control interval.
        expected = {}
        for z1, f1, a5, a6, a7, z2, f2 in product([0, 1], repeat=7):
            word = f"10{z1}{f1}{a5}{a6}{a7}100{z2}{f2}"
            u = F(2*z1 + z2, 6)
            lo = max(u, a5*F(5, 8), a6*F(3, 8), a7*F(7, 8))
            hi = u + F(1, 6)
            if lo <= hi:
                expected[word] = (lo, hi)
        self.assertEqual(list(self.s.prefixes(12)), sorted(expected))
        for value in range(1 << 12):
            word = f"{value:012b}"
            self.assertEqual(self.s.interval(word), expected.get(word))
        for y in [0, F(1, 3), F(3, 8), F(5, 8), self.s.c]:
            exact = sorted(w for w, (a, b) in expected.items() if a <= y <= b)
            union = sorted(w for w, (a, b) in expected.items() if a <= y)
            self.assertEqual(list(self.s.prefixes(12, y)), exact)
            self.assertEqual(list(self.s.prefixes(12, y, at_most=True)), union)

    def test_closed_threshold_and_dyadic_control(self):
        word = "101001"
        self.assertEqual(self.s.interval(word), (F(3, 8), F(2, 3)))
        self.assertTrue(self.s.feasible(word, F(3, 8)))
        self.assertFalse(self.s.feasible(word, F(3, 8) - F(1, 2**150), at_most=True))
        self.assertFalse(self.s.feasible("100001"))
        # x/c=1/2 has two representations. Prefix 100 forces the second.
        for prefix, controls in [("", "10000000"), ("100", "01111111")]:
            bits = self.s.complete(prefix, 600, F(1, 3))
            self.assertEqual("".join(bits[k**3+k] for k in range(1, 9)), controls)
            self.assertTrue(self.s.feasible(bits, F(1, 3)))

    def test_representative_and_binary_bounds(self):
        for word in self.s.prefixes(16, F(7, 12), at_most=True):
            left, _ = self.s.interval(word)
            extension = self.s.complete(word, 100, F(7, 12), at_most=True)
            self.assertTrue(extension.startswith(word))
            self.assertTrue(self.s.feasible(extension, left))
            self.assertEqual(self.s.complete(extension, 200),
                             self.s.complete(word, 200, left))
            a, b = slope_interval(word)
            u, v = slope_interval(extension)
            self.assertLessEqual(a, u)
            self.assertLessEqual(v, b)
            self.assertEqual(v-u, F(1, 2**100))
        self.assertEqual(list(self.s.prefixes(0, 0)), [""])
        self.assertEqual(slope_interval(""), (1, 2))

    def test_zero_dimensional_fiber_still_branches(self):
        for k in range(1, 7):
            n = k**3 + k + 2
            words = list(self.s.prefixes(n, 0))
            self.assertEqual(len(words), 1 << k)
            self.assertTrue(all(w[k**3-1:-1] == "1" + "0"*(k+1) for w in words))
        bits = self.s.complete("", 2000, 0)
        self.assertEqual(next(self.s.prefixes(2000, 0)), bits)
        self.assertEqual({i for i, d in enumerate(bits, 1) if d == "1"},
                         {k**3 for k in range(1, 13)})

    def test_exact_resonant_indices(self):
        # At n=2 both prefixes of the 1/3 fiber give different rounded cells.
        self.assertEqual(self.s.resonant_indices(2, F(1, 3)), (-7, -6))
        for x in [F(0), F(8, 39), F(16, 33)]:
            for at_most in (False, True):
                for n in (2, 4, 7, 12, 16):
                    # Use longer dyadic intervals, rounding their exact
                    # midpoints. A half-step can only be an endpoint.
                    expected = set()
                    for word in self.s.prefixes(n + 4, x, at_most=at_most):
                        a, b = slope_interval(word)
                        expected.add(-floor((1 << n) * (a + b)/2 + F(1, 2)))
                    self.assertEqual(self.s.resonant_indices(n, x, at_most=at_most),
                                     tuple(sorted(expected)))

    def test_invalid_inputs(self):
        for alpha in [F(1, 2), 1]:
            with self.assertRaises(ValueError):
                CantorSpectrum(alpha)
        with self.assertRaises(TypeError):
            self.s.fiber(2.3)
        with self.assertRaises(ValueError):
            self.s.fiber(F(5, 2) + F(1, 2**100))
        with self.assertRaises(ValueError):
            self.s.dimension(-1)
        with self.assertRaises(ValueError):
            self.s.interval("1u0")
        with self.assertRaises(ValueError):
            self.s.complete("0", 8)
        with self.assertRaises(ValueError):
            self.s.complete("10", 1)
        with self.assertRaises(ValueError):
            list(self.s.prefixes(-1))
        with self.assertRaises(ValueError):
            self.s.resonant_indices(1)


if __name__ == "__main__":
    unittest.main()
