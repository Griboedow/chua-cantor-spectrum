"""Check both sides of the Section 8 optimization by exact inequalities."""

from fractions import Fraction
import unittest

from src.profile import dyadic_cover


class ProfileTests(unittest.TestCase):
    def assert_certificate(self, occupied, n, s, bits=48):
        answer = dyadic_cover(occupied, n, s, bits=bits)
        self.assertTrue(all(0 <= m <= n for m, k in answer.cover))
        for leaf in occupied:
            self.assertEqual(sum(leaf >> (n - m) == k for m, k in answer.cover), 1)
        self.assertTrue(all(k in occupied and mass > 0 for k, mass in answer.masses))
        self.assertEqual(sum(mass for k, mass in answer.masses), answer.lower)
        # Feasibility at every ancestor proves the lower bound against
        # any cover, independently of how the optimizer splits its tree.
        for m in range(n + 1):
            flow = {}
            for k, mass in answer.masses:
                cell = k >> (n - m)
                flow[cell] = flow.get(cell, 0) + mass
            for total in flow.values():
                self.assertLessEqual(total**s.denominator,
                                     1 << (s.numerator * (n - m)))
        # Check the upper witness independently with integer powers.
        tick = Fraction(1, 1 << bits)
        rounded = Fraction(0)
        for m, k in answer.cover:
            self.assertTrue(any(leaf >> (n - m) == k for leaf in occupied))
            inside = sum(mass for leaf, mass in answer.masses
                         if leaf >> (n - m) == k)
            cap_power = 1 << (s.numerator * (n - m))
            self.assertLessEqual(inside**s.denominator, cap_power)
            self.assertGreater((inside + tick)**s.denominator, cap_power)
            rounded += inside if inside**s.denominator == cap_power else inside + tick
        self.assertEqual(rounded, answer.upper)
        self.assertLessEqual(answer.upper - answer.lower, len(answer.cover) * tick)
        return answer

    def test_all_subsets_of_eight_leaves(self):
        for mask in range(256):
            occupied = [i for i in range(8) if mask & (1 << i)]
            for s in (Fraction(1, 3), Fraction(2, 3), Fraction(3, 4)):
                self.assert_certificate(occupied, 3, s, bits=14)

    def test_two_scales_and_multiple_roots(self):
        occupied = [-1, 0, 1, 2, 3, 15, 15, 16]
        result = self.assert_certificate(occupied, 4, Fraction(1, 2))
        self.assertEqual(result.cover, ((2, 0), (4, -1), (4, 15), (4, 16)))
        self.assertEqual((result.lower, result.upper), (5, 5))
        self.assertEqual(result, dyadic_cover(reversed(occupied), 4, Fraction(1, 2)))

    def test_sparse_and_nondyadic_costs(self):
        self.assertEqual(dyadic_cover([-2, 4, 4], 0).lower, 2)
        self.assertEqual(dyadic_cover([0, 2**1999], 2000).lower, 2)
        result = self.assert_certificate(range(4), 2, Fraction(2, 3))
        self.assertLess(result.lower**3, 16)
        self.assertGreater(result.upper**3, 16)
        # A long rational exponent extremely close to one still has a
        # strictly nonintegral capacity. No denominator-sized powers needed.
        near_one = Fraction(1) - Fraction(1, 2**200)
        result = dyadic_cover([0, 1], 1, near_one, bits=10)
        self.assertEqual((result.lower, result.upper), (2 - Fraction(1, 1024), 2))
        self.assert_certificate([-6, -5, -4, -3], 3, Fraction(1, 3), bits=0)

    def test_invalid_inputs(self):
        for n, s, bits in ((-1, Fraction(1, 2), 5), (1, Fraction(1), 5),
                           (1, Fraction(0), 5), (1, Fraction(1, 2), -1)):
            with self.assertRaises(ValueError):
                dyadic_cover([1], n, s, bits=bits)
        with self.assertRaises(TypeError):
            dyadic_cover([0.75], 2)
        with self.assertRaises(TypeError):
            dyadic_cover([0], 2, 0.5)


if __name__ == "__main__":
    unittest.main()
