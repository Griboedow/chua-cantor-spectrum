"""Finite algebra checks for the profile, prefix continuation and tail bounds."""

from fractions import Fraction as F
import unittest

from src.profile import dyadic_cover
from src.series import make_series


class ExtensionChecks(unittest.TestCase):
    def test_profile_digit_form(self):
        # Exhaustively choose free or forced-zero bits in a seven-bit word.
        # With s=2/3, the closed formula has an integer cube.
        for mask in range(128):
            leaves = [k for k in range(128) if k & mask == k]
            cover = dyadic_cover(leaves, 7)
            power = min(3 * (mask >> (7-m)).bit_count() + 2*(7-m)
                        for m in range(8))
            self.assertLessEqual(cover.lower**3, 2**power)
            self.assertGreaterEqual(cover.upper**3, 2**power)

    def test_two_cantors(self):
        alpha, p = F(2, 3), F(1, 3)
        s = 2*(1-alpha)
        d = s*p / (s+(1-s)*p)
        self.assertEqual(d, F(2, 7))
        self.assertEqual(1+1/(alpha+p/2), F(11, 5))
        self.assertEqual(1+1/(alpha+d/2), F(38, 17))
        # Count a single dense block exactly, without square markers.
        for L in (8, 64, 128):
            c = 0
            values = []
            for n in range(1, 5*L+1):
                k = max(0, min(n-2*L, L))
                c = min(k, c+s)
                values.append((F(c)/n, n))
            self.assertEqual(max(values), (d, 7*L//2))

    def test_transfer_bound(self):
        # Magnitude of A(i xi), squared, in ascending powers of t=xi^2.
        def squared(a, b=0, c=0, d=0):
            return a*a, b*b-2*a*c, c*c-2*b*d, d*d
        a, b = F('1.12'), F('1.4')
        num = tuple(map(sum, zip(squared(b), squared(a, 1),
                                 squared(a-b, 1+a, 1))))
        den = squared(a, F('12.096'), F('6.92'), 1)
        self.assertEqual(num, (F('3.2928'), F('6.0544'), 1, 0))
        self.assertEqual(den, (F('1.2544'), F('130.812416'), F('23.6944'), 1))
        self.assertTrue(all(x < 4*y for x, y in zip(num, den)))

    def test_low_coefficients_and_geometric_tail(self):
        model = make_series(10, seed=7)
        for k, expected in enumerate((F(2682877045753237, 2**52),
                                      F(411408858417161, 2**51)), 1):
            z = float(model.coefficients[k].real*2**k/model.scale)
            self.assertEqual(F(z), expected)
        sqrt2_upper = F(1414214, 10**6)
        self.assertGreater(sqrt2_upper**2, 2)
        ratio = sqrt2_upper/2
        tail = (sqrt2_upper/1024 + F(2, 11)*ratio**11/(1-ratio))/16
        self.assertLess(tail, F('0.000944'))
        self.assertLess(1+sqrt2_upper+ratio**2/(1-ratio), F('4.13'))


if __name__ == '__main__':
    unittest.main()
