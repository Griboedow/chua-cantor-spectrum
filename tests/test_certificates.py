"""Exact finite checks of constants used in the paper. No symbolic CAS needed."""
from fractions import Fraction as F
import math
import unittest

from src.geometry import ETA, SIGMA


def det(a):
    if not a:
        return F(1)
    return sum((-1)**j * v * det([row[:j] + row[j+1:] for row in a[1:]])
               for j, v in enumerate(a[0]))


B = [[F(x, 100) for x in row] for row in (
    [-112, 140, 0], [100, -100, 100], [0, -220, -480])]


class Certificates(unittest.TestCase):
    def test_lyapunov(self):
        p = [[3, 0, 1], [0, 3, 0], [1, 0, 3]]
        pb = [[sum(p[i][k] * B[k][j] for k in range(3)) for j in range(3)]
              for i in range(3)]
        q = [[-pb[i][j]-pb[j][i]-F(p[i][j], 20) for j in range(3)]
             for i in range(3)]
        minors = [det([r[:n] for r in q[:n]]) for n in (1, 2, 3)]
        self.assertEqual(minors, [F(657, 100), F(26869, 2000), F(559669, 25000)])
        for eigenvalue in (2, 3, 4):
            self.assertEqual(det([[v-eigenvalue*(i == j) for j, v in enumerate(r)]
                                  for i, r in enumerate(p)]), 0)

    def test_cubic_and_gains(self):
        # Four points determine the cubic. The two cofactor formulas have
        # degree <= 2. Sign changes isolate three negative, distinct roots.
        for s, expected in [(0, "1.12"), (-1, "-5.056"), (-3, "0.112"), (-4, "-0.544")]:
            a = [[s*(i == j)-v for j, v in enumerate(r)] for i, r in enumerate(B)]
            value = det(a)
            self.assertEqual(value, F(expected))
            self.assertEqual(value, s**3+F("6.92")*s*s+F("12.096")*s+F("1.12"))
            for k, cofactor in [(1, F("1.4")*(s+F("4.8"))), (2, F("1.4"))]:
                self.assertEqual((-1)**k*det([r[1:] for j,r in enumerate(a) if j != k]),
                                 cofactor)
                if s == 0:
                    self.assertEqual(cofactor/value, [0, 6, F(5, 4)][k])
        self.assertLess(sum(v*v for r in B for v in r), 36)

    def test_recurrence_and_tail(self):
        sigma = F(1, 10**6)
        self.assertEqual((float(sigma), 1e-18), (SIGMA, ETA))
        pi_lower = F(3141, 1000)
        self.assertLess(10000+3*sigma, 2*pi_lower*1593)
        # Worst case at the last possible return. The golden-ratio lower
        # bound is analytic, the following checks the other inequality.
        m = 1592
        self.assertLess(60*sigma/pi_lower+6*m*F(1, 2**31), F(1, 18*m))
        decay = F(3, 8)**250   # e > 8/3 by the first five Taylor terms
        error = 60*decay*10**24*F(1, 10**4) + 10**17*decay + 1000*sigma**6
        self.assertLess(error, F(1, 2*10**6)*sigma**3)
        self.assertLess(12*501, 10**6)

    def test_cutoff_margin(self):
        # Includes the corrected polynomial bound of 13 at s=2.
        bound = 16*13*9**4*3**9*(1+F("6.92")+F("12.096")+F("1.12"))/F("1.4")
        self.assertLess(bound, 10**13)
        self.assertLess((10**13+2)*F(1, 10**18), F(1, 60))

    def test_curve_separation(self):
        # a^2 = 2^(-4/3), and sin(half cone angle) >= 1/5.
        self.assertLess(F(1, 16), F(2, 5)**3)
        self.assertGreater((F(1, 2)-F(2, 5))**2, F(1, 25)*(F(2, 5)-F(1, 4)+F(1, 100)))
        self.assertGreater(F(1, 5)/2, F(1, 100))

    def test_explicit_slopes(self):
        # The maximum ratio at fixed j occurs at n=j^2. The exponents
        # 1+2j^2-16(j+1)! strictly decrease by direct subtraction.
        for j in range(1, 10):
            exponent = 1+2*j*j-16*math.factorial(j+1)
            self.assertLessEqual(exponent, -29)
        self.assertLess(F(3, 2)*F(1, 2**29), F(1, 10**6))


if __name__ == "__main__":
    unittest.main()
