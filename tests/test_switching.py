"""Exact finite identities and sufficient margins for the switching proof (§11)."""
from fractions import Fraction as F
from math import factorial
import unittest


KAPPA = F("1.12")
GAIN = F("1.4")
# D in increasing powers of the differentiation variable.
D = (KAPPA, F("12.096"), F("6.92"), F(1))
SIGMA, ETA = F(10)**-6, F(10)**-18
# At the upper endpoint of the theorem, t = delta^(1/4).
T = F(10)**-45
DELTA, ROOT, EPSILON = T**4, T**2, T**5


def normalized_bump_derivatives(s):
    """Derivatives 0 through 5 of rho(2s), divided by rho(2s), inside its support."""
    # For y(h)=rho(2(s+h))/rho(2s) and q=1-4(s+h)^2, q^2 y' = -8(s+h)y.
    q = (1-4*s*s, -8*s, -4)
    q2 = [sum(x*y for i, x in enumerate(q) for j, y in enumerate(q) if i+j == n)
          for n in range(5)]
    coefficients = [F(1)]
    for n in range(5):
        rhs = -8*(s*coefficients[n] + (coefficients[n-1] if n else 0))
        known = sum(q2[k]*(n+1-k)*coefficients[n+1-k] for k in range(1, n+1))
        coefficients.append((rhs-known)/(q2[0]*(n+1)))
    return [factorial(i)*c for i, c in enumerate(coefficients)]


class SwitchingCertificates(unittest.TestCase):
    def test_exact_branches_and_reference(self):
        # Both formulas are affine on each interval between breakpoints.
        for x in (-2, -1, 0, 1, 2):
            h = x-F("0.4")*(abs(x+1)-abs(x-1))
            excess = max(x-1, 0)-max(-1-x, 0)
            self.assertEqual(GAIN*(h-x), KAPPA*(excess-x))

        # Test all four coordinates of the jet (X, X', X'', X''') separately.
        for k in range(4):
            x, dx, ddx, dddx = [F(i == k) for i in range(4)]
            y = (dx+KAPPA*x)/GAIN
            dy = (ddx+KAPPA*dx)/GAIN
            ddy = (dddx+KAPPA*ddx)/GAIN
            z, dz = dy-x+y, ddy-dx+dy
            self.assertEqual(dz+F("2.2")*y+F("4.8")*z, D[k]/GAIN)

    def test_rank_patch(self):
        s = F(-1, 4)
        self.assertEqual(1-1/(1-4*s*s), F(-1, 3))
        jet = normalized_bump_derivatives(s)
        curvature = sum(v*c for v, c in zip(jet[2:], D))/GAIN
        self.assertEqual((jet[0], jet[1], curvature),
                         (1, F(32, 9), F(-5456440832, 413343)))

        # 1-t <= exp(-t) <= 1/(1+t), here t=1/3. At b=pi/2 the
        # determinant is q A'', so |F_delta''| > q > 0 suffices.
        self.assertLess((1+DELTA)*F(3, 4)+DELTA/8, 1)
        self.assertGreater(F(2, 3)*jet[1], 3*DELTA)
        q = EPSILON*ETA*SIGMA**5
        self.assertEqual(q, F(10)**-273)
        self.assertGreater(F(2, 3)*abs(curvature), q)

    def test_short_visits_and_stability(self):
        # Upper bound log((1+d)/(1-d)) by 2d/(1-d).
        self.assertLess(2/(1-DELTA), 3)
        # sqrt(2)<1.42, 2*pi>6.28, exp(-x)<=1/(1+x).
        root2_hi, period_lo = F("1.42"), F("6.28")
        self.assertGreater(root2_hi**2, 2)
        kernel_mass = KAPPA*root2_hi*4*ROOT
        contraction = kernel_mass/(1-1/(1+period_lo/40))
        self.assertLess(contraction, 50*ROOT)
        self.assertLess(50*ROOT, F(1, 8))
        self.assertLess(-F(1, 40)+kernel_mass/period_lo, -F(1, 80))

        # Section 2.3 gives the rough part. Each cosine has 2/3-Hölder
        # seminorm at most two by min(2,|h|) <= 2 |h|^(2/3).
        self.assertLess(40*root2_hi*ETA*(10**13+2*SIGMA**5), F(1, 1000))
        self.assertLess(40*root2_hi*ETA*(10**24+4*SIGMA**5), 10**8)
        self.assertLess(EPSILON/1000, DELTA/4)
        tail = 50*ROOT*3*DELTA/2
        self.assertEqual(tail, 75*T**6)
        self.assertLess(EPSILON/1000+tail, DELTA/8)
        self.assertLess((GAIN+KAPPA)*DELTA/8+KAPPA*3*DELTA/2, 3*DELTA)

    def test_transverse_crossings(self):
        # State and velocity margins at both peaks, after applying the peak sign.
        d = DELTA
        self.assertLessEqual((d/4)/(1-d/4), d/3)
        self.assertGreater((1+d)*(1-d/3)-d/8, 1)
        self.assertLess((1+d)/(1+4*d)+d/8, 1)
        self.assertLessEqual(4*d/(1-4*d), 5*d)
        self.assertGreater(2*ROOT*(1-5*d)-3*d, ROOT)

    def test_fiber_error_relative_to_drive(self):
        self.assertEqual(DELTA, F(10)**-180)
        self.assertEqual(EPSILON**4, DELTA**5)
        self.assertEqual(DELTA*ROOT/EPSILON, T)
        c_star = F(10)**-6*ETA*SIGMA**3/2
        self.assertEqual(c_star, 5*F(10)**-43)
        sigma_alpha = F(10)**-4
        self.assertEqual(sigma_alpha**3, SIGMA**2)
        transverse = 50*ROOT/(1-50*ROOT)*10**8*sigma_alpha
        along_flow = SIGMA*6*75*DELTA*ROOT/EPSILON
        self.assertLess(transverse, 6*10**5*ROOT)
        self.assertEqual(along_flow, 450*SIGMA*T)
        self.assertLess(max(6*10**5*ROOT, along_flow), c_star/2)


if __name__ == "__main__":
    unittest.main()
