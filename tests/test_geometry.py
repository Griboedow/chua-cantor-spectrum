"""Checks of the chart and torus drive, separate from the dimension proof."""

from fractions import Fraction as F
from itertools import product
from math import cos, factorial, isclose, pi, tau
import unittest

from src.geometry import (
    C, ETA, PHI, SIGMA, angle_offset, cantor_curve, cutoff, cylinder, forcing,
    gap, koch, raw_input, s9, target_state, x_jet,
)


class GeometryTests(unittest.TestCase):
    def test_exact_cylinders(self):
        self.assertEqual(gap(), (F(3,8), F(5,8)))
        for n in range(6):
            for bits in product((0,1), repeat=n):
                left, right = cylinder(bits)
                a, b = gap(bits)
                self.assertEqual(right-left, F(2**n+1, 2*4**n))
                self.assertEqual(b-a, F(1, 4**(n+1)))
                self.assertEqual(cylinder(bits+(0,)), (left, a))
                self.assertEqual(cylinder(bits+(1,)), (b, right))

    def test_square_digit_projection(self):
        # Left endpoints have precisely the prescribed prefix and a zero tail.
        for n in range(1,17):
            left, _ = cylinder((0,)*(n-1)+(1,))
            expected = sum((F(1, 2**(16*factorial(j+1)))
                            for j in range(1,5) if j*j == n), F(0))
            self.assertEqual(angle_offset(left), expected)
        self.assertEqual(angle_offset(-1), 0)
        self.assertEqual(angle_offset(2), angle_offset(1))

    def test_slope_interpolation(self):
        for bits in ((), (1,), (1,0,1), (0,0,1,1)):
            a,b = gap(bits)
            l,r = angle_offset(a), angle_offset(b)
            self.assertEqual(angle_offset(a+(b-a)/4), (27*l+5*r)/32)
            self.assertEqual(angle_offset((a+b)/2), (l+r)/2)
        # At a skipped bit the slope decreases across the gap.
        a,b = gap((1,))
        self.assertGreater(angle_offset(a), angle_offset(b))

    def test_anti_similarity(self):
        self.assertAlmostEqual(abs(C), 2**(-2/3))
        self.assertEqual(koch(0), 0j)
        self.assertEqual(koch(1), 1+0j)
        self.assertEqual(koch(F(1,2)), C)
        for t in (F(1,3), F(2,7), F(19,43), F(99,100)):
            z = koch(t, depth=55).conjugate()
            self.assertLess(abs(koch(t/2)-C*z), 3e-15)
            self.assertLess(abs(koch((1+t)/2)-(C+(1-C)*z)), 3e-15)

    def test_curve_extension(self):
        for bits in ((), (0,), (0,1), (1,0,1,1,0)):
            a,b = gap(bits)
            self.assertEqual(cantor_curve(a), koch(a))
            self.assertEqual(cantor_curve(b), koch(b))
            middle = cantor_curve((2*a+b)/3)
            self.assertLess(abs(middle-(2*koch(a)+koch(b))/3), 2e-15)
        self.assertEqual(cantor_curve(-1), 0j)
        self.assertEqual(cantor_curve(2), 1+0j)
        self.assertNotEqual(cantor_curve(F(1,2)), koch(F(1,2)))

    def test_cutoff(self):
        self.assertEqual(s9(.5), .5)
        for x in (-1, -.75, -.25, 0, .1, .5, 1, 1.5, 2):
            self.assertAlmostEqual(s9(x)+s9(1-x), 1)
            self.assertAlmostEqual(cutoff(x), cutoff(1-x))
            if 0 <= x <= 1:
                self.assertEqual(cutoff(x), 1)
        for t in (-3,-1,2,4):
            self.assertEqual(raw_input(t,.2), 0)
            self.assertEqual(raw_input(.2,t), 0)

    def test_local_jet_reconstruction(self):
        for s in (0., .3, .7, 1.):
            for r in (0, F(3,8), F(5,8), 1):
                k = koch(r)
                x, y, z = target_state(s,r)
                dx = 1.4*y-1.12*x
                ddx = 1.4*(x-y+z)-1.12*dx
                self.assertAlmostEqual(ddx / (6*ETA*SIGMA), s)
                self.assertAlmostEqual(dx / (ETA*SIGMA**2) - 3*s**2, k.real)
                self.assertAlmostEqual(x / (ETA*SIGMA**3) - s**3 - s*k.real, k.imag)

    def test_on_ramps(self):
        # Derivative tests in dimensionless units retain useful precision.
        h = 1e-5
        for s in (-.8,-.25,.25,1.4,1.8):
            r = F(3,8)
            a, b = x_jet(s-h,r), x_jet(s+h,r)
            for i, d in enumerate(x_jet(s,r)[1:]):
                scale = ETA*SIGMA**(2-i)
                self.assertAlmostEqual((b[i]-a[i])/(2*h*SIGMA*scale),
                                       d/scale, delta=5e-6)
            x,y,z = target_state(s,r)
            dz = (target_state(s+h,r)[2]-target_state(s-h,r)[2])/(2*h*SIGMA)
            self.assertAlmostEqual((dz+2.2*y+4.8*z)/ETA, raw_input(s,r)/ETA,
                                   delta=5e-6)

    def test_chart_inversion(self):
        # On the s-ramp, the dependence on K is visible in binary64.
        # Test the first gap, a full slope correction and the left extension.
        for s, r in ((1.4, .46), (1.3, 1.3), (-.35, -.3)):
            a = SIGMA*s
            b = SIGMA*(r+s*(PHI+float(angle_offset(r))))
            self.assertTrue(isclose(forcing(a,b), raw_input(s,r), rel_tol=1e-12))

    def test_alternating_copies_and_wraparound(self):
        # Translations by O(1) angles lose precision at the 1e-6 chart scale.
        s, r = -.35, -.3
        a = SIGMA*s
        b = SIGMA*(r+s*PHI)
        local = raw_input(s,r)
        for j in range(6):
            for da, db in ((0,0), (tau,-tau), (-tau,tau)):
                value = forcing(a+da, b+j*pi/3+db)
                self.assertTrue(isclose(value, (-1)**j*local, rel_tol=1e-7))

    def test_cosine_background_outside_support(self):
        for a,b in ((1.,.5), (0.,pi/6), (0.,-1.5*SIGMA), (0.,2.5*SIGMA)):
            expected = ETA * SIGMA**5 * (cos(a)+cos(b))
            self.assertTrue(isclose(forcing(a,b), expected, rel_tol=1e-14))


if __name__ == "__main__":
    unittest.main()
