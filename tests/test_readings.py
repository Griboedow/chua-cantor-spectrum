"""Finite checks for Sections 20–24, independent of the dimension arguments."""

from fractions import Fraction as F
from math import comb
import unittest

import numpy as np

from src.audit import B, PHI


class ReadingTests(unittest.TestCase):
    def test_decimal_velocity_phases(self):
        # Section 20. Reduce in turns before evaluating any trigonometric function.
        def cycle(s):
            phases = []
            while True:
                s = 10 * s % 1
                if s in phases:
                    return phases[phases.index(s):]
                phases.append(s)

        for s in (F(1, 10), F(1, 40), F(7, 125)):
            self.assertEqual(cycle(s), [0])
        for s, period in ((F(1, 9), 1), (F(1, 11), 2), (F(1, 28), 6)):
            tail = cycle(s)
            self.assertEqual(len(tail), period)
            # Each positive harmonic yields two independent real directions.
            self.assertTrue(all(2 * phase % 1 != 0 for phase in tail))

    def test_binomial_forecast_and_sharp_noise_gain(self):
        # Section 21. Compare a forecast from actual samples with the multiplier.
        h = 0.25
        freq = np.array([-2, -PHI, 0, 1, PHI, 2])
        for m in range(1, 10):
            weights = np.array([(-1)**(k+1) * comb(m, k) for k in range(1, m+1)])
            samples = np.exp(-1j * h * np.outer(np.arange(m), freq))
            error = 1 - np.exp(-1j * h * freq) * (weights @ samples)
            expected = (1 - np.exp(-1j * h * freq))**m
            np.testing.assert_allclose(error, expected, rtol=0, atol=3e-13)
            self.assertLess(np.max(np.abs(error)), 2.0**(-m))
            self.assertEqual(weights @ np.sign(weights), 2**m - 1)

    def test_memory_moments(self):
        # Section 22. Integrate the moment on [0,1] with u = v^8 near zero.
        nodes, weights = np.polynomial.legendre.leggauss(96)
        v = (nodes + 1) / 2
        for j in (1, 2, 5, 11):
            for freq in (-PHI, 0, 0.75, 2):
                signal = np.exp(1j * freq * (8 * np.log(v)))
                moment = 4 * (weights @ (v**(8*j-1) * signal))
                transfer = 2.0**(-j) / (j + 1j * freq)
                np.testing.assert_allclose(moment, 2**j * transfer, rtol=0, atol=2e-14)

    def test_translated_convolution_all_poles(self):
        # Section 23. Compare the full resolvent with three short integrals.
        poles, basis = np.linalg.eig(B)
        e3 = np.array([0., 0., 1.])
        coefficients = np.linalg.solve(basis, e3)
        slopes = np.array([PHI, np.sqrt(2)])
        step = 0.37
        nodes, weights = np.polynomial.legendre.leggauss(32)
        t = step * (nodes + 1) / 2
        for p, q in ((0, 0), (3, -2), (-4, 7)):
            frequencies = p + slopes * q
            shifts = np.exp(-1j * step * frequencies)
            factors = 1 - shifts[:, None] * np.exp(step * poles)
            for i, freq in enumerate(frequencies):
                direct = np.linalg.solve(1j * freq * np.eye(3) - B, e3) * factors.prod()
                pieces = []
                for k, pole in enumerate(poles):
                    integrand = np.exp(pole * t) * np.exp(-1j * freq * t)
                    short = step / 2 * (weights @ integrand)
                    self.assertAlmostEqual(short, factors[i, k] / (1j * freq - pole), places=13)
                    remaining = factors.copy()
                    remaining[i, k] = 1
                    pieces.append(short * remaining.prod())
                combined = basis @ (coefficients * pieces)
                np.testing.assert_allclose(combined, direct, rtol=2e-13, atol=1e-15)

    def test_z_and_memory_polynomial_obstruction(self):
        # Section 24. Constant terms force j = 4, then tau^4 rules it out.
        j = F("1.12") / F("0.28")
        self.assertEqual(j, 4)
        lhs = F("6.92")**2 - 2 * F("12.096")
        rhs = j**2 + 2 * F("0.28") + F("2.12")**2
        self.assertEqual((lhs, rhs), (F("23.6944"), F("21.0544")))
        self.assertNotEqual(lhs, rhs)


if __name__ == "__main__":
    unittest.main()
