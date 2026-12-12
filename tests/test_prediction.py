"""Finite checks for the frequency net and constructive upper bound in §25."""

from math import ceil, comb, cos, floor, pi, sqrt
from unittest import TestCase

import numpy as np
from numpy.polynomial import polynomial as poly

from src.prediction import rate, residual, weights


class PredictionTests(TestCase):
    def test_cosine_range(self):
        for cutoff in (0., .25):
            for h in np.linspace(.1, 21, 200):
                points = [h*cutoff, h*2]
                points.extend(k*pi for k in range(ceil(points[0]/pi), floor(points[1]/pi)+1))
                values = [cos(x) for x in points]
                self.assertAlmostEqual(rate(h, cutoff)**2, (max(values)-min(values))/2, 13)

    def test_nonmonotone_gap_and_thresholds(self):
        self.assertAlmostEqual(rate(.25, 0), .2474039593, 10)
        self.assertAlmostEqual(rate(.25), .2454230519, 10)
        self.assertLess(rate(8*pi/9), rate(pi/2))
        self.assertLess(rate(.999*pi), 1)
        self.assertEqual(rate(pi), 1)
        self.assertEqual(rate(pi/2, 0), 1)

    def test_residual_bound_and_longer_horizons(self):
        for cutoff in (0., .25):
            for h in (.25, 1.1, pi/2, 8*pi/9, pi, 7.):
                z = np.exp(1j*h*np.linspace(cutoff, 2, 1501))
                for m in range(1, 13):
                    p = residual(m, h, cutoff)
                    self.assertEqual(p[-1], 1)
                    self.assertEqual(len(p), m+1)
                    c = 2*rate(h, cutoff)**(2*(m//2))
                    self.assertLessEqual(max(abs(poly.polyval(z, p))), c+1e-10)
                    for r in (1, 2, 4):
                        w = weights(m, h, cutoff, r)
                        self.assertEqual(len(w), m)
                        err = z**(m+r-1)-poly.polyval(z, w)
                        self.assertLessEqual(max(abs(err)), c*comb(m+r-1, r-1)+1e-8)

    def test_fibonacci_block_mesh(self):
        phi = (1+sqrt(5))/2
        for n in range(8, 21):
            q = 4*(2**n+np.arange(-n*n, n*n+1))
            self.assertLessEqual(max(abs(q/(4*2**n)-1)), .25)
            residues = (phi*q) % 1
            for cutoff in (0., .25):
                band = np.concatenate((residues, residues+1))
                band = np.sort(band[band>=cutoff])
                self.assertLess(max(np.diff([cutoff, *band, 2])), 5/n**2)

    def test_invalid_inputs(self):
        for h in (0., -1., float("inf"), float("nan")):
            with self.assertRaises(ValueError):
                rate(h)
        with self.assertRaises(ValueError):
            rate(1, .5)
        for m, r in ((0, 1), (1, 0), (1.5, 1), (1, 2.5)):
            with self.assertRaises(ValueError):
                weights(m, .25, horizon=r)
