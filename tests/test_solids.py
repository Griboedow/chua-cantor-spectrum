"""Finite identities for Sections 13–19. No dimension estimates by regression."""
from fractions import Fraction as Q
import math
import unittest

import numpy as np
from numpy.testing import assert_allclose

from src.twins import hilbert_cells, jet_matrix, normalized_state, phase_pair, spectra


class TestPhaseGeometry(unittest.TestCase):
    def test_cells(self):
        for k in range(1, 7):
            centers = hilbert_cells(k)
            cells = (2**k*centers).astype(int)
            self.assertEqual(len(set(map(tuple, cells))), 4**k)
            self.assertTrue(((cells >= 0) & (cells < 2**k)).all())
            assert_allclose(np.abs(np.diff(cells, axis=0)).sum(axis=1), 1)

    def test_shift_and_bispectrum(self):
        a, b = phase_pair()
        self.assertTrue((a.prod(axis=1) == 0).all())
        assert_allclose(b[:256], hilbert_cells(4))
        fa, pa = spectra(a)
        fb, pb = spectra(b)
        assert_allclose(pa, pb, atol=1e-16)
        # Reconstruct each of the four lag functions on this grid.
        assert_allclose(np.fft.ifft(pa, axis=0), np.fft.ifft(pb, axis=0), atol=1e-16)
        ratio = (fa[1, 1]/fb[1, 1])**2 * fa[-2, 0]/fb[-2, 0]
        self.assertAlmostEqual(ratio, -1j)

    def test_fourth_moment_decodes_shift(self):
        a, b = phase_pair(3, third_order=True)
        fa, pa = spectra(a)
        fb, pb = spectra(b)
        assert_allclose(pa, pb, atol=1e-16)
        # Odd-only support forbids a triple summing to zero.
        for f in (fa, fb):
            assert_allclose(f[0::2], 0, atol=1e-15)
        ratio = (fa[1, 0]/fb[1, 0])**3 * fa[-3, 1]/fb[-3, 1]
        self.assertAlmostEqual(ratio, np.exp(3j*np.pi/10))

    def test_recover_parameters_and_volume(self):
        cells = hilbert_cells(3)
        for t in (0., .1, .7, 1.):
            states = normalized_state(t, cells)
            jet = states @ np.linalg.inv(jet_matrix()).T
            angles = np.arcsin(-jet[:, 2])
            v = jet[:, 1]-np.cos(angles)
            u = jet[:, 0]-np.sin(angles)-angles*v
            assert_allclose(angles, t, atol=1e-14)
            assert_allclose(np.column_stack([u, v]), cells, atol=1e-14)
            derivative = [[np.cos(t)+.5, 1, t], [-np.sin(t), 0, 1], [-np.cos(t), 0, 0]]
            self.assertAlmostEqual(abs(np.linalg.det(jet_matrix()@derivative)), math.cos(t)/1.4**2)

    def test_clock_preserving_lift(self):
        for w in ([1., 1., 1.], [1., -2., 1.], [1., 0., -1.]):
            w = np.array(w)/np.linalg.norm(w)
            eq = w @ jet_matrix()
            for v in np.eye(3):
                y = v - (w@v)*w
                jet = np.linalg.solve(jet_matrix(), y)
                self.assertAlmostEqual(jet[2], -eq[:2]@jet[:2]/eq[2])

    def test_hilbert_expansion_budget(self):
        duration, side = Q(1), Q(1)
        for n in range(100):
            self.assertGreaterEqual(duration*4**n, Q(97,100))
            self.assertLess(side*2**n, Q(107,100))
            gap = Q(1,200*3**n)
            duration, side = (duration-500*gap**2)/4, side/2+2*gap

    def test_critical_prefix(self):
        d = .8
        n = np.arange(25000, 30000)
        digits = np.floor(d*n - 1000*np.log2(n+1))
        self.assertTrue((digits>0).all())
        self.assertEqual(set(np.diff(digits)), {0., 1.})
        self.assertTrue((digits+1000*np.log2(n+1) <= d*n+1e-9).all())


class TestTwoTones(unittest.TestCase):
    def test_squeezing(self):
        for j in (0, 1):
            mat = np.array([[-1.12*j, 1.4, 0], [1, -1, 1], [0, -2.2, -4.8]])
            cone = np.array([[-1,0,0],[0,1.4,.4],[0,.4,.3]])
            neg = -mat.T@cone-cone@mat-2.6*cone
            self.assertGreater(np.linalg.eigvalsh(neg).min(), .1)
            if j:
                assert_allclose(neg, [[.36,0,-.4],[0,.92,.54],[-.4,.54,1.3]], atol=1e-14)
            else:
                roots = np.sort(np.linalg.eigvals(mat))[::-1]
                residues = (roots**2+5.8*roots+7)/(3*roots**2+11.6*roots+5.6)
                self.assertTrue(np.all(abs(residues)<[.77,.28,.05]))
                self.assertLess(1.12*np.sum(abs(residues/roots)), 1.42)
        self.assertLess(np.arccos(1-4.84/2.6)/np.pi, 6/7)

    def test_common_metric(self):
        matrices, vectors, rates = [], [], []
        for j in (0, 1):
            mat = np.array([[-1.12*j, 1.4, 0], [1, -1, 1], [0, -2.2, -4.8]])
            rate = max(np.linalg.eigvals(mat))
            p = (rate+1.12*j)/1.4
            vectors.append(np.array([1,p,-2.2*p/(rate+4.8)]))
            rates.append(rate)
            matrices.append(mat)
        d = np.cross(*vectors)/(vectors[1][1]-vectors[0][1])
        metric = np.diag([1,1.4,-1.4/2.2])+np.outer(d,d)
        self.assertGreater(np.linalg.det(metric), .27)
        for i, mat in enumerate(matrices):
            b = 2*rates[i]*metric-mat.T@metric-metric@mat
            self.assertGreater(np.linalg.det(b[1:,1:]), [12, 6.8][i])
            self.assertGreater(b[1,1], [8.6, 5.9][i])
            assert_allclose(b@vectors[i], 0, atol=1e-13)
        self.assertAlmostEqual(rates[0]/(rates[0]-rates[1]), .8730967301)
        self.assertLess(1.12*.035/(1-np.exp(-.098*np.pi)), .15)

    def test_jet_frame(self):
        # x = sin a, v = cos a, h = -sin a. The normal determinant is one.
        for a in np.linspace(0, 2*np.pi, 51):
            c, s = np.cos(a), np.sin(a)
            self.assertAlmostEqual(np.linalg.det([[c,1,-s],[-s,0,-c],[-c,0,s]]), 1)
