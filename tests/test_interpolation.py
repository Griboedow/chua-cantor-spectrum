"""Finite stress tests of the jet interpolation in Lemma 4.2."""
from math import sqrt
import unittest

import numpy as np
from numpy.polynomial import Polynomial

from src.series import v


def solve_for_target(pairs, j, slope, q, p, vector):
    """Use one labelled family to affect just the j-th endpoint difference.

    Use no random draws. Work before block rescaling. The returned coefficient
    variation already includes the 2**(-k) amplitude of each member.
    """
    z = np.exp(1j*pairs[:, :, 0])
    h = Polynomial([1])
    for ell, endpoints in enumerate(z):
        if ell != j:
            for endpoint in endpoints:
                h *= Polynomial([-endpoint, 1])**3
    k = np.arange(1, 6*len(z)+1)
    t = 1j * (p + q*slope + k)
    det = ((t+6.92)*t+12.096)*t+1.12
    powers = (0, 1, 2) if q else (1, 2, 3)
    columns = []
    for nu in powers:
        poly = Polynomial([0,1])*h*Polynomial([-z[j,0],1])**nu
        columns.append(np.pad(poly.coef[1:], (0, len(k)-poly.degree()))*det)

    phases = pairs[:, :, 0, None]*(p+k) + pairs[:, :, 1, None]*q
    delta = np.exp(1j*phases[:, 0])-np.exp(1j*phases[:, 1])
    transfer = v(p+q*slope+k)
    blocks = np.einsum("lk,kd,ku->ldu", delta, transfer, np.array(columns).T)
    return blocks @ np.linalg.solve(blocks[j], vector)


class Interpolation(unittest.TestCase):
    def test_one_family_reused_by_three_pairs(self):
        slope = (1 + sqrt(5))/2
        q = 2**20
        p = -round(q*slope)
        self.assertLessEqual(abs(p+q*slope), 0.5)
        for high in (True, False):
            pairs = []
            for j, a in enumerate((0.2, 2.4, 4.2)):
                b = 0.5+j
                s = 0 if j == 0 and high else (1e-7 if high else 1e-4)*(j+1)
                r = (1.1 + 0.25*j)/q if high else 0
                pairs.append([[a, b], [a-s, b-slope*s-r]])
            for j in range(3):
                for vector in np.eye(3):
                    variation = solve_for_target(np.array(pairs), j, slope,
                                                 q if high else 0,
                                                 p if high else 0, vector)
                    expected = np.zeros((3,3))
                    expected[j] = vector
                    np.testing.assert_allclose(variation, expected, rtol=0, atol=1e-7)


if __name__ == "__main__":
    unittest.main()
