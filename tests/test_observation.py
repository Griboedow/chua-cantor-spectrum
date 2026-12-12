"""Finite checks for the two scales and continued-fraction bounds of Section 12.

The phase geometry below uses turns, not radians. The tests do not infer
limiting dimensions or the asymptotic error constant from numerical fits.
"""

from fractions import Fraction
from math import ceil, floor, sin, sqrt
import unittest

from src.series import resonant_indices


def convergents(digits):
    a, b, c, d = 0, 1, 1, 0
    for term in digits:
        a, b = b, term * b + a
        c, d = d, term * d + c
        yield Fraction(b, d)


class ObservationTests(unittest.TestCase):
    def test_resolution_crossover_and_sublevel_area(self):
        # beta = p/r. Pick perfect powers so every rational power in
        # (12.1), (12.2) and the sublevel-area formula is exact.
        for p, r in [(5, 6), (2, 3)]:
            for j in (1, 9, 41):
                eps = Fraction(1, 2 ** (p * j))
                for k in (0, j - 1, j, j + 1, 3 * j):
                    delta = Fraction(1, 2 ** (r * k))
                    m = min(2 ** (r * j), 2 ** ((r - p) * k) / eps)
                    area = eps**2 * max(Fraction(1, 2 ** ((r - p) * j)),
                                         Fraction(1, 2 ** ((r - p) * k)))
                    self.assertEqual(area, eps / m)
                    # Invert the two branches of the transverse modulus
                    # min(v**beta, v*delta**(beta-1)), raised to power r.
                    v = Fraction(1, m)
                    self.assertEqual(min(v**p, v**r / delta**(r - p)), eps**r)
                    self.assertEqual(v >= delta, k >= j)
                    self.assertEqual(v <= delta, k <= j)
                    self.assertEqual(v == delta, k == j)
                # Exactly on the Cantor set the second branch is omitted.
                self.assertEqual((eps / 2 ** (r * j))**p, eps ** (r + p))

    def test_detuned_carrier_chord(self):
        # The leftmost member of E has square markers and no free bits.
        # Its rational brackets give a certified distance interval for
        # slopes to its left. Test w = |r|, w = delta and v = 3h < w.
        left = 1 + sum(Fraction(1, 8 ** (i * i)) for i in range(1, 6))
        right = left + Fraction(8, 7 * 8**36)
        h = Fraction(1, 2**13)
        for offset in (Fraction(1, 2**30), Fraction(1, 2**16), Fraction(1, 8)):
            slope = left - offset
            for r in (h / 2, -h / 7, h / 4096):
                w = max(offset, abs(r))
                v = min(w, 3 * h)
                n = 0
                while (1 << n) * v < 1:
                    n += 1
                q = 1 << n
                self.assertLess(q * min(max(right - slope, abs(r)), 3 * h), 2)
                p = -floor(q * left + Fraction(1, 2))
                self.assertEqual(p, -floor(q * right + Fraction(1, 2)))
                indices = resonant_indices(n)
                self.assertIn(p, indices)
                xi = p + q * slope
                # Choose a first-angle difference strictly in the high case.
                t = float(abs(r)) * float(w) ** (-1 / 6) / 10
                for s in (-0.9 * t, 0, 0.9 * t):
                    self.assertLessEqual(max(abs(s), abs(float(r) + float(slope) * s)), h)
                    correction = float(xi) * s
                    self.assertLessEqual(abs(correction), 3 * float(q * abs(r)) / 20)
                    angle = float(q * r) + correction
                    self.assertGreaterEqual(2 * abs(sin(angle / 2)), float(q * abs(r)) / 2)
                amplitude = q ** (-2 / 3) / (n * sqrt(len(indices)))
                self.assertGreaterEqual(amplitude * float(q * abs(r)), t / n)

    def test_convergent_grid_and_covering_strips(self):
        # Bound actual irrationals between two successive continued-fraction
        # truncations. The second example includes a large denominator jump.
        for prefix in ([1, 2, 2, 2, 2, 2], [1, 3, 1, 71, 2, 1]):
            chain = list(convergents(prefix + [1] * 32))
            # Every slope in this interval, including the irrational with
            # infinite all-ones tail, satisfies the displacement inequalities.
            left, right = sorted(chain[-2:])
            for k in range(1, len(prefix) - 1):
                pq = chain[k]
                p, q = pq.numerator, pq.denominator
                Q = chain[k + 1].denominator
                self.assertEqual(abs(chain[k + 1] - pq), Fraction(1, q * Q))
                self.assertEqual({p * i % q for i in range(q)}, set(range(q)))
                horizon = Q + 3
                for slope in (left, right):
                    self.assertLess(abs(slope - pq), Fraction(1, q * Q))
                    # The largest gap in the q returns bounds the distance
                    # to any target by half that gap, including the wrap.
                    grid = sorted((Fraction(7, 9) + i * slope) % 1 for i in range(q))
                    gaps = [b - a for a, b in zip(grid, grid[1:] + [1 + grid[0]])]
                    self.assertLessEqual(max(gaps), Fraction(3, q))
                    for turn in range(horizon):
                        t0 = Fraction(turn % 23, 23)
                        phase = (Fraction(7, 9) + slope * (turn + t0)) % 1
                        center = (Fraction(7, 9) + slope * t0 + Fraction(p * turn % q, q)) % 1
                        error = turn * (slope - pq)
                        self.assertEqual(phase, (center + error) % 1)
                        self.assertLessEqual(abs(error), Fraction(horizon, q * Q))
                    # Grid each of the q strips with spacing 1/M in turns.
                    for M in (1, q, 3 * q + 1):
                        half = Fraction(M * horizon, q * Q)
                        count = q * (1 + 2 * ceil(half))
                        self.assertLessEqual(count, 3 * (q + Fraction(M * horizon, Q)))


if __name__ == "__main__":
    unittest.main()
