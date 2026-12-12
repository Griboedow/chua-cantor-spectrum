"""Chebyshev predictors for Section 25. Polynomial coefficients run low to high.

Run python -m src.prediction for the two sampling-rate curves. The arithmetic
is for moderate orders. The asymptotic theorem assumes exact data.
"""

from math import cos, isfinite, pi, sin, sqrt
from numbers import Integral

import numpy as np
from numpy.polynomial import polynomial as poly


def rate(h, cutoff=0.25):
    """Return A_h, the m-th root limit, not a finite-record error."""
    if not (isfinite(h) and h > 0 and cutoff in (0, 0.25)):
        raise ValueError("use a positive finite step and cutoff 0 or 1/4")
    if cutoff == 0:
        return sin(min(h, pi/2))
    if h < pi/2:
        # Half the difference of the endpoint cosines via product to sum.
        return sqrt(sin(9*h/8) * sin(7*h/8))
    if h <= 8*pi/9:
        return cos(h/8)
    return -cos(h) if h < pi else 1.0


def residual(m, h, cutoff=0.25):
    """Monic P_m of (25.4), factored into real quadratics and possibly z."""
    if not isinstance(m, Integral) or m < 0:
        raise ValueError("m must be a nonnegative integer")
    a = rate(h, cutoff)
    # Minimum cosine on [cutoff*h, 2*h] for the two allowed bands.
    low = cos(2*h) if h < pi/2 else -1.0
    k = m // 2
    result = np.array([0., 1.] if m % 2 else [1.])
    for j in range(k):
        c = low + a*a*(1 + cos((2*j+1)*pi/(2*k)))
        result = poly.polymul(result, [1., -2*c, 1.])
    return result


def weights(m, h, cutoff=0.25, horizon=1):
    """Multiply X_0,...,X_(m-1) by these weights for X_(m+horizon-1)."""
    if not isinstance(horizon, Integral) or horizon < 1:
        raise ValueError("horizon must be a positive integer")
    if not isinstance(m, Integral) or m < 1:
        raise ValueError("m must be a positive integer")
    p = residual(m, h, cutoff)
    if horizon == 1:
        return -p[:-1]
    z_power = np.zeros(m + horizon)
    z_power[-1] = 1.
    _, remainder = poly.polydiv(z_power, p)
    return np.pad(remainder, (0, m - len(remainder)))


if __name__ == "__main__":
    print("step,full_band,central_gap")
    for step in (0.25, pi/4, pi/2, 8*pi/9, pi, 5*pi/4):
        print(f"{step:.10f},{rate(step, 0):.10f},{rate(step):.10f}")
