"""Finite samples of the base-eight Cantor example in paper/sections/random.tex.

Angles are in radians. A finite prefix does not prove dimension. Every finite
response is smooth, even on the exceptional slopes of the infinite series.
The seeded coefficients simulate the independent variables in the proof.
"""

from dataclasses import dataclass
from math import isqrt, sqrt
from operator import index

import numpy as np


ALPHA = 2 / 3


def resonant_indices(n: int) -> tuple[int, ...]:
    """Compute P_n exactly, including slopes very close to dyadic half-steps.

    An octal digit is 4e_j + 1_{j square}. No slope is dyadic, so rounding
    2**n times a slope needs exactly n+1 fractional bits. Each allowed
    prefix extends to a Cantor point and all its extensions round alike.
    """
    n = index(n)
    if n < 2:
        raise ValueError("The random blocks start at n=2")
    depth = n // 3 + 1
    prefixes = [1]
    for j in range(1, depth + 1):
        marker = int(isqrt(j) ** 2 == j)
        prefixes = [8 * value + marker + digit
                    for value in prefixes for digit in (0, 4)]
    shift = 3 * depth - n
    half = 1 << (shift - 1)
    return tuple(sorted({-((value + half) >> shift) for value in prefixes}))


def v(xi):
    """Third-channel transfer vector (i xi I - B)^(-1) e_3, last axis xyz."""
    s = 1j * np.asarray(xi, dtype=float)
    determinant = ((s + 6.92) * s + 12.096) * s + 1.12
    return np.stack((1.4 / determinant, (s + 1.12) / determinant,
                     ((s + 1) * (s + 1.12) - 1.4) / determinant), axis=-1)


@dataclass(frozen=True)
class Series:
    """One labelled Fourier prefix. Coefficients already include scale."""

    m1: np.ndarray
    m2: np.ndarray
    coefficients: np.ndarray
    scale: float

    @property
    def x_bound(self) -> float:
        """Uniform bound on |x| for this prefix AND any infinite completion.

        N_n <= 2**(n/3+1) by the prefix count. Hence the absolute coefficient
        sum in block n before rescaling is at most (2/n) 2**(-n/2), bounded
        by 2**(-n/2). The cos b and low modes contribute at most 1 + sqrt(2).
        All nonconstant coefficients of |D(i xi)|**2 in xi**2 are positive,
        giving |v_x| <= 1.4 / 1.12. A bound below 1 certifies the central branch.
        """
        return self.scale * 1.25 * (1 + sqrt(2) + 1 / (2 - sqrt(2)))

    def _evaluate(self, a, b, weights):
        a, b = np.broadcast_arrays(np.asarray(a, float), np.asarray(b, float))
        out = np.empty((a.size, weights.shape[1]))
        # Limit the phase matrix storage when sampling a dense torus grid.
        step = max(1, (1 << 18) // len(self.m1))
        for start in range(0, a.size, step):
            rows = slice(start, start + step)
            angle = a.flat[rows][:, None] * self.m1 + b.flat[rows][:, None] * self.m2
            out[rows] = np.einsum("ij,jk->ik", np.exp(1j * angle), weights).real
        return out.reshape(a.shape + (weights.shape[1],))

    def forcing(self, a, b):
        """Scaled scalar input with the broadcast shape of a and b."""
        return self._evaluate(a, b, self.coefficients[:, None])[..., 0]

    def response(self, a, b, slope: float):
        """Linear steady state U_lambda(a,b) with a final xyz axis."""
        weights = self.coefficients[:, None] * v(self.m1 + float(slope) * self.m2)
        return self._evaluate(a, b, weights)


def make_series(max_level: int = 10, *, seed: int = 0, low_modes: int | None = None,
                scale: float = 1 / 16) -> Series:
    """Sample blocks 2..max_level and low modes 1..low_modes (default max_level).

    A separate PCG64 stream for each block preserves old draws as either
    cutoff grows. Equal frequencies retain independent labels in (n,p,k)
    order. The default scale gives x_bound < 0.323 for every seed and slope.
    """
    max_level = index(max_level)
    low_modes = max_level if low_modes is None else index(low_modes)
    if not 2 <= max_level <= 62 or low_modes < 0:
        raise ValueError("Use 2 <= max_level <= 62 for int64 modes and low_modes >= 0")
    if not np.isfinite(scale) or scale <= 0:
        raise ValueError("scale must be finite and positive")

    def draw(level, size):
        stream = np.random.SeedSequence(seed, spawn_key=(level,))
        rng = np.random.Generator(np.random.PCG64(stream))
        z = rng.uniform(-1, 1, (size, 2))
        return z[:, 0] + 1j * z[:, 1]

    low = np.arange(1, low_modes + 1, dtype=np.int64)
    first = [np.array([0], dtype=np.int64), low]
    second = [np.array([1], dtype=np.int64), np.zeros_like(low)]
    coeffs = [np.array([1.0]), np.exp2(-low) * draw(0, low_modes)]
    for n in range(2, max_level + 1):
        q = 1 << n
        p = np.asarray(resonant_indices(n), dtype=np.int64)
        k = np.arange(1, n + 1, dtype=np.int64)
        b_n = q ** (-ALPHA) / (n * sqrt(len(p)))
        first.append((p[:, None] + k).ravel())
        second.append(np.full(n * len(p), q, dtype=np.int64))
        coeffs.append(b_n * np.tile(np.exp2(-k), len(p)) * draw(n, n * len(p)))
    return Series(np.concatenate(first), np.concatenate(second),
                  scale * np.concatenate(coeffs), scale)
