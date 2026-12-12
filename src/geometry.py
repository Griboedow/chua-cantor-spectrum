"""Finite evaluations of the Cantor-slope construction and its torus drive.

Use Fraction inputs to probe thin gaps or high address digits. The slope
correction is returned separately from phi, since adding the two in binary64
can erase all but the first correction. The designed local state does not
include any return terms. The global forcing is an input to the ODE.
"""

from fractions import Fraction
from math import comb, cos, factorial, fsum, pi, remainder, sqrt, tau
from typing import Iterable, Iterator

PHI = (1 + sqrt(5)) / 2
SIGMA = 1e-6
ETA = 1e-18
C = complex(0.5, sqrt(2 ** (-4 / 3) - 0.25))
Number = int | float | Fraction
Interval = tuple[Fraction, Fraction]


def _gap(left: Fraction, right: Fraction, level: int) -> Interval:
    half = Fraction(1, 2 * 4**level)
    mid = (left + right) / 2
    return mid - half, mid + half


def cylinder(bits: Iterable[int]) -> Interval:
    """Closed interval after the specified Smith–Volterra address prefix."""
    left, right = Fraction(0), Fraction(1)
    for level, bit in enumerate(bits, 1):
        a, b = _gap(left, right, level)
        if bit == 0:
            right = a
        elif bit == 1:
            left = b
        else:
            raise ValueError("Address digits must be zero or one")
    return left, right


def gap(bits: Iterable[int] = ()) -> Interval:
    """Endpoints of the next open gap inside this cylinder."""
    bits = tuple(bits)
    return _gap(*cylinder(bits), len(bits) + 1)


def _address(r: Fraction, levels: int) -> Iterator[int | Interval]:
    """Yield address digits until an open gap or the requested depth."""
    left, right = Fraction(0), Fraction(1)
    for level in range(1, levels + 1):
        a, b = _gap(left, right, level)
        if r <= a:
            right = a
            yield 0
        elif r >= b:
            left = b
            yield 1
        else:
            yield a, b
            break


def angle_offset(r: Number, terms: int = 4) -> Fraction:
    """Truncate psi(r)-phi at j=terms. Cubic interpolation on each open gap.

    All returned corrections are rational, including for cuts beyond the
    exponent range of floats. The largest denominator needs at least
    16*(terms+1)! bits for a nonzero final digit. Keep terms small.
    """
    if terms < 1:
        raise ValueError("At least one slope term is required")
    r = Fraction(r)
    weights = {j*j: Fraction(1, 1 << (16*factorial(j+1)))
               for j in range(1, terms+1)}
    total = Fraction(0)
    for n, bit in enumerate(_address(r, terms*terms), 1):
        if isinstance(bit, tuple):
            # The left endpoint has tail 0,1,1,..., the right 1,0,0,...
            a, b = bit
            u = (r - a) / (b - a)
            t = u*u*(3 - 2*u)
            below = sum((v for k, v in weights.items() if k > n), Fraction(0))
            return total + (1 - t)*below + t*weights.get(n, 0)
        if bit and n in weights:
            total += weights[n]
    return total


def koch(t: Number, depth: int = 56) -> complex:
    """Binary two-map anti-similar arc, with chord interpolation at depth."""
    if depth < 0:
        raise ValueError("Depth cannot be negative")
    if not 0 <= t <= 1:
        raise ValueError("Arc parameter must lie in the unit interval")
    t = Fraction(t)
    # The current map is z -> origin + scale * conj^level(z).
    origin, scale = 0j, 1+0j
    for level in range(depth):
        if t == 0 or t == 1:
            break
        c = C.conjugate() if level % 2 else C
        t *= 2
        if t >= 1:
            t -= 1
            origin += scale*c
            scale *= 1-c
        else:
            scale *= c
    return origin + scale*float(t)


def cantor_curve(r: Number, depth: int = 56) -> complex:
    """Retain the arc on E, join gaps linearly and extend by constants.

    Undetected gaps have length at most 4^(-depth-1), so their additional
    error is bounded by the arc's oscillation on intervals of that length.
    Both this and the chord error vanish as the depth increases.
    """
    r = min(Fraction(1), max(Fraction(0), Fraction(r)))
    for bit in _address(r, depth):
        if isinstance(bit, tuple):
            a, b = bit
            u = float((r-a)/(b-a))
            return (1-u)*koch(a, depth) + u*koch(b, depth)
    return koch(r, depth)


def s9(t: float) -> float:
    """P(Binomial(9,t) >= 5), extended by 0 to the left and 1 to the right."""
    if t <= 0:
        return 0.0
    if t >= 1:
        return 1.0
    return fsum(comb(9, j)*t**j*(1-t)**(9-j) for j in range(5, 10))


def cutoff(t: float) -> float:
    """The compactly supported C^4 cutoff chi."""
    return s9(t+1)*s9(2-t)


def _cutoff_jet(t: float) -> tuple[float, float, float, float]:
    if not -1 < t < 2:
        return (0., 0., 0., 0.)
    if 0 <= t <= 1:
        return (1., 0., 0., 0.)
    u, sign = (t+1, 1) if t < 0 else (2-t, -1)
    p, q = u*(1-u), 1-2*u
    return (s9(u), sign*630*p**4, 2520*p**3*q,
            sign*2520*p**2*(3*q*q-2*p))


def x_jet(s: float, r: Number, depth: int = 56) -> tuple[float, ...]:
    """Values of X, DX, D^2 X, D^3 X in the chart, D = sigma^(-1) d/ds."""
    if not (-1 < s < 2 and -1 < r < 2):
        return (0., 0., 0., 0.)
    k = cantor_curve(r, depth)
    poly = (s**3 + s*k.real + k.imag, 3*s**2 + k.real, 6*s, 6.)
    chi = _cutoff_jet(s)
    factor = ETA * cutoff(float(r))
    return tuple(
        factor * SIGMA**(3-j) * fsum(
            comb(j, i)*chi[i]*poly[j-i] for i in range(j+1)
        )
        for j in range(4)
    )


def target_state(s: float, r: Number, depth: int = 56) -> tuple[float, float, float]:
    """Designed local state (X,Y,Z), before adding any return terms."""
    x, dx, ddx, _ = x_jet(s, r, depth)
    y = (dx + 1.12*x) / 1.4
    z = (ddx + 1.12*dx) / 1.4 - x + y
    return x, y, z


def raw_input(s: float, r: Number, depth: int = 56) -> float:
    """Third-channel forcing D(sigma^(-1) d/ds)X/1.4 in local coordinates."""
    x, dx, ddx, dddx = x_jet(s, r, depth)
    return fsum((dddx, 6.92*ddx, 12.096*dx, 1.12*x))/1.4


def forcing(theta1: float, theta2: float) -> float:
    """Approximate the global scalar drive at two torus angles in radians.

    The six translated patches alternate in sign. The tiny cosine background
    can round away inside a patch. Phase errors are amplified by 1/SIGMA
    before the Hölder curve is evaluated, so pass small, reduced angles
    when possible. This binary64 evaluation uses 4 slope terms and 56
    levels of the curve. It cannot resolve the infinite Cantor set.
    """
    background = ETA * SIGMA**5 * (cos(theta1) + cos(theta2))
    s = remainder(theta1, tau) / SIGMA
    if not -1 < s < 2:
        return background
    # Each support lies within 6*SIGMA of its second-angle center.
    # A negative copy index has the same parity as its residue modulo 6.
    y = remainder(theta2, tau)
    copy = round(y / (pi/3))
    y -= copy * (pi/3)
    if abs(y) > 6*SIGMA:
        return background
    # Invert y/sigma = r + s*psi(r). Keep the offset from phi separate.
    # The first update moves < 1e-9 and the contraction factor is < 2e-6.
    base = y/SIGMA - s*PHI
    r = base
    for _ in range(3):
        r = base - s*float(angle_offset(r))
    sign = -1 if copy % 2 else 1
    return background + sign * raw_input(s, r)
