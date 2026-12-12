"""Finite mixed-scale cover costs and dual masses for Section 8.

The input consists of *integer* indices of occupied half-open cells, not
floating-point slopes. Results enclose C_n, not the limiting dimension.
"""

from dataclasses import dataclass
from fractions import Fraction
from math import isqrt
from operator import index
from typing import Iterable


@dataclass(frozen=True)
class DyadicCover:
    """A cover and a matching lower certificate, both for the same n.

    Each (m, k) in cover denotes [k / 2**m, (k + 1) / 2**m).
    Each (k, mass) in masses places unnormalized mass in occupied leaf k.
    Dividing these masses by lower gives a probability for a nonempty input.
    """

    lower: Fraction
    upper: Fraction
    cover: tuple[tuple[int, int], ...]
    masses: tuple[tuple[int, Fraction], ...]


def _capacity(exponent: Fraction, bits: int) -> tuple[int, int]:
    """Floor and ceiling of 2**(bits + exponent), by integer comparisons."""
    whole, frac = divmod(exponent, 1)
    shift = bits + whole
    if not frac:
        return 1 << shift, 1 << shift

    # Read the first p binary digits of frac backwards. If a digit is d
    # and the exponent from the remaining digits is x, apply
    # 2**((d+x)/2) = sqrt(2**d * 2**x). Enclose the unknown tail in [1,2]
    # and round each square root outwards on a p-bit fixed-point grid.
    # This avoids creating integers proportional in size to the denominator.
    # Each step contracts by at most 1/sqrt(2) on [1,2]. The limit after
    # rescaling is irrational, so increasing p eventually gives one floor.
    p = shift + 8
    while True:
        digits = (frac.numerator << p) // frac.denominator
        lo, hi = 1 << p, 2 << p
        for _ in range(p):
            k = p + (digits & 1)
            lo = isqrt(lo << k)
            hi = isqrt(hi << k) + 1
            digits >>= 1
        floor = lo >> (p - shift)
        if floor == hi >> (p - shift):
            return floor, floor + 1
        p *= 2


def dyadic_cover(occupied: Iterable[int], n: int, s: Fraction = Fraction(2, 3),
                 *, bits: int = 48) -> DyadicCover:
    """Bound the level-n optimal cost for 0 < s < 1 and return witnesses.

    Example: dyadic_cover([0, 1, 2, 3, 15], n=4, s=Fraction(1, 2)).
    Duplicates are ignored and cells may lie in different unit intervals.
    Use an exact Fraction for s. The calculation
    optimizes costs rounded down to multiples of 2**(-bits), then evaluates
    the selected cover with rounded-up costs. The gap is bounded by the
    number of selected cells times 2**(-bits).
    """
    n, bits = index(n), index(bits)
    if n < 0 or bits < 0:
        raise ValueError("n and bits must be nonnegative")
    if not isinstance(s, Fraction):
        raise TypeError("Use an exact exponent, for example Fraction(2, 3)")
    if not 0 < s < 1:
        raise ValueError("s must lie strictly between zero and one")
    leaves = {index(k) for k in occupied}
    if not leaves:
        return DyadicCover(Fraction(0), Fraction(0), (), ())
    unit = 1 << bits
    costs = {k: unit for k in leaves}
    levels = [costs]
    caps = [(unit, unit)]
    # Height zero is the leaf level. All costs are integers in tick units.
    for height in range(1, n + 1):
        parent_sums = {}
        for k, cost in costs.items():
            parent_sums[k // 2] = parent_sums.get(k // 2, 0) + cost
        power = s * height
        # A capacity strictly larger than all leaf costs combined can
        # never be selected. Avoid large roots for very deep sparse trees.
        if power >= len(leaves).bit_length():
            cap = (len(leaves) + 1) * unit
            caps.append((cap, cap))
        else:
            caps.append(_capacity(power, bits))
        costs = {k: min(total, caps[-1][0]) for k, total in parent_sums.items()}
        levels.append(costs)

    lower = sum(costs.values())
    upper = 0
    cover = []
    masses = []
    # Route mass all the way to leaves, even below a purchased interval.
    stack = [(n, k, mass, False) for k, mass in costs.items()]
    while stack:
        height, k, mass, covered = stack.pop()
        if not covered and levels[height][k] == caps[height][0]:
            cover.append((n - height, k))
            upper += caps[height][1]
            covered = True
        if height == 0:
            if mass:
                masses.append((k, Fraction(mass, unit)))
            continue
        children = levels[height - 1]
        for child in (2 * k, 2 * k + 1):
            if child in children:
                share = min(mass, children[child])
                stack.append((height - 1, child, share, covered))
                mass -= share
    return DyadicCover(Fraction(lower, unit), Fraction(upper, unit),
                       tuple(sorted(cover)), tuple(sorted(masses)))
