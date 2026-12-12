"""Exact binary coding of the Cantor spectrum in Sections 9.2 and 10.5.

Prefixes are the fractional digits of lambda in (1, 2). A prefix specifies
an interval, never the irrational slope itself. All parameter comparisons
use integers or fractions. No Fourier coefficients are sampled here.

    python -m src.spectrum 23/10 --depth 24 --limit 4
"""

from dataclasses import dataclass
from fractions import Fraction
from itertools import islice
from numbers import Rational
from operator import index
from typing import Iterator, NamedTuple


def _fraction(value: Rational) -> Fraction:
    if not isinstance(value, Rational):
        raise TypeError("Pass exact rational parameters, e.g. Fraction(2, 3)")
    return Fraction(value)


def _digits(prefix: str) -> None:
    if not isinstance(prefix, str) or set(prefix) - {"0", "1"}:
        raise ValueError("A prefix must be a string of binary digits")


def slope_interval(prefix: str) -> tuple[Fraction, Fraction]:
    """Strict bounds for any coded irrational slope starting with prefix."""
    _digits(prefix)
    q = 1 << len(prefix)
    p = q + int(prefix or "0", 2)
    return Fraction(p, q), Fraction(p + 1, q)


def radical_inverse(n: int) -> Fraction:
    """The binary radical inverse v_n, e.g. v_6 = 0.011 in base two."""
    n = index(n)
    if n < 1:
        raise ValueError("Positions start at one")
    return Fraction(int(bin(n)[:1:-1], 2), 1 << n.bit_length())


def _rules(depth: int) -> Iterator[str | Fraction]:
    """Reserve each block starting at k^3. Ordinary positions give thresholds."""
    k = 1
    for n in range(1, depth + 1):
        if n == (k + 1)**3:
            k += 1
        offset = n - k**3
        if offset == 0:
            yield "1"
        elif offset <= k:
            yield "0"
        elif offset == k + 1:
            yield "control"
        elif offset == k + 2:
            yield "free"
        else:
            yield radical_inverse(n)


class _State(NamedTuple):
    # The feasible interval can be smaller than the control interval because
    # every ordinary one constrains x, even before the next control bit.
    lo: Fraction
    hi: Fraction
    left: Fraction
    right: Fraction

    def children(self, rule: str | Fraction) -> dict[str, "_State"]:
        if rule == "control":
            mid = (self.left + self.right) / 2
            choices = {}
            # Both encodings of a dyadic boundary belong to the fiber.
            if self.lo <= mid:
                choices["0"] = _State(self.lo, min(self.hi, mid), self.left, mid)
            if self.hi >= mid:
                choices["1"] = _State(max(self.lo, mid), self.hi, mid, self.right)
            return choices
        if rule == "free":
            return {"0": self, "1": self}
        if isinstance(rule, Fraction):
            choices = {"0": self}
            if rule <= self.hi:
                choices["1"] = self._replace(lo=max(self.lo, rule))
            return choices
        return {rule: self}


@dataclass(frozen=True)
class CantorSpectrum:
    """The map x -> 1 + 1/(alpha + x/2) for 0 <= x <= 2(1-alpha).

    Pass x to restrict a search to one fiber. With at_most=True search
    the entire compact set of fibers whose parameters are at most x.
    Omit x for the whole Cantor set.
    """

    alpha: Fraction = Fraction(2, 3)

    def __post_init__(self):
        alpha = _fraction(self.alpha)
        if not Fraction(1, 2) < alpha < 1:
            raise ValueError("Expected 1/2 < alpha < 1")
        object.__setattr__(self, "alpha", alpha)

    @property
    def c(self) -> Fraction:
        return 2 * (1 - self.alpha)

    def _parameter(self, x: Rational) -> Fraction:
        x = _fraction(x)
        if not 0 <= x <= self.c:
            raise ValueError(f"Expected 0 <= x <= {self.c}")
        return x

    def dimension(self, x: Rational) -> Fraction:
        """Response dimension at a point in the x fiber."""
        return 1 + 1 / (self.alpha + self._parameter(x) / 2)

    def fiber(self, dimension: Rational) -> Fraction:
        """Fiber parameter x and dimension of that fiber inside the Cantor set."""
        t = _fraction(dimension)
        if not 2 <= t <= 1 + 1 / self.alpha:
            raise ValueError("Dimension is outside [2, 1 + 1/alpha]")
        return 2 / (t - 1) - 2 * self.alpha

    def _state(self, prefix: str, x: Rational | None, at_most: bool) -> _State | None:
        _digits(prefix)
        hi = self.c if x is None else self._parameter(x)
        lo = Fraction(0) if x is None or at_most else hi
        state = _State(lo, hi, Fraction(0), self.c)
        for digit, rule in zip(prefix, _rules(len(prefix))):
            state = state.children(rule).get(digit)
            if state is None:
                return None
        return state

    def interval(self, prefix: str) -> tuple[Fraction, Fraction] | None:
        """All possible x after this prefix, as a closed interval or None."""
        state = self._state(prefix, None, False)
        return None if state is None else (state.lo, state.hi)

    def feasible(self, prefix: str, x: Rational | None = None, *,
                 at_most: bool = False) -> bool:
        """Decide whether a prefix extends to an infinite admissible word."""
        return self._state(prefix, x, at_most) is not None

    def prefixes(self, depth: int, x: Rational | None = None, *,
                 at_most: bool = False) -> Iterator[str]:
        """Yield every admissible length-depth prefix in lexicographic order.

        The enumeration can have exponentially many outputs. Limit it with
        itertools.islice if a few prefixes are enough.
        """
        depth = index(depth)
        if depth < 0:
            raise ValueError("Depth must be nonnegative")
        rules = list(_rules(depth))
        # Depth-first traversal reuses the current word instead of retaining
        # a copy of every partial prefix along a long branch.
        word = [""] * depth
        stack = [(0, "", self._state("", x, at_most))]
        while stack:
            length, digit, state = stack.pop()
            if length:
                word[length - 1] = digit
            if length == depth:
                yield "".join(word)
                continue
            for bit, child in reversed(state.children(rules[length]).items()):
                stack.append((length + 1, bit, child))

    def complete(self, prefix: str, depth: int, x: Rational | None = None, *,
                 at_most: bool = False) -> str:
        """Extend to depth using the representative from Section 10.5.

        Choose the smallest feasible x, then the terminating expansion
        of the remaining control fraction when possible. A remaining
        fraction of one forces all ones. All other optional digits are zero.
        """
        state = self._state(prefix, x, at_most)
        depth = index(depth)
        if state is None or depth < len(prefix):
            raise ValueError("Prefix infeasible or longer than requested depth")
        state = state._replace(hi=state.lo)
        word = [prefix]
        for rule in islice(_rules(depth), len(prefix), depth):
            choices = state.children(rule)
            digit = max(choices) if rule == "control" else min(choices)
            word.append(digit)
            state = choices[digit]
        return "".join(word)

    def resonant_indices(self, n: int, x: Rational | None = None, *,
                         at_most: bool = False) -> tuple[int, ...]:
        """Compute the grid indices p with min |p + 2**n lambda| <= 1/2.

        There are no rational slopes. The next bit therefore resolves all
        half-steps, even if a truncated prefix lands exactly on a half-step.
        """
        n = index(n)
        if n < 2:
            raise ValueError("The Fourier blocks start at n=2")
        grid = set()
        for word in self.prefixes(n + 1, x, at_most=at_most):
            grid.add(-((1 << n) + ((int(word, 2) + 1) >> 1)))
        return tuple(sorted(grid))


if __name__ == "__main__":
    from argparse import ArgumentParser

    parser = ArgumentParser(description=__doc__)
    parser.add_argument("dimension", type=Fraction, help="Target dimension, e.g. 23/10")
    parser.add_argument("--alpha", type=Fraction, default=Fraction(2, 3))
    parser.add_argument("--depth", type=int, default=24)
    parser.add_argument("--limit", type=int, default=4)
    args = parser.parse_args()
    try:
        spectrum = CantorSpectrum(args.alpha)
        target = spectrum.fiber(args.dimension)
        if args.limit < 1 or args.depth < 1:
            raise ValueError("Expected positive --limit and --depth")
    except ValueError as exc:
        parser.error(str(exc))
    print(f"alpha={spectrum.alpha}  response={args.dimension}  x={target}")
    for word in islice(spectrum.prefixes(args.depth, target), args.limit):
        lower, upper = slope_interval(word)
        print(f"{word}   {lower} < lambda < {upper}")
