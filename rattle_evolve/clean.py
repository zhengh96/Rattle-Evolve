"""Tight inspection budgets for a binary total on an unchanged reference."""
from fractions import Fraction
from math import comb
from typing import NamedTuple

from ._exact import _fraction


class Plan(NamedTuple):
    """Each atom gives checks among reference zeros, checks among ones and probability."""

    mixture: tuple[tuple[int, int, Fraction], ...]

    @property
    def budget(self) -> int:
        return max(i + j for i, j, _ in self.mixture)

    @property
    def expected(self) -> Fraction:
        return sum(((i + j) * w for i, j, w in self.mixture), Fraction())


def _required(n: int, gap: int, risk: Fraction) -> Fraction:
    """Invert the piecewise linear extension of the zero-hit probability."""
    if n < gap:
        return Fraction()
    if risk == 0:
        return Fraction(n - gap + 1)
    threshold = risk * comb(n, gap)
    # At lo the number of hidden subsets is too large. At hi it is safe.
    lo, hi = 0, n - gap + 1
    while lo + 1 < hi:
        mid = (lo + hi) // 2
        if comb(n - mid, gap) > threshold:
            lo = mid
        else:
            hi = mid
    excess = comb(n - lo, gap) - threshold
    return lo + excess / comb(n - lo - 1, gap - 1)


def plan(zeros: int, ones: int, gap: int, *, risk: int | Fraction = Fraction(1, 20)) -> Plan:
    """Minimize the hard check budget when all matching panels must be accepted.

    A false acceptance retains a binary count wrong by at least gap.
    For each fixed value of the free information, require the risk limit
    for every current labeling. Each check reveals exactly one label.
    Draw one atom at its exact probability and sample uniformly without
    replacement within each class. Accept only if every sampled label
    matches. The guarantee averages over both steps of randomization.
    """
    if any(type(v) is not int for v in (zeros, ones, gap)):
        raise TypeError("supply integer counts")
    if min(zeros, ones) < 0 or not 1 <= gap <= zeros + ones:
        raise ValueError("need nonnegative class counts and a gap from one through their sum")
    if type(risk) is not int and not isinstance(risk, Fraction):
        raise TypeError("supply risk as an integer or Fraction")
    alpha = _fraction(risk)
    if not 0 <= alpha < 1:
        raise ValueError("risk must be in [0, 1)")
    x = _required(zeros, gap, alpha)
    y = _required(ones, gap, alpha)
    i, j = int(x), int(y)
    p, q = x - i, y - j
    # Put the two round-up events at opposite ends of a uniform interval.
    overlap = max(Fraction(), p + q - 1)
    atoms = ((i, j, 1 - p - q + overlap), (i + 1, j, p - overlap),
             (i, j + 1, q - overlap), (i + 1, j + 1, overlap))
    return Plan(tuple(atom for atom in atoms if atom[2] > 0))
