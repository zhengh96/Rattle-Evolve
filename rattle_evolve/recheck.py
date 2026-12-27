"""Necessary expected row checks for a uniformly accurate scalar estimate."""
from collections.abc import Sequence
from fractions import Fraction
from operator import index

Group = tuple[Sequence[int], int]


def _sizes(groups: Sequence[Group]) -> list[tuple[int, int]]:
    if not isinstance(groups, Sequence):
        raise TypeError("pass a reusable sequence of (row IDs, edit count) pairs")
    seen = set()
    sizes = []
    for ids, k in groups:
        if not isinstance(ids, Sequence) or type(k) is not int:
            raise TypeError("expected a sequence of row IDs and an integer count")
        if not 1 <= k <= len(ids):
            raise ValueError("each edit count must be between one and its group size")
        for row in ids:
            if type(row) is not int or row < 0:
                raise ValueError("use nonnegative integer row IDs")
            if row in seen:
                raise ValueError("groups for the same direction must be disjoint")
            seen.add(row)
        sizes.append((len(ids), k))
    return sizes


def _hinges(n: int, k: int, error: Fraction):
    # Each term is weight * max(0, q - knot), where q is the probability
    # that the estimate falls on the vulnerable side of the reference.
    if error == 0:
        yield Fraction(0), Fraction(n - k + 1)
        return
    yield error, Fraction(n, k)
    if k == 1:
        return
    miss = Fraction(1)
    for j in range(n - k):
        miss *= Fraction(n - j - k, n - j)
        if miss <= error:
            break
        yield error / miss, Fraction(k - 1, k)


def minimum_checks(up: Sequence[Group], down: Sequence[Group], *,
                   error: Fraction = Fraction(1, 20)) -> Fraction:
    """Lower bound on expected distinct rows queried on the unchanged input.

    Each direction lists (row IDs, k) groups. For EVERY k-subset in a group
    there must be an allowed alternative differing only there, shifting the
    scalar target in that direction by STRICTLY MORE than the error tolerance.
    Preserve all free observations across alternatives. Give each row one ID.
    Overlap across directions is allowed. Within a direction it is rejected.

    Require failure probability <= error on every allowed input, counting
    refusals as failures. Supply the probability as a Fraction or integer.
    This function checks the grouping, not the scientific premise. A lower
    bound within budget cannot establish that the budget suffices.
    """
    if type(error) not in (int, Fraction):
        raise TypeError("use an exact rational error probability")
    # A Fraction can retain fixed-width integer components from its caller.
    error = Fraction(index(error.numerator), index(error.denominator))
    if not 0 <= error <= 1:
        raise ValueError("error probability must be in [0, 1]")
    rising = [term for n, k in _sizes(up) for term in _hinges(n, k, error)]
    falling = [(1-x, w) for n, k in _sizes(down) for x, w in _hinges(n, k, error)]

    # The cost is convex in p = Pr(estimate <= reference). Its leftmost
    # minimum occurs where the sum of the slope changes offsets the fall.
    slope = -sum((w for _, w in falling), Fraction(0))
    p = Fraction(0)
    for x, change in sorted(rising + falling):
        if slope >= 0:
            break
        p = x
        slope += change
    cost = sum((w * (p-x) for x, w in rising if x < p), Fraction(0))
    return cost + sum((w * (x-p) for x, w in falling if x > p), Fraction(0))
