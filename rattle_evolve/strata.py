"""Bounds on the best conditional sampling variance with lost binary pairings."""
from collections.abc import Iterable
from dataclasses import dataclass
from fractions import Fraction
from math import isqrt


@dataclass(frozen=True)
class Certificate:
    """Enclose the minimum over pairings. The upper endpoint uses hits."""

    lower: Fraction
    upper: Fraction
    hits: tuple[tuple[int, int], ...]


def bounds(strata: Iterable[tuple[int, int]], hits_a: int, hits_b: int) -> Certificate:
    """Bound the smallest first-order variance coefficient of a signed contrast.

    Each row contains counts at A and B in one stratum. Totals must be equal
    and positive. Only the overall event counts at A and B are known.
    Assumes independent draws within strata, continuous allocation and optimal
    binary proposals. See research/strata.md for the target and restrictions.
    """
    rows = [(a, b) for a, b in strata]
    for pair in [*rows, (hits_a, hits_b)]:
        for count in pair:
            if type(count) is not int:
                raise TypeError("counts must be integers")
            if count < 0:
                raise ValueError("negative count")
    n = sum(a for a, _ in rows)
    if not n or n != sum(b for _, b in rows) or max(hits_a, hits_b) > n:
        raise ValueError("incompatible margins")

    # Orient the event to minimize A misses plus B hits.
    complement = hits_a < hits_b
    x, z = (hits_a, n-hits_b) if complement else (n-hits_a, hits_b)
    caps = [min(a, b) for a, b in rows]
    allocation = [0] * len(rows)
    order = sorted((i for i, m in enumerate(caps) if m),
                   key=lambda i: Fraction(max(rows[i]), caps[i]), reverse=True)
    remaining = x + z
    scale = 10**16
    lo = Fraction()
    hi = 0
    for i in order:
        a, b = rows[i]
        m = caps[i]
        t = allocation[i] = min(m, remaining)
        remaining -= t
        # Chord below the concave root. The witness uses the actual root.
        lo += Fraction(isqrt(a*b*scale**2) * (m-t), m)
        rad = (a-t)*(b-t)*scale**2
        if rad:
            hi += isqrt(rad-1) + 1

    # First split the shared capacity, then distribute any excess on the
    # respective larger sides. Excess never makes a saturated row costly.
    hits = []
    main = min(x, sum(allocation))
    extra_a = x - main
    extra_b = remaining - extra_a
    for (a, b), t in zip(rows, allocation):
        misses = min(main, t)
        main -= misses
        events = t - misses
        da, db = min(extra_a, max(0, a-b)), min(extra_b, max(0, b-a))
        extra_a -= da
        extra_b -= db
        misses += da
        events += db
        hits.append((misses, b-events) if complement else (a-misses, events))
    if main or extra_a or extra_b:
        raise ArithmeticError("unassigned events")
    return Certificate((2*lo/(n*scale))**2, Fraction(2*hi, n*scale)**2, tuple(hits))
