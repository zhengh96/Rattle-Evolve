"""How much earlier could any admissible binary prefix test have stopped?"""
from fractions import Fraction
from typing import NamedTuple

from ._exact import _fraction


class Audit(NamedTuple):
    """Exact null risk, actual answer, receipts used and trace-specific minimum."""

    risk: Fraction
    positive: bool
    receipts: int
    earliest: int


def _binomial(n: int, a: int, b: int) -> list[int]:
    """Numerators with denominator (a+b)**n."""
    weights = [b**n]
    for j in range(n):
        weights.append(weights[-1] * (n-j) * a // ((j+1)*b))
    return weights


def _frontier(n: int, r: int, a: int, b: int, limit: int) -> list[int]:
    # For every prefix length, find the smallest threshold that can fit
    # alongside the mandatory full-count event. k+1 disables that look.
    spare = limit - sum(_binomial(n, a, b)[r:])
    if spare < 0:
        raise ValueError("the required terminal event alone exceeds the risk limit")
    cuts = []
    for k in range(1, n+1):
        prefix = _binomial(k, a, b)
        suffix = _binomial(n-k, a, b)
        threshold = min(k+1, r)
        extra = cumulative = j = 0
        for hits in range(threshold-1, 0, -1):
            while j < len(suffix) and hits+j < r:
                cumulative += suffix[j]
                j += 1
            extra += prefix[hits] * cumulative
            if extra > spare:
                break
            threshold = hits
        cuts.append(threshold)
    return cuts


def _risk(cuts: list[int], a: int, b: int) -> Fraction:
    # Surviving mass after each launch ID, including the mandatory look.
    alive = [1]
    for cut in cuts:
        src = [0, *alive, 0]
        alive = [b*src[s+1] + a*src[s] for s in range(min(cut, len(alive)+1))]
    return 1 - Fraction(sum(alive), (a+b)**len(cuts))


def audit(bits: tuple[int, ...], arrivals: tuple[int, ...],
          extra: tuple[tuple[int, int], ...], *, required: int,
          null: Fraction = Fraction(1, 2), risk: Fraction = Fraction(1, 20)) -> Audit:
    """Audit a complete log, using one-based launch IDs in receipt order.

    A positive answer requires at least 'required' total ones OR any (k,b)
    in extra with at least b ones among IDs 1..k. Fix this test before use.
    The lower bound 'earliest' can select a different rule on every log.
    It is never a deployable stopping policy. See research/headroom.md.
    """
    if any(type(t) is not tuple for t in (bits, arrivals, extra)):
        raise TypeError("supply tuples")
    n = len(bits)
    if type(required) is not int or not 1 <= required <= n:
        raise ValueError("invalid required count")
    if any(type(x) is not int or x not in (0, 1) for x in bits):
        raise ValueError("expected binary outcomes in launch order")
    if (any(type(i) is not int for i in arrivals)
            or sorted(arrivals) != list(range(1, n+1))):
        raise ValueError("expected a permutation of launch IDs from 1 through n")
    cuts = list(range(2, n+2))
    cuts[-1] = required
    for look in extra:
        if type(look) is not tuple or len(look) != 2:
            raise ValueError("each look needs a prefix length and a hit count")
        k, h = look
        if type(k) is not int or type(h) is not int or not 1 <= h <= k <= n:
            raise ValueError("require integer 1 <= hits <= prefix <= n")
        cuts[k-1] = min(cuts[k-1], h)
    if any(not isinstance(v, Fraction) for v in (null, risk)):
        raise TypeError("use exact fractions for null and risk")
    p, level = _fraction(null), _fraction(risk)
    if not (0 < p < 1 and 0 < level < 1):
        raise ValueError("null and risk must be strictly between zero and one")
    a, den = p.as_integer_ratio()
    value = _risk(cuts, a, den-a)
    if value > level:
        raise ValueError("the combined test exceeds the risk limit")
    frontier = _frontier(n, required, a, den-a, int(level * den**n))
    known = [None] * n
    earliest = None
    for t, i in enumerate(arrivals, 1):
        known[i-1] = bits[i-1]
        hits = misses = 0
        yes = possible = witness = False
        for k, x in enumerate(known, 1):
            hits += x == 1
            misses += x == 0
            yes |= hits >= cuts[k-1]
            possible |= k-misses >= cuts[k-1]
            witness |= hits >= frontier[k-1]
        if earliest is None and (witness or n-misses < required):
            earliest = t
        if yes or not possible:
            if earliest is None:
                raise ArithmeticError("observed decision beats its lower bound")
            return Audit(value, yes, t, earliest)
    raise ArithmeticError("incomplete decision")
