"""Enclose the finite-sample Bennett root using exact rational operations."""
from collections import Counter
from collections.abc import Mapping, Set
from fractions import Fraction as Q
from typing import NamedTuple

from .distance import _precision, _rational


class Residual(NamedTuple):
    """Bounds on exp(scale) times the forward minus reverse occupancy sum."""
    lower: Q
    upper: Q
    scale: Q


def _exp_minus(x, bits):
    """Bracket exp(-x) for rational x >= 0. All rounding is outward."""
    if x == 0:
        return Q(1), Q(1)
    if x >= bits:  # exp(1) > 2
        return Q(0), Q(1, 1 << bits)
    shifts = 0
    while x > 1:
        x /= 2
        shifts += 1
    unit = 1 << (bits + shifts + 4)
    # Lower and upper Taylor sums at consecutive odd/even degrees.
    term = total = Q(1)
    n = 0
    while True:
        n += 1
        term *= x/n
        total -= term
        if term*unit <= 1:
            break
        n += 1
        term *= x/n
        total += term
    low = (unit*total)//1
    high = -((-unit*(total+term))//1)
    for _ in range(shifts):
        low = (low*low)//unit
        high = -((-high*high)//unit)
    return Q(low, unit), Q(high, unit)


def _inputs(forward, reverse, bits):
    _precision(bits)
    if any(isinstance(sample, (Mapping, Set)) for sample in (forward, reverse)):
        raise TypeError("pass individual samples with repeats, e.g. Counter.elements()")
    f = Counter(map(_rational, forward))
    r = Counter(map(_rational, reverse))
    if not f or not r:
        raise ValueError("both work samples must be nonempty")
    return f, r, Q(f.total(), r.total())


def _tails(counts):
    # For t = exp(-x), use t/(k+t) = t/k - t**2/(k*(k+t)).
    # Remove a whole leading order only when its exact coefficient vanishes.
    first = Counter()
    for (x, k), c in counts.items():
        first[x] += c/k
    for (x, k), c in counts.items():
        if c:
            if first[x]:
                yield x, x, k, c
            else:
                yield 2*x, x, k, -c/k


def _evaluate(f, r, ratio, delta, bits):
    # Turn near-one terms into exact counts minus small positive tails.
    counts = Counter()
    constant = Q(0)
    for group, sign, k in ((f, 1, ratio), (r, -1, 1/ratio)):
        for w, count in group.items():
            x = w-sign*delta
            if x == 0:
                constant += sign*count/(1+k)
            elif x > 0:
                counts[x, k] += sign*count
            else:
                constant += sign*count
                counts[-x, 1/k] -= sign*count
    tails = list(_tails(counts))
    scale = Q(0) if constant else min((p for p, _, _, _ in tails), default=Q(0))
    low = high = constant
    unit = 1 << bits
    for power, x, k, c in tails:
        a, b = _exp_minus(x, bits)
        left, right = (a, b) if power-scale == x else _exp_minus(power-scale, bits)
        # Bound the numerator and denominator independently. Round each
        # contribution to a common dyadic grid to bound denominator growth.
        l = left/(k+b)
        h = right/(k+a)
        if c < 0:
            l, h = h, l
        low += Q((unit*c*l)//1, unit)
        high -= Q((-unit*c*h)//1, unit)
    return Residual(low, high, scale)


def residual(forward, reverse, delta, *, bits=96):
    """Return a signed enclosure at delta, with a positive scaling factor."""
    return _evaluate(*_inputs(forward, reverse, bits), _rational(delta), bits)


def _width(value):
    w = _rational(value)
    if w <= 0:
        raise ValueError("width must be positive")
    return w


def bracket(forward, reverse, *, width=Q(1, 2**40), bits=96, steps=128):
    """Return rational endpoints or None if the requested width is unproved."""
    f, r, ratio = _inputs(forward, reverse, bits)
    width = _width(width)
    _precision(steps)
    lo, hi = min(min(f), -max(r)), max(max(f), -min(r))
    for _ in range(steps):
        if hi-lo <= width:
            break
        mid = (lo+hi)/2
        value = _evaluate(f, r, ratio, mid, bits)
        if value.upper <= 0:
            lo = mid
        if value.lower >= 0:
            hi = mid
        if value.lower < 0 < value.upper:
            # An exact root at the midpoint need not simplify symbolically.
            a, b = (lo+mid)/2, (hi+mid)/2
            if _evaluate(f, r, ratio, a, bits).upper <= 0:
                lo = a
            if _evaluate(f, r, ratio, b, bits).lower >= 0:
                hi = b
            if lo != a and hi != b:
                return None
    if hi-lo > width:
        return None
    return lo, hi


def verify(forward, reverse, endpoints, *, width=Q(1, 2**40), bits=96):
    """Recheck an interval without trusting its producer or replaying search."""
    f, r, ratio = _inputs(forward, reverse, bits)
    lo, hi = map(_rational, endpoints)
    width = _width(width)
    if not 0 <= hi-lo <= width:
        return False
    return ((lo <= min(min(f), -max(r)) or _evaluate(f, r, ratio, lo, bits).upper <= 0)
            and (hi >= max(max(f), -min(r)) or _evaluate(f, r, ratio, hi, bits).lower >= 0))
