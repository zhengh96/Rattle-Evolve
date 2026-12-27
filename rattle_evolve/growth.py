"""Exact certificates for growth by addition on a geometric grid."""

from fractions import Fraction

from ._exact import _fraction


def _rational(x):
    if type(x) not in (int, Fraction):
        raise ValueError("use exact integers or fractions.Fraction")
    return _fraction(x)


def _parameters(base, gain):
    b, g = _rational(base), _rational(gain)
    if b <= 1 or g <= 0:
        raise ValueError("expected base > 1 and gain > 0")
    return b, g


def _step(t, b, g):
    t += g
    shifts = 0
    while t > 1:
        shifts += 1
        t /= b
    return t, shifts


def bounds(base, gain, steps):
    """Bound the long-run log-base growth per step, to width at most 1/steps.

    Add gain times the smallest integer power of base at least as large
    as the current positive value. Equality leaves the power unchanged.
    """
    b, g = _parameters(base, gain)
    if type(steps) is not int or steps <= 0:
        raise ValueError("steps must be a positive integer")
    t = Fraction(1)
    total = 0
    for _ in range(steps):
        t, k = _step(t, b, g)
        total += k
    return Fraction(total - int(t < 1), steps), Fraction(total, steps)


def periodic_rate(base, gain, start, shifts):
    """Check a normalized cycle. Return the exact rate or None on mismatch."""
    b, g = _parameters(base, gain)
    t = first = _rational(start)
    if not 1/b < t <= 1:
        raise ValueError("normalized start must lie in (1/base, 1]")
    if type(shifts) not in (tuple, list) or not shifts or any(
        type(k) is not int or k < 0 for k in shifts
    ):
        raise ValueError("expected a nonempty list or tuple of nonnegative integers")
    for expected in shifts:
        t, k = _step(t, b, g)
        if k != expected:
            return None
    return Fraction(sum(shifts), len(shifts)) if t == first else None


def invariant_rate(base, gain, lower, upper, steps):
    """Certify a shared shift sequence returning (lower, upper] into itself.

    The normalized state need never repeat. None leaves the rate unresolved.
    """
    b, g = _parameters(base, gain)
    lower, upper = _rational(lower), _rational(upper)
    lo, hi = lower, upper
    if not 1/b <= lo < hi <= 1:
        raise ValueError("expected 1/base <= lower < upper <= 1")
    if type(steps) is not int or steps <= 0:
        raise ValueError("steps must be a positive integer")
    total = 0
    for _ in range(steps):
        hi, k = _step(hi, b, g)
        lo = (lo + g) / b**k
        # The lower endpoint is excluded, so exact equality is safe.
        if lo < 1/b:
            return None
        total += k
    if lo < lower or hi > upper:
        return None
    return Fraction(total, steps)
