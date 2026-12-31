"""Rule out bounded work changes on two equal-sized Bennett samples."""
from collections.abc import Mapping, Set
from fractions import Fraction as Q
from math import exp

from .bar import _exp_minus
from .distance import _precision, _rational


def _inputs(forward, reverse, radius, mean, kish, bits):
    _precision(bits)
    invalid = (Mapping, Set, bytes, bytearray, memoryview, str)
    if isinstance(forward, invalid) or isinstance(reverse, invalid):
        raise TypeError("pass individual works with their multiplicities")
    f, r = tuple(map(_rational, forward)), tuple(map(_rational, reverse))
    radius, mean, kish = map(_rational, (radius, mean, kish))
    if not f or len(f) != len(r):
        raise ValueError("use two nonempty samples of equal size")
    if radius < 0 or not 0 < mean < 1 or not 1 <= kish <= len(f):
        raise ValueError("require radius >= 0, 0 < mean < 1 and 1 <= kish <= sample size")
    return f, r, radius, mean*len(f), kish


def _cap(z, bits):
    """Round logistic(z) up to a dyadic, keeping the denominator small."""
    low, high = _exp_minus(abs(z), bits)
    upper = 1/(1+low) if z >= 0 else high/(1+high)
    scale = 1 << bits
    return Q(-((-upper*scale)//1), scale)


def _fails(caps, mass, kish):
    if sum(caps) < mass:
        return True
    # With no lower bounds we can scale to exactly mass without changing
    # the Kish size. Minimize the squared norm by clipping a common level.
    free, remaining, squares = len(caps), mass, 0
    for cap in sorted(caps):
        if cap*free >= remaining:
            return kish*(free*squares+remaining**2) > free*mass**2
        remaining -= cap
        squares += cap**2
        free -= 1
    return False


def _check(f, r, d, mass, kish, cut, bits):
    for works, center in ((f, cut), (r, -cut)):
        caps = [_cap(center+d-w, bits) for w in works]
        if not _fails(caps, mass, kish):
            return False
    return True


def verify(forward, reverse, cut, *, radius, mean, kish, bits=64):
    """Check one rational split. True excludes the simultaneous thresholds."""
    args = _inputs(forward, reverse, radius, mean, kish, bits)
    return _check(*args, _rational(cut), bits)


def _guess(z):
    if z >= 700:
        return 1.0
    if z <= -700:
        return 0.0
    return 1/(1+exp(-float(z)))


def find_cut(forward, reverse, *, radius, mean, kish, bits=64, steps=40):
    """Find a rational exclusion certificate or return None (inconclusive).

    Use reduced works in process signs. Each individual work can change by
    up to radius. Require both acceptance means >= mean and both Kish sizes
    >= kish at one balanced root. All inputs are ints or Fractions. Only
    bits and steps must be positive plain integers.
    """
    if type(steps) is not int or steps < 1:
        raise ValueError("steps must be a positive integer")
    f, r, d, mass, k = _inputs(forward, reverse, radius, mean, kish, bits)
    low = min(min(f), -max(r))-d
    high = max(max(f), -min(r))+d
    # Float comparisons only propose a split. A false guess may cost power.
    for _ in range(steps):
        c = (low+high)/2
        left = _fails([_guess(c+d-w) for w in f], float(mass), float(k))
        right = _fails([_guess(-c+d-w) for w in r], float(mass), float(k))
        if left and right:
            if _check(f, r, d, mass, k, c, bits):
                return c
            return None
        if left:
            low = c
        elif right:
            high = c
        else:
            return None
    return None
