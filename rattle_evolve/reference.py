"""Compare a real nested square root with a rational interval."""
from .distance import _rational


def _nonnegative(x, b, d):
    """Decide x + b*sqrt(d) >= 0 after d has been checked."""
    if b >= 0:
        return x >= 0 or b*b*d >= x*x
    return x >= 0 and x*x >= b*b*d


def contains_root(lower, upper, *, a, b, d):
    """Whether the closed interval contains sqrt(a + b*sqrt(d)).

    All inputs must be int or Fraction. Raise ValueError for non-real roots
    or reversed endpoints. No floating-point square root is evaluated.
    """
    lo, hi, a, b, d = map(_rational, (lower, upper, a, b, d))
    if lo > hi:
        raise ValueError("reversed interval")
    if d < 0 or not _nonnegative(a, b, d):
        raise ValueError("reference is not real")
    if hi < 0:
        return False
    return ((lo <= 0 or _nonnegative(a-lo*lo, b, d))
            and _nonnegative(hi*hi-a, -b, d))
