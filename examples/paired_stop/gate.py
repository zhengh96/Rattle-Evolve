"""One-way exclusion for equal-count Bennett pilots with paired deletions.

Each pair is (forward work, reverse work in the same sign convention).
Supply n, RT, required one-sided mean, integer minimum Kish count (or None)
and whether every paired deletion must pass. Only use with fixed, equally
weighted rows and a separate balanced root for each table. A missing proof
never means approval. See PROOF.md for the exact scope.
"""
from fractions import Fraction as Q
import math
from operator import index


def _number(x):
    if type(x) not in (int, float, Q):
        raise TypeError("expected int, finite float or Fraction")
    if type(x) is float and not math.isfinite(x):
        raise ValueError("nonfinite input")
    if type(x) is Q:
        return Q(index(x.numerator), index(x.denominator))
    return Q(x)


def _setup(pairs, n, rt, mean, kish, delete_one):
    if type(n) is not int or type(delete_one) is not bool:
        raise TypeError("integer size and boolean deletion rule required")
    if kish is not None and type(kish) is not int:
        raise TypeError("expected integer Kish floor or None")
    rt, mean = _number(rt), _number(mean)
    if n < 2 or rt <= 0 or not 0 < mean < 1:
        raise ValueError("invalid size, RT or mean")
    if kish is not None and kish < 1:
        raise ValueError("nonpositive Kish floor")
    xy = [(_number(x), _number(y)) for x,y in pairs]
    if len(xy) > n:
        raise ValueError("more pairs than planned")
    if not delete_one or kish is None or kish < 2:
        return None
    if n < kish + 2:
        raise ValueError("need at least two known pairs at the boundary")
    s = (n-1)*mean
    if len(xy) != n-kish or s > 1:
        return None
    return tuple(zip(*xy)), rt, s, kish


def _upper(distance):
    # For z >= 0, exp(z) is at least its positive partial sum. Rounding
    # distance down first bounds the size of the rational intermediates.
    if distance < 0:
        raise ValueError("negative distance")
    scale = 1 << 76
    z = Q(int(min(distance, 1024)*scale), scale)
    squarings = 0
    while z > 16:
        z /= 2
        squarings += 1
    total = Q(1)
    for j in range(48,0,-1):
        total = 1 + z*total/j
    lower = int(total*scale)
    for _ in range(squarings):
        lower = lower*lower // scale
    return Q(scale, scale+lower)


def _short(side, rt, s, kish):
    if min(side) < 0:
        return False
    u = [_upper(x/rt) for x in side]
    a = sum(u)
    b = sum(t*t for t in u)
    # Strictly below s. The capped branch cannot be below s <= 1.
    slack = s - kish*a
    return slack > 0 and slack*slack > kish*(kish-1)*(a*a-b)


def _test(x, y, rt, s, kish, m):
    return (_short([v-m for v in x],rt,s,kish),
            _short([m-v for v in y],rt,s,kish))


def verifies(pairs, m, *, n, rt, mean, kish, delete_one):
    """Verify a separating root location, not the full-table BAR root."""
    args = _setup(pairs,n,rt,mean,kish,delete_one)
    m = _number(m)
    if args is None:
        return False
    (x,y),rt,s,kish = args
    return all(_test(x,y,rt,s,kish,m))


def witness(pairs, *, n, rt, mean, kish, delete_one, gap_only=False):
    """Return a rational separating location or None to continue measuring.

    With gap_only=True, replace each side by repetitions of its most
    favorable reading. This is a cheaper sufficient exclusion.
    """
    if type(gap_only) is not bool:
        raise TypeError("gap_only must be boolean")
    args = _setup(pairs,n,rt,mean,kish,delete_one)
    if args is None:
        return None
    (x,y),rt,s,kish = args
    lo, hi = max(y), min(x)
    if lo >= hi:
        return None
    if gap_only:
        x, y = (hi,)*len(x), (lo,)*len(y)
    for _ in range(1 if gap_only else 64):
        m = (lo+hi)/2
        left, right = _test(x,y,rt,s,kish,m)
        if left and right:
            return m
        if left:
            lo = m
        elif right:
            hi = m
        else:
            break
    return None
