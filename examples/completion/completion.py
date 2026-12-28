"""Can a fixed auxiliary prediction save measurements? Exact finite-table audit."""
from bisect import bisect_left
from dataclasses import dataclass
from fractions import Fraction as F


@dataclass(frozen=True)
class Result:
    decision: str
    best: tuple
    adverse: tuple


def _number(x):
    if type(x) is int:
        return F(x)
    if isinstance(x, F):
        return F(int(x.numerator), int(x.denominator))
    raise TypeError("use integers or fractions")


def _scatter(x):
    return sum(v*v for v in x) - sum(x)**2 / len(x)


def _closest(intervals):
    # Minimize over the center. The half derivative is monotone and linear
    # between knots. A flat segment can have multiple minimizing centers.
    def clip(c):
        return tuple(max(l, min(c, r)) for l,r in intervals)

    def slope(c):
        return len(intervals)*c - sum(clip(c))

    knots = sorted({v for pair in intervals for v in pair})
    i = bisect_left(knots, 0, key=slope)
    right = knots[i]
    sr = slope(right)
    if sr == 0:
        return clip(right)
    left = knots[i-1]
    sl = slope(left)
    return clip(left - sl*(right-left)/(sr-sl))


def _farthest(intervals, free, width):
    # At fixed number of upper endpoints the sum is fixed. Each switch
    # adds width*(2*lower + width) to the sum of squares.
    z = [l for l,_ in intervals]
    order = sorted(free, key=z.__getitem__, reverse=True)
    total = sum(z)
    squares = sum(v*v for v in z)
    count, maximum = 0, _scatter(z)
    for j,i in enumerate(order,1):
        total += width
        squares += width*(2*z[i]+width)
        score = squares - total**2/len(z)
        if score > maximum:
            count, maximum = j, score
    for i in order[:count]:
        z[i] += width
    return tuple(z)


def audit(prediction, observed, corrected, direct, *, domain):
    """Compare uniform sampling risks on every completion of a partial table.

    Supply frozen predictions, a dict from zero-based indices to measured
    values, two integer sample sizes and domain="real" or "unit" ([0,1]).
    The returned witnesses are completed response vectors in the input order.
    """
    if type(prediction) not in (list, tuple) or type(observed) is not dict:
        raise TypeError("expected ordered predictions and a dictionary")
    if type(corrected) is not int or type(direct) is not int:
        raise TypeError("use integer budgets")
    n = len(prediction)
    if not 0 < corrected < direct < n:
        raise ValueError("require 0 < corrected < direct < population size")
    if domain not in ("unit", "real"):
        raise ValueError("specify unit or real")
    if any(type(i) is not int or not 0 <= i < n for i in observed):
        raise ValueError("invalid observation index")
    g = tuple(map(_number, prediction))
    y = {i:_number(v) for i,v in observed.items()}
    if domain == "unit" and any(not 0 <= v <= 1 for v in y.values()):
        raise ValueError("observation outside [0,1]")

    k = F(corrected*(n-direct), direct*(n-corrected))
    w = 1-k
    threshold = k*_scatter(g)
    fixed = {i:w*v-g[i] for i,v in y.items()}
    free = [i for i in range(n) if i not in fixed]
    if domain == "unit":
        intervals = [(fixed[i],fixed[i]) if i in fixed else (-p,w-p)
                     for i,p in enumerate(g)]
        lo = _closest(intervals)
        hi = _farthest(intervals,free,w)
    else:
        center = sum(fixed.values(),F())/max(1,len(fixed))
        lo = tuple(fixed.get(i,center) for i in range(n))
        hi = list(lo)
        if free:
            # Shift one element away from the mean. The increase in
            # scatter is (1-1/n)*4*(threshold+1)^2 > threshold.
            hi[free[0]] += 2*(threshold+1)

    def decode(z):
        return tuple((v+p)/w for v,p in zip(z,g))

    decision = ("reject" if _scatter(lo)>threshold else
                "pass" if _scatter(hi)<=threshold else "open")
    return Result(decision, decode(lo), decode(hi))
