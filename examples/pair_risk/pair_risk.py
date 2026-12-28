"""Exact stress test for randomly choosing between two pair estimators."""
from dataclasses import dataclass
from fractions import Fraction as Q
from itertools import combinations
from operator import index


@dataclass(frozen=True)
class Result:
    safe_share: Q
    rejected_share: Q | None
    residual: tuple[Q, ...] | None


def _negative_direction(d, h, e):
    """Exhibit x with d*x0^2 + 2*h*x0*x1 + e*x1^2 < 0, if one exists."""
    if d < 0:
        return 1, 0
    if e < 0:
        return 0, 1
    if d*e >= h*h:
        return None
    if d:
        return h, -d
    if e:
        return e, -h
    return 1, -1 if h > 0 else 1


def _normalize(x):
    if type(x) is Q:
        return Q(index(x.numerator), index(x.denominator))
    return x


def audit(n, weights, cap, steps):
    """Maximize the candidate estimator's coin probability on a 1/steps grid.

    The other estimator uses a uniform pair. Both use the same predictor and
    their own inclusion probabilities. The risk cap is relative to uniform
    for every vector of at most two nonzero residuals. Weights are nonnegative
    integers or Fractions in combinations(range(n), 2) order.
    """
    if type(n) is not int or n < 3 or type(steps) is not int or steps < 1:
        raise ValueError("need integer n >= 3 and positive integer steps")
    cap = _normalize(cap)
    if type(cap) not in (int, Q) or cap < 1:
        raise ValueError("cap must be an integer or Fraction at least 1")
    w = tuple(map(_normalize, weights))
    if len(w) != n*(n-1)//2 or any(type(x) not in (int,Q) or x < 0 for x in w):
        raise ValueError("supply a nonnegative exact weight for every pair")
    pairs = list(combinations(range(n),2))
    total = sum(w)
    degree = [Q(0)]*n
    for (i,j),v in zip(pairs,w):
        degree[i] += v
        degree[j] += v
    if not all(degree):
        raise ValueError("every item must have positive inclusion probability")

    # Covariance of the inverse-inclusion-weighted indicators, before /n^2.
    diag = [total/a-1 for a in degree]
    cross = [v*total/(degree[i]*degree[j])-1 for (i,j),v in zip(pairs,w)]
    uniform_diag = Q(n-2,2)
    uniform_cross = -uniform_diag/(n-1)

    def witness(k):
        t = Q(k,steps)
        scale = cap-1+t
        d = [scale*uniform_diag-t*x for x in diag]
        for (i,j),c in zip(pairs,cross):
            direction = _negative_direction(d[i],scale*uniform_cross-t*c,d[j])
            if direction is not None:
                r = [Q(0)]*n
                r[i],r[j] = map(Q,direction)
                return tuple(r)
        return None

    # Each residual gives an affine constraint containing the uniform end.
    lo,hi = 0,steps+1
    while hi-lo > 1:
        mid = (lo+hi)//2
        if witness(mid) is None:
            lo = mid
        else:
            hi = mid
    if lo == steps:
        return Result(Q(1),None,None)
    return Result(Q(lo,steps),Q(hi,steps),witness(hi))


if __name__ == "__main__":
    print(audit(4,[1,0,0,0,0,1],Q(5,4),100))
