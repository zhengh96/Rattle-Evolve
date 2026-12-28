"""Finite-population means and exact risk when two measurements train each predictor."""
from collections import defaultdict
from fractions import Fraction as F
from itertools import combinations
from math import comb


def _number(x):
    if type(x) is int:
        return F(x)
    if isinstance(x, F):
        return F(int(x.numerator), int(x.denominator))
    raise TypeError("use integers or fractions")


def _row(values, size=None):
    if type(values) not in (list, tuple):
        raise TypeError("pass an ordered list or tuple")
    if size is not None and len(values) != size:
        raise ValueError("need one prediction per population entry")
    return tuple(map(_number, values))


def estimate(size, observed, predict):
    """Use a uniform subset. Only its labels are needed, keyed by zero-based index."""
    if type(size) is not int or type(observed) is not dict:
        raise TypeError("expected integer size and a dictionary of measurements")
    n = len(observed)
    if not 3 <= n <= size or any(type(i) is not int or not 0 <= i < size for i in observed):
        raise ValueError("need at least three different valid indices")
    y = {i: _number(v) for i, v in observed.items()}
    total = F(0)
    for i, j in combinations(sorted(y), 2):
        p = _row(predict(i, j, y[i], y[j]), size)
        residual = sum(y[k] - p[k] for k in y if k != i and k != j)
        total += y[i] + y[j] + sum(p) - p[i] - p[j] + (size - 2)*residual/(n - 2)
    return total / (size * comb(n, 2))


def risks(labels, predict):
    """Offline only. Return the exact MSE of estimate for each sample size 3..N.

    predict(i, j, a, b) must be a fixed deterministic rule using only the two
    supplied labels and frozen auxiliary data. It must not read labels via a
    closure, or depend on the other sampled indices or the sample size.
    """
    y = _row(labels)
    size = len(y)
    if size < 3:
        raise ValueError("need at least three measurements")

    # Build one centered error per triple. Each contributes three pilot choices.
    h = defaultdict(F)
    for i, j in combinations(range(size), 2):
        p = _row(predict(i, j, y[i], y[j]), size)
        r = {k: v - p[k] for k, v in enumerate(y) if k != i and k != j}
        total = sum(r.values())
        for k, err in r.items():
            h[tuple(sorted((i, j, k)))] += ((size - 2)*err - total)/(3*size)

    # Invert the number of shared subsets to count each overlap exactly once.
    moments = []
    for t in range(4):
        totals = defaultdict(F)
        for triple, value in h.items():
            for part in combinations(triple, t):
                totals[part] += value
        moments.append(sum(v*v for v in totals.values()))
    by_overlap = [sum((-1)**(t-s)*comb(t, s)*moments[t] for t in range(s, 4))
                  for s in range(4)]

    curve = {}
    for n in range(3, size+1):
        second = sum(v*comb(n, 6-s)/comb(size, 6-s)
                     for s, v in enumerate(by_overlap) if 6-s <= n)
        curve[n] = second / comb(n, 3)**2
    return curve
