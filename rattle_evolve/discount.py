"""Choose a common proportional discount and return exact feasible weights."""
from collections.abc import Iterable
from fractions import Fraction
from typing import NamedTuple, TypeAlias

from ._exact import _fraction

Number: TypeAlias = int | Fraction


class Allocation(NamedTuple):
    """Zero-based discounted indices and weights in the original input order."""

    chosen: tuple[int, ...]
    weights: tuple[Fraction, ...]


def _read(value: Number) -> Fraction:
    if type(value) not in (int, Fraction):
        raise TypeError("expected int or Fraction")
    return _fraction(value)


def _weights(h: list[Fraction], k: Fraction) -> tuple[Fraction, ...] | None:
    """Find a simplex point with h dot w <= 0 and k * ||w||² <= 1."""
    n = len(h)
    if sum(h) <= 0:
        return (Fraction(1, n),)*n
    z = sorted(h)
    if z[0] >= 0:
        count = z.count(0)
        if count < k:
            return None
        return tuple(Fraction(int(v == 0), count) for v in h)
    # The active prefix minimizes sum_i max(1 - t*h_i, 0)^2 over t >= 0.
    total = squares = Fraction(0)
    for v in z:
        if total > 0 and v*total >= squares:
            break
        total += v
        squares += v*v
    values = [max(squares-total*x, 0) for x in h]
    scale = sum(values)
    if k*sum(x*x for x in values) > scale*scale:
        return None
    return tuple(Fraction(x, scale) for x in values)


def select(costs: Iterable[Number], *, budget: int, discount: Number,
           minimum_count: Number, limit: Number) -> Allocation | None:
    """Can a fixed number of proportional reductions meet a weighted mean limit?

    Select exactly budget items to multiply by discount in (0,1]. Return a
    feasible choice and simplex weights with sum of squares <= 1/minimum_count.
    None proves infeasibility. Unsupported count thresholds raise ValueError.
    """
    r = tuple(map(_read, costs))
    q, k, target = map(_read, (discount, minimum_count, limit))
    n = len(r)
    if not n or min(r) < 0:
        raise ValueError("expected nonempty nonnegative costs")
    if type(budget) is not int or not 0 <= budget <= n:
        raise ValueError("budget must be an integer between zero and the item count")
    if not 0 < q <= 1 or not 1 <= k <= n:
        raise ValueError("invalid discount or minimum count")
    if (k//1+1-k)*(1+q) < 1-q:
        raise ValueError("fractional count outside the interval guarantee")
    ranked = sorted(range(n), key=r.__getitem__)
    for start in range(1 if budget == 0 or q == 1 else n-budget+1):
        chosen = tuple(ranked[start:start+budget])
        h = [x-target for x in r]
        for i in chosen:
            h[i] = q*r[i]-target
        w = _weights(h, k)
        if w is not None:
            return Allocation(chosen, w)
    return None
