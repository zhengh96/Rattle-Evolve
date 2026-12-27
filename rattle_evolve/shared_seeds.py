"""Exact cost of ruling out a bidirectional signal with a fixed exception allowance."""
from fractions import Fraction
from typing import NamedTuple

from ._exact import _fraction


class Plan(NamedTuple):
    """Exclusive forward, exclusive reverse and joint draws, then cost and minima."""

    forward: int
    reverse: int
    shared: int
    cost: int
    each_required: int
    total_required: int


def _minimum(clean: Fraction, k: int, risk: Fraction, cap: int) -> int | None:
    """Invert the binomial lower tail by exact integer comparisons."""
    a, d = clean.as_integer_ratio()
    b = d - a

    def passes(n: int) -> bool:
        # term is C(n,j) b**j a**(n-j). All terms share denominator d**n.
        term = a**n
        total = term
        for j in range(1, k + 1):
            term = term * (n-j+1) * b // (j*a)
            total += term
        return total * risk.denominator <= risk.numerator * d**n

    if k >= cap:
        return None
    lo, hi = k, k+1
    while not passes(hi):
        if hi == cap:
            return None
        lo, hi = hi, min(2*hi, cap)
    while hi-lo > 1:
        mid = (lo+hi)//2
        if passes(mid):
            hi = mid
        else:
            lo = mid
    return hi


def plan(ceiling: Fraction, target: Fraction, exceptions: int, *,
         costs: tuple[int, int, int], max_seeds: int,
         risk: Fraction = Fraction(1, 20)) -> Plan | None:
    """Minimize cost subject to a hard cap on distinct independent seeds.

    Fix 0 < ceiling < target < 1 and risk in (0,1) as exact fractions.
    A seed is exceptional if any measured weight exceeds the ceiling. Veto
    exactly when at most exceptions seeds are exceptional. Costs are positive
    integers for forward only, reverse only and both. None means infeasible.
    See the guide for the composite null and independence assumptions.
    """
    if any(type(x) is not int and not isinstance(x, Fraction)
           for x in (ceiling, target, risk)):
        raise TypeError("supply exact fractions for ceiling, target and risk")
    s, t, alpha = map(_fraction, (ceiling, target, risk))
    if not 0 < s < t < 1 or not 0 < alpha < 1:
        raise ValueError("need 0 < ceiling < target < 1 and 0 < risk < 1")
    if type(costs) is not tuple or len(costs) != 3:
        raise TypeError("supply costs as a triple")
    if any(type(n) is not int for n in (*costs, exceptions, max_seeds)):
        raise TypeError("counts and prices must be integers")
    if min(costs) <= 0 or min(exceptions, max_seeds) < 0:
        raise ValueError("need positive prices and nonnegative counts")

    total = _minimum((1-t)/(1-s), exceptions, alpha, max_seeds)
    if total is None:
        return None
    each = _minimum((1-t)/(1-s*s/t), exceptions, alpha, total)
    if each is None:
        raise ArithmeticError("directional minimum exceeds the total minimum")

    # At a fixed joint count buy both directional deficits and fill any
    # remaining seed deficit on the cheaper side. Cost is piecewise linear.
    x, y, joint = costs
    low = max(0, 2*each - max_seeds)
    choices = []
    for h in (low, max(low, 2*each-total), each, total):
        f = r = max(0, each-h)
        extra = max(0, total-h-f-r)
        if x < y:
            f += extra
        else:
            r += extra
        choices.append((x*f+y*r+joint*h, f+r+h, f, r, h))
    price, _, f, r, h = min(choices)
    return Plan(f, r, h, price, each, total)
