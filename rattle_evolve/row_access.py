"""Necessary draw budgets for a difference of two log normalizer ratios.

See research/row_access.md for the unknown base measures, allowed observations
and two alternative worlds. Passing this screen cannot certify an estimator.
"""
from fractions import Fraction as Q
from math import isqrt
from typing import NamedTuple


class Limits(NamedTuple):
    """Lower bounds on the common endpoint cap and on pooled additional draws."""
    endpoint_per_phase: int
    extra_total: int


def _number(x):
    if type(x) is int:
        return Q(x)
    if type(x) is Q and type(x.numerator) is int and type(x.denominator) is int:
        return x
    raise ValueError("use built-in integers or exact Fractions with integer components")


def _rates(pair, t):
    if type(pair) not in (list, tuple) or len(pair) != 2:
        raise ValueError("expected (overlap upper bound, shared moment lower bound)")
    h, j = map(_number, pair)
    if not (0 < h < 1-t and 0 <= j <= h):
        raise ValueError("need 0 < H_upper < 1 - tilt and 0 <= J_lower <= H_upper")
    extra = 1 - (t/(1-h))**2
    scale = 10**36
    g = Q(isqrt(extra.numerator * scale**2 // extra.denominator), scale)
    # The chord beneath sqrt(1 - (1-extra) x) on [0, 1].
    endpoint = (g + (1-g)*j)**2 / (1-t*t)
    return endpoint, extra


_SCALE = 10**36


def _power(rate, n):
    """Round each product down. The result can only weaken an exclusion."""
    base = rate.numerator * _SCALE // rate.denominator
    value = _SCALE
    while n:
        if n & 1:
            value = value * base // _SCALE
        base = base * base // _SCALE
        n >>= 1
    return Q(value, _SCALE)


def _first(rate, cutoff, initial=Q(1)):
    if initial <= cutoff:
        return 0
    if not 0 <= rate < 1:
        raise ArithmeticError("could not certify a contraction")
    low, high = 0, 1
    while initial * _power(rate, high) > cutoff:
        low, high = high, high * 2
    while low + 1 < high:
        mid = (low + high) // 2
        if initial * _power(rate, mid) > cutoff:
            low = mid
        else:
            high = mid
    return high


def audit(left, right, *, tilt, tolerance, per_phase, failure=Q(1,20)):
    """Bound the common cap for two phases under symmetric base perturbations.

    For each phase supply (H_upper, J_lower), with J_lower valid for both
    endpoints. Tolerance is in natural log units. Caller must admit both
    alternatives and provide independent rows with no hidden sampler output.
    The second bound counts extra draws across both phases given per_phase
    endpoint draws available in each. Zero extra means inconclusive.
    """
    t, eps, alpha = map(_number, (tilt, tolerance, failure))
    if type(per_phase) is not int or per_phase < 0:
        raise ValueError("per_phase must be a nonnegative built-in integer")
    if not (0 < t < 1 and 0 < alpha < Q(1,2)):
        raise ValueError("need 0 < tilt < 1 and 0 < failure < 1/2")
    if not 0 <= eps < 4*(t+t**3/3):
        raise ValueError("need a nonnegative tolerance below the certified shift")
    a, b = _rates(left, t)
    c, d = _rates(right, t)
    cutoff = 4*alpha*(1-alpha)
    return Limits(_first(a*c, cutoff),
                  _first(min(b,d), cutoff, _power(a*c, per_phase)))
