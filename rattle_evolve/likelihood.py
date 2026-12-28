"""Exact finite ambiguity checks under equally sampled positive layer biases."""
from collections.abc import Sequence
from dataclasses import dataclass
from fractions import Fraction as Q
from math import prod

from ._exact import _fraction

Row = Sequence[int | Q]


@dataclass(frozen=True)
class Comparison:
    """Natural log likelihood loss bounds, product TV and two max/min spreads."""

    fit_gap: Q
    total_gap: Q
    trial_tv: Q
    fixed_spread: Q
    uniform_spread: Q


def _positive(x):
    if type(x) not in (int, Q):
        raise TypeError("use integers or Fractions")
    x = _fraction(x)
    if x <= 0:
        raise ValueError("strictly positive values required")
    return x


def _row(values, width, *, layer=False):
    v = tuple(map(_positive, values))
    if len(v) != width:
        raise ValueError("inconsistent row length")
    if layer:
        if v[0] != 1:
            raise ValueError("the first layer must have bias one")
        return v
    total = sum(v)
    return tuple(x / total for x in v)


def compare(bias: Sequence[Row], weights: Sequence[Row], omitted: Sequence[bool],
            new_bias: Row, new_weights: Row, odds: int | Q) -> Comparison:
    """Compare a new retained atom with its uniform cyclic mixture.

    One row per observed occurrence, equal sample counts per layer. The caller
    must justify the new distinguishable atoms and their invariant layer biases.
    Equal point likelihood on the observations gives no physical support check.
    """
    m, n, k = len(bias), len(new_bias), len(new_weights)
    if not m or not n or m % n or k < 2 or len(weights) != m or len(omitted) != m:
        raise ValueError("need equal-sized layers, aligned rows and at least two endpoints")
    if any(type(flag) is not bool for flag in omitted) or all(omitted):
        raise ValueError("use boolean flags and retain at least one observation")
    odds = _positive(odds)
    added = _row(new_bias, n, layer=True)
    hidden = _row(new_weights, k)
    t = m // n
    columns = [Q(0)] * n
    inside, outside = [Q(0)] * k, [Q(0)] * k
    worst = Q(1)
    for a, w, excluded in zip(bias, weights, omitted, strict=True):
        a = _row(a, n, layer=True)
        w = _row(w, k)
        total = sum(a)
        worst = max(worst, total / min(a))
        for i, x in enumerate(a):
            columns[i] += x / total
        group = inside if excluded else outside
        for j, x in enumerate(w):
            group[j] += x / total

    # A common balancing correction costs at most epsilon times the largest
    # surprise per observation. Bound ln(2) by 7/10 and round bits upwards.
    d = max(x - t for x in columns)
    bits = worst.numerator.bit_length() - worst.denominator.bit_length() + 1
    fit = d / (t + d) * m * bits * Q(7, 10)
    extra = [odds * x * columns[0] / y for x, y in zip(added, columns, strict=True)]
    total_gap = fit + t * sum(extra)
    # The fixed model dominates the mixture on its entire product support.
    tv = 1 - prod(1 - Q(k - 1, k) * x / (1 + x) for x in extra) ** t

    def spread(row):
        ratios = []
        for a, b, y in zip(inside, outside, row, strict=True):
            retained = b + odds * columns[0] * y
            ratios.append(retained / (retained + a))
        return max(ratios) / min(ratios)

    return Comparison(fit, total_gap, tv, spread(hidden), spread([Q(1, k)] * k))
