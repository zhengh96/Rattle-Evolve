"""Test a proposed variance reduction from conditional averaging on bounded data."""

from fractions import Fraction
from math import lcm

from ._exact import _fraction

Number = int | Fraction


def _number(value: Number) -> Fraction:
    if type(value) not in (int, Fraction):
        raise ValueError("use built-in integers or fractions for exact values")
    return _fraction(value)


def _ordered(values):
    if type(values) not in (list, tuple):
        raise ValueError("use an ordered list or tuple")
    return values


def first_rejection(
    observed: list[Number] | tuple[Number, ...],
    forecasts: list | tuple,
    *,
    fraction: Number,
    alpha: Number = Fraction(1, 20),
    stake: Number = 1,
    cells: int = 128,
) -> int | None:
    """Return the first prefix rejecting a bound on the variance of the conditional mean, or None.

    Test Var(E[Y|W]) <= fraction * Var(Y). Each forecast series must use
    only earlier data and the current retained information W. Fix all rules
    before observing the iid stream. See the guide for the sampling assumptions.
    """
    r, a, bet = map(_number, (fraction, alpha, stake))
    if not (0 <= r <= 1 and 0 < a < 1 and 0 < bet <= 4):
        raise ValueError("require fraction in [0,1], alpha in (0,1) and stake in (0,4]")
    if type(cells) is not int or cells < 1:
        raise ValueError("cells must be a positive integer")
    y = [_number(x) for x in _ordered(observed)]
    if any(x < 0 or x > 1 for x in y):
        raise ValueError("observations must lie in [0,1]")
    if not _ordered(forecasts):
        raise ValueError("supply at least one predictor")
    series = []
    for row in forecasts:
        if len(_ordered(row)) != len(y):
            raise ValueError("every predictor needs exactly one forecast per observation")
        estimates = [_number(x) for x in row]
        if any(not 0 <= g <= 1 or bet * max(g, 1 - g)**2 > 1 for g in estimates):
            raise ValueError("predictions must be in [0,1] and safe for the fixed stake")
        series.append(estimates)

    # Synchronize product denominators for every predictor and mean cell.
    # The closest possible mean in a closed cell can differ at each step.
    capitals = [[1] * cells for _ in series]
    threshold = a.denominator * len(series)
    slope = bet * (1 - r)
    for t, value in enumerate(y):
        intercepts = [1 - bet * (value - g[t])**2 for g in series]
        d = value.denominator
        width = d
        point = value.numerator * cells
        coefficient = slope / (d * cells)**2
        common = lcm(coefficient.denominator, *(x.denominator for x in intercepts))
        multiplier = int(common * coefficient)
        offsets = [int(common * x) for x in intercepts]
        threshold *= common
        passed = True
        for i in range(cells):
            distance = max(i * width - point, point - (i + 1) * width, 0)
            gain = multiplier * distance**2
            total = 0
            for prices, offset in zip(capitals, offsets, strict=True):
                prices[i] *= offset + gain
                total += prices[i]
            if a.numerator * total < threshold:
                passed = False
        if passed:
            return t + 1
    return None
