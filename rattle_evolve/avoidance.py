"""Sharp bounds for complete misses under stationary reversible sampling."""
from fractions import Fraction as Q
from math import comb
from typing import Sequence

from ._exact import _fraction


def _lift(prefix, cap):
    # Invert the refresh decomposition, then map x to cos(theta)=2x-1.
    runs = [Q(1), *prefix]
    block = [Q(0)]
    cos = [Q(1)]
    for j in range(1, len(runs)):
        cuts = sum(block[i] * runs[j-i] for i in range(1, j))
        block.append(runs[j] - (1-cap)*cuts)
        raw = block[j] / cap**(j-1)
        known = comb(2*j, j) + 2*sum(comb(2*j, j-i)*cos[i] for i in range(1, j))
        cos.append((4**j * raw - known)/2)
    return cos


def _extend(cos, horizon, sign):
    # Real Toeplitz prediction. Coefficients run from nearest to oldest.
    out = [Q(1)]
    coeff = []
    variance = Q(1)
    for j in range(1, horizon+1):
        center = sum((a*out[-1-i] for i,a in enumerate(coeff)), Q(0))
        v = cos[j] if j < len(cos) else center + sign*variance
        if abs(v-center) > variance:
            raise ValueError("prefix inconsistent with the spectral and probability constraints")
        if variance:
            reflection = (v-center)/variance
            coeff = [a-reflection*b for a,b in zip(coeff, reversed(coeff))] + [reflection]
            variance *= 1-reflection**2
        out.append(v)
    return out


def _evaluate(cos, cap):
    runs, block = [Q(1)], [Q(0)]
    for j in range(1, len(cos)):
        num = comb(2*j, j) + 2*sum(comb(2*j, j-i)*cos[i] for i in range(1, j+1))
        block.append(cap**(j-1) * num / 4**j)
        cuts = sum(block[i] * runs[j-i] for i in range(1, j))
        runs.append(block[j] + (1-cap)*cuts)
    return runs[-1]


def bounds(prefix: Sequence[int | Q], cap: Q, horizon: int) -> tuple[Q, Q]:
    """Bound the probability of missing an event at every step through horizon.

    prefix[j-1] is the exact stationary probability of j consecutive misses.
    The finite reversible transition must have nonconstant spectrum in [0,cap],
    with 0 < cap < 1. Use exact probabilities, never empirical frequencies.
    The horizon must be at least the number of supplied probabilities.
    Raises ValueError for invalid or incompatible input. Quadratic arithmetic
    cost in horizon, with additional cost for large integer numerators.
    """
    prefix = tuple(prefix)
    message = "use nonempty exact probabilities, fractional cap and valid horizon"
    if (type(horizon) is not int or not 1 <= len(prefix) <= horizon
            or type(cap) is not Q or any(type(v) not in (int, Q) for v in prefix)):
        raise ValueError(message)
    cap = _fraction(cap)
    prefix = tuple(map(_fraction, prefix))
    if not 0 < cap < 1 or any(not 0 <= v <= 1 for v in prefix):
        raise ValueError(message)
    cos = _lift(prefix, cap)
    lower = _evaluate(_extend(cos, horizon, -1), cap)
    upper = _evaluate(_extend(cos, horizon, 1), cap)
    return lower, upper
