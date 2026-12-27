"""Exact leave-one-pilot risk differences for fixed historical pooling rules."""

from collections.abc import Iterable
from fractions import Fraction

from ._exact import _fraction

Scalar = int | Fraction
Pair = tuple[Scalar, Scalar] | list[Scalar]


def _value(x: Scalar) -> Fraction:
    if type(x) not in (int, Fraction):
        raise TypeError("expected an int or fractions.Fraction")
    return _fraction(x)


def _weight(x: Scalar) -> Fraction:
    a = _value(x)
    if not 0 <= a <= 1:
        raise ValueError("weight must lie in [0, 1]")
    return a


def _pair(values: Pair) -> tuple[Fraction, Fraction]:
    if not isinstance(values, (tuple, list)):
        raise TypeError("expected a tuple or list")
    if len(values) != 2:
        raise ValueError("expected two entries")
    return _value(values[0]), _value(values[1])


def _score(rows: Iterable[tuple[Fraction, Fraction]]) -> Fraction:
    # A row holds a raw value d and the change k in its prediction.
    # The raw residual is (n*d - sum(d)) / (n - 1).
    total = shift = cross = squares = Fraction()
    n = 0
    for d, k in rows:
        n += 1
        total += d
        shift += k
        cross += k * d
        squares += k * k
    if n < 2:
        raise ValueError("at least two current observations required")
    return (squares + 2 * (n * cross - total * shift) / (n - 1)) / n


def excess(current: Iterable[Scalar], history: Scalar, weight: Scalar) -> Fraction:
    """Average squared loss change when each pilot borrows a fixed history.

    Each pilot predicts the other readings' mean. Positive means worse.
    The weight is the fraction assigned to history. Supply exact numbers.
    """
    h, a = _value(history), _weight(weight)
    return _score((x, a * (h - x)) for x in map(_value, current))


def paired_excess(pairs: Iterable[Pair], history: Pair, weights: Pair) -> Fraction:
    """Score the left-minus-right prediction, retaining the recorded pairing.

    Each side has its own fixed historical value and weight. Use a whole
    pair as the pilot and the remaining pairs as the reference.
    """
    h, g = _pair(history)
    a, b = map(_weight, _pair(weights))
    return _score((x - y, a * (h - x) - b * (g - y)) for x, y in map(_pair, pairs))
