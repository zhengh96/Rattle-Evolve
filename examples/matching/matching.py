"""Compare a run's own choice with a choice made by a different, non-target run."""
from collections.abc import Mapping, Set
from fractions import Fraction
from typing import NamedTuple


class Audit(NamedTuple):
    own: Fraction
    target: Fraction
    distinct: Fraction
    shuffle: Fraction


def _rational(value):
    if type(value) is int:
        return Fraction(value)
    if isinstance(value, Fraction):
        return Fraction(int(value.numerator), int(value.denominator))
    raise TypeError("expected integers or fractions")


def _ordered(values):
    if isinstance(values, (Mapping, Set, str, bytes, bytearray, memoryview)):
        raise TypeError("provide an ordered sequence or iterator of values")
    return values


def audit(targets, predictions):
    """Row i, column k is run i's prediction under the action chosen on run k.

    Within one comparable group, require every action to be feasible on every
    row and chosen using just the corresponding pilot and frozen information.
    Each row has one reference outcome. The reference for row i is always a
    different row j. The distinct comparison uses k outside {i, j}.
    """
    y = tuple(map(_rational, _ordered(targets)))
    n = len(y)
    if n < 3:
        raise ValueError("need three distinct runs")
    total = sum(y)
    squares = sum(v*v for v in y)
    own = target = distinct = Fraction(0)
    for i, row in zip(range(n), _ordered(predictions), strict=True):
        subtotal = total - y[i]
        sub_squares = squares - y[i]**2
        for k, value in zip(range(n), _ordered(row), strict=True):
            x = _rational(value)
            # Sum over all reference indices except the evaluated row.
            loss = (n-1)*x*x - 2*x*subtotal + sub_squares
            if i == k:
                own += loss
            else:
                borrowed = (x - y[k])**2
                target += borrowed
                distinct += loss - borrowed
    pairs = n*(n-1)
    return Audit(own/pairs, target/pairs, distinct/(pairs*(n-2)),
                 (own+target+distinct)/(pairs*n))
