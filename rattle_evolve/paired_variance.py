"""Exact variance attainable by coupling two finite sets of observable labels."""
from collections.abc import Iterable
from dataclasses import dataclass
from fractions import Fraction

from ._exact import _fraction

_Number = int | Fraction
_Table = Iterable[tuple[_Number, _Number, _Number]]


@dataclass(frozen=True, slots=True)
class Plan:
    """Positive label-pair masses use the original zero-based row indices."""

    independent: Fraction
    residual: Fraction
    mismatch: Fraction
    minimum: Fraction
    pairs: tuple[tuple[int, int, Fraction], ...]


def _rational(value: _Number) -> Fraction:
    if type(value) not in (int, Fraction):
        raise TypeError("expected int or Fraction")
    return _fraction(value)


def _summarize(table: _Table):
    total = mean = residual = Fraction(0)
    rows = []
    for index, (weight, center, variance) in enumerate(table):
        p, m, v = map(_rational, (weight, center, variance))
        if p <= 0 or v < 0:
            raise ValueError("need positive probabilities and nonnegative variances")
        total += p
        mean += p*m
        residual += p*v
        rows.append((m, index, p))
    if total != 1:
        raise ValueError("label probabilities must sum to one")
    between = sum(p*(m-mean)**2 for m, _, p in rows)
    return sorted(rows), mean, residual, between


def plan(left: _Table, right: _Table) -> Plan:
    """Minimize Var(X-Y) by pairing labels before two independent local draws.

    Supply (probability, conditional mean, conditional variance) per label.
    Each outcome uses only its own label's fixed law. The returned pairs
    specify a randomized plan preserving the two given label distributions.
    """
    a, x, vx, bx = _summarize(left)
    b, y, vy, by = _summarize(right)
    residual = vx + vy
    mismatch = Fraction(0)
    pairs = []
    # Intersect successive quantile intervals in conditional-mean order.
    i = j = 0
    p, q = a[0][2], b[0][2]
    while i < len(a) and j < len(b):
        mass = min(p, q)
        pairs.append((a[i][1], b[j][1], mass))
        mismatch += mass*((a[i][0]-x)-(b[j][0]-y))**2
        p -= mass
        q -= mass
        if not p:
            i += 1
            if i < len(a):
                p = a[i][2]
        if not q:
            j += 1
            if j < len(b):
                q = b[j][2]
    return Plan(residual+bx+by, residual, mismatch, residual+mismatch, tuple(pairs))
