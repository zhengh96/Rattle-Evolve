"""Check a proposed obstruction to using one linear readout across conditions."""
from collections.abc import Iterable
from fractions import Fraction
from typing import TypeAlias

from ._exact import _fraction

Number: TypeAlias = int | Fraction
Vector: TypeAlias = tuple[Fraction, ...]
Matrix: TypeAlias = tuple[Vector, ...]
Term: TypeAlias = tuple[Number, Iterable[Number], Iterable[Iterable[Number]]]


def _exact(x: Number) -> Fraction:
    if type(x) not in (int, Fraction):
        raise TypeError("expected int or Fraction")
    return _fraction(x)


def moments(rows: Iterable[Iterable[Number]]) -> tuple[Vector, Matrix]:
    """Mean and population covariance of complete, equally weighted paired rows."""
    count = 0
    for row in rows:
        x = tuple(map(_exact, row))
        if not count:
            total = [Fraction(0) for _ in x]
            gram = [[Fraction(0) for _ in x] for _ in x]
        if not x or len(x) != len(total):
            raise ValueError("expected nonempty rows of equal length")
        for i, a in enumerate(x):
            total[i] += a
            for j, b in enumerate(x):
                gram[i][j] += a*b
        count += 1
    if not count:
        raise ValueError("empty observations")
    mean = tuple(s/count for s in total)
    cov = tuple(tuple(gram[i][j]/count - a*b for j, b in enumerate(mean))
                for i, a in enumerate(mean))
    return mean, cov


def _psd(matrix: Matrix) -> bool:
    """Exact symmetric elimination. A zero diagonal requires a zero row."""
    while matrix:
        pivot, *row = matrix[0]
        if pivot < 0 or (pivot == 0 and any(row)):
            return False
        tail = tuple(r[1:] for r in matrix[1:])
        if pivot:
            tail = tuple(tuple(x - a*b/pivot for x, b in zip(r, row))
                         for r, a in zip(tail, row))
        matrix = tail
    return True


def excludes(terms: Iterable[Term], *, threshold: Number) -> bool:
    """Check positive multipliers, gap vectors and population covariances.

    True rules out one direction w with (gap dot w)^2 strictly greater than
    threshold times its variance in every term. False is inconclusive.
    """
    t = _exact(threshold)
    if t < 0:
        raise ValueError("negative threshold")
    total = []
    for weight, gap, covariance in terms:
        a = _exact(weight)
        d = tuple(map(_exact, gap))
        c = tuple(tuple(map(_exact, r)) for r in covariance)
        if a <= 0 or not d:
            raise ValueError("use positive multipliers and nonempty gaps")
        if len(c) != len(d) or any(len(r) != len(d) for r in c):
            raise ValueError("covariance and gap have incompatible dimensions")
        if c != tuple(zip(*c)) or not _psd(c):
            raise ValueError("expected a symmetric positive semidefinite covariance")
        if not total:
            total = [[Fraction(0) for _ in d] for _ in d]
        if len(total) != len(d):
            raise ValueError("terms must use the same coordinates")
        for i, x in enumerate(d):
            for j, y in enumerate(d):
                total[i][j] += a*(t*c[i][j]-x*y)
    if not total:
        raise ValueError("missing terms")
    return _psd(tuple(map(tuple, total)))
