"""Can a small table of lower bounds rule out a common open ball?"""
from collections.abc import Iterable
from fractions import Fraction
from itertools import combinations

from ._exact import _fraction

Scalar = int | Fraction
Table = Iterable[Iterable[Scalar]]


def _number(x: Scalar) -> Fraction:
    if type(x) not in (int, Fraction):
        raise ValueError("Expected a nonnegative Python integer or Fraction")
    value = _fraction(x)
    if value < 0:
        raise ValueError("Expected a nonnegative Python integer or Fraction")
    return value


def _read(lower: Table, radius2: Scalar) -> tuple[list[list[Fraction]], Fraction]:
    rows = [[_number(x) for x in row] for row in lower]
    n = len(rows)
    if not 1 <= n <= 4 or any(len(row) != n for row in rows):
        raise ValueError("Use a square array of order 1 to 4")
    if any(rows[i][i] or any(rows[i][j] != rows[j][i] for j in range(i)) for i in range(n)):
        raise ValueError("Use symmetric bounds with zero diagonal")
    r = _number(radius2)
    if not r:
        raise ValueError("Expected a positive squared radius")
    return rows, r


def verify(lower: Table, radius2: Scalar, weights: Iterable[Scalar]) -> bool:
    """Check a proposed obstruction independently of the search. Weights need not sum to one."""
    d, r = _read(lower, radius2)
    w = tuple(_number(x) for x in weights)
    if len(w) != len(d) or not any(w):
        raise ValueError("Expected one weight per row and positive total weight")
    value = sum(w[i]*w[j]*d[i][j] for i,j in combinations(range(len(w)), 2))
    return value >= r * sum(w)**2


def _stationary(d: list[list[Fraction]], indices: tuple[int, ...]) -> list[Fraction] | None:
    # A relative interior extremum has equal derivatives on its support.
    # Subtract the last derivative and add the normalization equation.
    n = len(indices)
    matrix = [[d[i][j]-d[indices[-1]][j] for j in indices] + [Fraction(0)]
              for i in indices[:-1]]
    matrix.append([Fraction(1)]*(n+1))
    for col in range(n):
        pivot = next((i for i in range(col,n) if matrix[i][col]), None)
        if pivot is None:
            return None
        matrix[col], matrix[pivot] = matrix[pivot], matrix[col]
        row = matrix[col] = [x/matrix[col][col] for x in matrix[col]]
        for i in range(n):
            if i != col:
                matrix[i] = [x-matrix[i][col]*a for x,a in zip(matrix[i],row)]
    return [row[-1] for row in matrix]


def obstruction(lower: Table, radius2: Scalar) -> tuple[Fraction, ...] | None:
    """Find nonnegative weights excluding a common open ball from squared distance bounds.

    Accept 1 to 4 rows. None means this bound is inconclusive.
    """
    d, r = _read(lower, radius2)
    n = len(d)
    for size in range(2, n+1):
        for indices in combinations(range(n), size):
            candidate = _stationary(d, indices)
            if candidate is None or min(candidate) <= 0:
                continue
            weights = [Fraction(0)]*n
            for i, v in zip(indices, candidate):
                weights[i] = v
            if verify(d, r, weights):
                return tuple(weights)
    return None
