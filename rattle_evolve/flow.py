"""Compare one Metropolis–Hastings move with redrawing a finite label."""
from collections.abc import Iterable
from fractions import Fraction as Q
from typing import TypeAlias

from ._exact import _fraction

Row: TypeAlias = Iterable[int | Q]


def _exact(value: int | Q) -> Q:
    if type(value) not in (int, Q):
        raise TypeError("use integers or fractions")
    return _fraction(value)


def witness(masses: Row, proposal: Iterable[Row], move_cost: int | Q,
            redraw_cost: int | Q) -> tuple[Q, ...] | None:
    """Return a nonconstant label function refuting strict superiority per cost.

    None means every nonconstant function has greater Dirichlet form per
    cost for the corrected proposal at this one conditional distribution.
    Both positive costs cover the entire respective update.
    """
    m = tuple(map(_exact, masses))
    q = [tuple(map(_exact, row)) for row in proposal]
    a, b = _exact(move_cost), _exact(redraw_cost)
    n = len(m)
    if n < 2 or min(m) <= 0 or min(a, b) <= 0:
        raise ValueError("need at least two positive masses and two positive costs")
    if len(q) != n or any(len(row) != n or min(row) < 0 or sum(row) != 1 for row in q):
        raise ValueError("need a square stochastic proposal matching the masses")

    # Ground the last label. Multiply the form difference by a*b*sum(m)**2.
    last = n - 1
    total = sum(m)
    mat = [[Q(0)] * last for _ in range(last)]
    for i in range(last):
        for j in range(i + 1, n):
            edge = b * total * min(m[i] * q[i][j], m[j] * q[j][i]) - a * m[i] * m[j]
            mat[i][i] += edge
            if j < last:
                mat[j][j] += edge
                mat[i][j] = mat[j][i] = -edge

    for k, row in enumerate(mat):
        if row[k] <= 0:
            # The pivot is the value with h[k]=1 and later coordinates zero.
            # Choose earlier coordinates to minimize each eliminated square.
            h = [Q(0)] * n
            h[k] = Q(1)
            for i in range(k - 1, -1, -1):
                h[i] = -sum(mat[i][j] * h[j] for j in range(i + 1, k + 1)) / mat[i][i]
            return tuple(h)
        for i in range(k + 1, last):
            scale = mat[i][k] / row[k]
            for j in range(k + 1, last):
                mat[i][j] -= scale * row[j]
    return None
