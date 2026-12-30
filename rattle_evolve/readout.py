"""Exact covariance comparisons for conditional means in small finite heat baths."""

from dataclasses import dataclass
from fractions import Fraction as F

from ._exact import _fraction


Matrix = tuple[tuple[F, ...], ...]


@dataclass(frozen=True)
class Comparison:
    """Scaled covariance matrices and, if one exists, a direction of increased variance."""

    baseline: Matrix
    candidate: Matrix
    worse: tuple[F, ...] | None


def _rows(data):
    if type(data) not in (tuple, list) or not data:
        raise ValueError("Give a nonempty list or tuple of rows.")
    result = []
    for row in data:
        if (type(row) not in (tuple, list) or not row or
                (result and len(row) != len(result[0])) or
                any(type(v) not in (F, int) for v in row)):
            raise ValueError("Use rectangular lists or tuples of int or Fraction.")
        result.append(tuple(map(_fraction, row)))
    return result


def _chain(data):
    rows = _rows(data)
    m = list(map(sum, zip(*rows)))
    if min(m) <= 0 or any(min(row) < 0 or not sum(row) for row in rows):
        raise ValueError("Need nonnegative masses, no empty pools or missing states.")
    n = len(m)
    P = [[F(0)]*n for _ in m]
    for row in rows:
        mass = sum(row)
        active = [j for j, v in enumerate(row) if v]
        for i in active:
            for j in active:
                P[i][j] += row[i]*row[j]/(m[i]*mass)
    reached, todo = {0}, [0]
    while todo:
        for j, v in enumerate(P[todo.pop()]):
            if v and j not in reached:
                reached.add(j)
                todo.append(j)
    if len(reached) != n:
        raise ValueError("Need connected pools.")
    total = sum(m)
    return tuple(x/total for x in m), P


def _dot(a, b):
    return sum(x*y for x, y in zip(a, b))


def _poisson(P, pi, f):
    """Solve (I-P+1 pi)H = f for all centered columns at once."""
    a = [[(i == j)-p+pi[j] for j, p in enumerate(row)] + list(f[i])
         for i, row in enumerate(P)]
    n = len(pi)
    for i in range(n):
        # The system is similar by positive diagonal scaling to a positive definite one.
        d = a[i][i]
        if d <= 0:
            raise ArithmeticError("Invalid Poisson pivot.")
        a[i] = [v/d for v in a[i]]
        for j in range(n):
            if j != i and a[j][i]:
                a[j] = [v-a[j][i]*w for v, w in zip(a[j], a[i])]
    return [row[n:] for row in a]


def _covariance(P, pi, readings, steps):
    centered = []
    for row in readings:
        mean = _dot(pi, row)
        centered.append([v-mean for v in row])
    f = list(zip(*centered))
    pf = [[_dot(row, col) for col in centered] for row in P]
    # The covariance of consecutive pool reports starts at state lag one.
    if steps is None:
        h = _poisson(P, pi, f)
        total = [[2*(a-b)-c for a,b,c in zip(x,y,z)] for x,y,z in zip(h,f,pf)]
    else:
        total = [list(row) for row in pf]
        for lag in range(1, steps):
            cols = list(zip(*pf))
            pf = [[_dot(row, col) for col in cols] for row in P]
            weight = F(2*(steps-lag), steps)
            for dest, source in zip(total, pf):
                for j, v in enumerate(source):
                    dest[j] += weight*v
    weighted = [[p*x for p,x in zip(pi,col)] for col in centered]
    return tuple(tuple(_dot(row, col) for col in zip(*total)) for row in weighted)


def _negative(a):
    """Construct c with c' a c < 0 by completing squares, including singular pivots."""
    if not a:
        return None
    pivot, *cross = a[0]
    if pivot < 0:
        return (F(1),) + (F(0),)*len(cross)
    tail = [row[1:] for row in a[1:]]
    if not pivot:
        for j, v in enumerate(cross):
            if v:
                return (-(tail[j][j]+1)/(2*v),) + tuple(F(i == j) for i in range(len(cross)))
    else:
        tail = [[x-u*v/pivot for x,v in zip(row,cross)] for row,u in zip(tail,cross)]
    rest = _negative(tail)
    if rest is None:
        return None
    return ((-_dot(cross, rest)/pivot if pivot else F(0)),) + rest


def compare(baseline, candidate, readings, *, steps: int | None = None) -> Comparison:
    """Compare stationary conditional reports over every linear combination of readings.

    Each mass table has pools in rows and states in columns. Each reading is
    one row of state values in the same order. Give a positive horizon for
    steps times covariance of the mean or None for its long-run limit.
    """
    if steps is not None and (type(steps) is not int or steps < 1):
        raise ValueError("Use a positive integer horizon or None.")
    pi, P = _chain(baseline)
    target, Q = _chain(candidate)
    rows = _rows(readings)
    if pi != target or len(rows[0]) != len(pi):
        raise ValueError("Require identical state probabilities and aligned readings.")
    if len(rows) > 64:
        raise ValueError("Use at most 64 reading rows.")
    base = _covariance(P, pi, rows, steps)
    other = _covariance(Q, pi, rows, steps)
    diff = [[x-y for x,y in zip(a,b)] for a,b in zip(base,other)]
    return Comparison(base, other, _negative(diff))
