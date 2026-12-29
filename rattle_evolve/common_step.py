"""Find a common improvement in squared loss, or certify its impossibility."""
from collections.abc import Iterable
from dataclasses import dataclass
from fractions import Fraction as Q
from typing import TypeAlias

from ._exact import _fraction

Rows: TypeAlias = Iterable[Iterable[int | Q]]
Vector: TypeAlias = tuple[Q, ...]


@dataclass(frozen=True)
class Improvement:
    """Add the weighted sum of the directions to the zero-based base row."""

    base: int
    coefficients: Vector


@dataclass(frozen=True)
class Exclusion:
    """One weight on the first target for each base row, in input order."""

    weights: Vector


def _rows(rows: Rows) -> tuple[Vector, ...]:
    out = []
    for row in rows:
        values = tuple(row)
        if any(type(x) not in (int, Q) for x in values):
            raise TypeError("use integers or fractions")
        out.append(tuple(map(_fraction, values)))
    return tuple(out)


def _dot(x: Vector, y: Vector) -> Q:
    return sum((a*b for a,b in zip(x,y,strict=True)), Q(0))


def decide(bases: Rows, directions: Rows, targets: Rows) -> Improvement | Exclusion:
    """Can any convex base mix improve strictly on both targets with one step?

    Use common nonnegative direction coefficients and equally weighted squared
    errors. All base and direction combinations must be allowed. Inputs are
    complete rows in the same coordinate order. See research/common_step.md.
    """
    p, d, y = map(_rows, (bases, directions, targets))
    if not p or not d or len(y) != 2:
        raise ValueError("need bases, directions and two targets")
    n = len(y[0])
    if not n or any(len(v) != n for v in p+d+y):
        raise ValueError("all rows need the same positive dimension")
    witnesses = []
    for i, base in enumerate(p):
        r, s = [tuple(a-b for a,b in zip(target,base)) for target in y]
        lo, hi = Q(0), Q(1)
        # Each ray rules out weights t with t*a + (1-t)*b > 0.
        for j, v in enumerate(d):
            a,b = _dot(r,v), _dot(s,v)
            if min(a,b) > 0:
                step = min(a,b)/_dot(v,v)
                return Improvement(i, tuple(step if k==j else Q(0) for k in range(len(d))))
            if b > 0 and b/(b-a) > lo:
                lo, left, fall = b/(b-a), j, b-a
            if a > 0 and -b/(a-b) < hi:
                hi, right, rise = -b/(a-b), j, a-b
            if lo > hi:
                # The two bounding lines cross above zero. Cancel their slopes.
                u = tuple(rise*x+fall*z for x,z in zip(d[left],d[right]))
                step = _dot(r,u)/_dot(u,u)
                weights = [Q(0)] * len(d)
                weights[left], weights[right] = rise*step, fall*step
                return Improvement(i, tuple(weights))
        witnesses.append(lo)
    return Exclusion(tuple(witnesses))
