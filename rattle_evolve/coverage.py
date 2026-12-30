"""Sharp probability of seeing all requested labels from time marginals."""

from dataclasses import dataclass
from fractions import Fraction as Q

from ._exact import _fraction
from .visits import _augment


@dataclass(frozen=True)
class Bounds:
    lower: Q
    upper: Q
    labels: tuple[int, ...]
    rows: tuple[int, ...]
    flow: tuple[tuple[Q, ...], ...]


def _number(x):
    if type(x) not in (int, Q):
        raise ValueError("use int or Fraction")
    return _fraction(x)


def _table(rows):
    if type(rows) not in (list, tuple) or not rows:
        raise ValueError("supply a nonempty list or tuple of rows")
    table = []
    for row in rows:
        if type(row) not in (list, tuple) or not row:
            raise ValueError("expected a nonempty list or tuple per row")
        if table and len(row) != len(table[0]):
            raise ValueError("inconsistent row lengths")
        table.append(tuple(map(_number, row)))
    return tuple(table)


def _input(rows, required):
    p = _table(rows)
    if any(min(row) < 0 or sum(row) != 1 for row in p):
        raise ValueError("each row must be a probability distribution")
    n = len(p[0])
    if required is None:
        required = tuple(range(n))
    if (type(required) not in (list, tuple) or not required
            or any(type(i) is not int or not 0 <= i < n for i in required)
            or len(set(required)) != len(required)):
        raise ValueError("use distinct in-range column indices")
    return p, tuple(sorted(required))


def _lower(p, targets):
    missed = sum(1 - max(row[i] for row in p) for i in targets)
    return max(Q(), 1 - missed)


def _ratio(p, labels, rows):
    skip = set(rows)
    mass = sum((row[i] for t, row in enumerate(p) if t not in skip
                for i in labels), Q())
    return mass / (len(labels) - len(rows))


def bounds(rows, required=None) -> Bounds:
    """Return sharp endpoints over arbitrary joint laws with the given rows.

    Each row is an exact categorical distribution for one draw. Keep all
    columns, including optional ones. Flow columns follow sorted required
    indices. Cut labels and rows always index the original input.
    """
    p, targets = _input(rows, required)
    k = len(targets)
    source = k + len(p)
    sink = source + 1
    q = Q(1)
    labels = times = ()
    # Each violated minimum cut strictly reduces the next possible
    # positive deficit slope |labels| - |times|. See research/coverage.md.
    for _ in range(k + 1):
        residual = [[0] * (sink + 1) for _ in range(sink + 1)]
        for j, i in enumerate(targets):
            residual[source][j] = q
            for t, row in enumerate(p):
                residual[j][k + t] = row[i]
        for t in range(len(p)):
            residual[k + t][sink] = q
        reachable = _augment(residual, source, sink)
        cut = tuple(i for j, i in enumerate(targets) if j in reachable)
        if not cut:
            flow = tuple(tuple(Q(x) for x in residual[k + t][:k])
                         for t in range(len(p)))
            return Bounds(_lower(p, targets), q, labels, times, flow)
        labels = cut
        times = tuple(t for t in range(len(p)) if k + t in reachable)
        q = _ratio(p, labels, times)
    raise ArithmeticError("minimum cut did not reduce the deficit slope")


def _indices(values, domain):
    return (type(values) is tuple and all(type(i) is int and i in domain for i in values)
            and tuple(sorted(set(values))) == values)


def verify(rows, item, required=None) -> bool:
    """Check endpoints and witness without flow search. Invalid inputs raise."""
    p, targets = _input(rows, required)
    if type(item) is not Bounds:
        return False
    try:
        lo, hi = _number(item.lower), _number(item.upper)
        f = _table(item.flow)
    except ValueError:
        return False
    if lo != _lower(p, targets) or not lo <= hi <= 1:
        return False
    if len(f) != len(p) or len(f[0]) != len(targets):
        return False
    for row, sent in zip(p, f):
        if sum(sent) > hi or any(not 0 <= x <= row[i] for x, i in zip(sent, targets)):
            return False
    if any(sum(col) != hi for col in zip(*f)):
        return False
    if not (_indices(item.labels, targets) and _indices(item.rows, range(len(p)))):
        return False
    if hi == 1:
        return not item.labels and not item.rows
    return (len(item.labels) > len(item.rows)
            and _ratio(p, item.labels, item.rows) == hi)
