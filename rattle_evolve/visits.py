"""Certified simultaneous counts from a table of permutation visits."""
from collections import deque
from collections.abc import Sequence, Set
from dataclasses import dataclass

Matrix = tuple[tuple[int, ...], ...]


@dataclass(frozen=True, slots=True)
class Endpoint:
    """One attainable overlap, with a subtable and source-side cut indices."""

    joint: int
    opposite: int
    part: Matrix
    rows: tuple[int, ...]
    columns: tuple[int, ...]


def _matrix(table):
    if not isinstance(table, Sequence) or any(not isinstance(r, Sequence) for r in table):
        raise ValueError("use ordered sequences for both axes")
    m = tuple(map(tuple, table))
    n = len(m)
    if n < 2 or any(len(r) != n for r in m):
        raise ValueError("expected a square table of size at least two")
    if any(type(x) is not int or x < 0 for r in m for x in r):
        raise ValueError("expected nonnegative Python integer counts")
    if any(sum(r) != sum(m[0]) for axis in (m, zip(*m)) for r in axis):
        raise ValueError("all row and column sums must agree")
    return m


def _indices(values, n):
    if not isinstance(values, (Sequence, Set)):
        raise ValueError("use a reusable sequence or set of indices")
    values = tuple(values)
    if any(type(v) is not int or not 0 <= v < n for v in values) or len(set(values)) != len(values):
        raise ValueError("expected distinct, zero-based indices")
    return frozenset(values)


def _query(visits, group, i, j):
    m = _matrix(visits)
    _indices((i, j), len(m))
    h = _indices(group, len(m))
    return m, h, sum(m[r][i] for r in h), sum(m[r][j] for r in h)


def _augment(residual, source, sink):
    """Send integral flow until a breadth-first search exposes a minimum cut."""
    while True:
        parent = {source: source}
        queue = deque([source])
        while queue and sink not in parent:
            u = queue.popleft()
            for v, capacity in enumerate(residual[u]):
                if capacity and v not in parent:
                    parent[v] = u
                    queue.append(v)
        if sink not in parent:
            return parent.keys()
        v = sink
        path = []
        while v != source:
            path.append((parent[v], v))
            v = parent[v]
        delta = min(residual[u][v] for u, v in path)
        for u, v in path:
            residual[u][v] -= delta
            residual[v][u] += delta


def _end(m, h, i, j, x, y, lower):
    n = len(m)
    source, sink = 2*n, 2*n+1
    residual = [[0]*(2*n+2) for _ in range(2*n+2)]
    for r in range(n):
        residual[source][r] = residual[n+r][sink] = x
        for c in range(n):
            if c == i and r not in h:
                continue
            if c == j and (r in h) == lower:
                continue
            residual[r][n+c] = m[r][c]
    cut = _augment(residual, source, sink)
    # Restore one class into j. A simple augmenting path can use at most
    # one of these forward arcs since they all have the same head.
    for r in range(n):
        if (r in h) == lower:
            residual[r][n+j] = m[r][j]
    _augment(residual, source, sink)
    part = tuple(tuple(residual[n+c][r] for c in range(n)) for r in range(n))
    z = sum(part[r][j] for r in h)
    return Endpoint(z, x+y-2*z, part, tuple(r for r in range(n) if r in cut),
                    tuple(c for c in range(n) if n+c in cut))


def bounds(visits, group, i: int, j: int) -> tuple[Endpoint, Endpoint]:
    """Min and max joint group visits to slots i and j, in that order.

    Rows are carriers, columns are slots. Each frame is any permutation.
    Membership is fixed. The opposite counts appear in *decreasing* order.
    """
    m, h, x, y = _query(visits, group, i, j)
    return _end(m, h, i, j, x, y, True), _end(m, h, i, j, x, y, False)


def verify(visits, group, i: int, j: int, endpoints) -> bool:
    """Check attainment and optimality without solving. Invalid queries raise."""
    m, h, x, y = _query(visits, group, i, j)
    n = len(m)
    if not isinstance(endpoints, (list, tuple)) or len(endpoints) != 2:
        return False
    for lower, e in zip((True, False), endpoints, strict=True):
        if type(e) is not Endpoint or type(e.joint) is not int or type(e.opposite) is not int:
            return False
        try:
            a = _matrix(e.part)
            rows = _indices(e.rows, n)
            cols = _indices(e.columns, n)
        except (ValueError, TypeError):
            return False
        if len(a) != n or sum(a[0]) != x:
            return False
        if any(a[r][c] > m[r][c] for r in range(n) for c in range(n)):
            return False
        if any(a[r][i] != (m[r][i] if r in h else 0) for r in range(n)):
            return False
        z = sum(a[r][j] for r in h)
        if e.joint != z or e.opposite != x+y-2*z:
            return False
        # Every reduced flow is bounded by this cut. Its deficit must
        # equal the number of excluded visits in the exhibited subtable.
        cost = x * (n - len(rows) + len(cols))
        for r in rows:
            for c in range(n):
                if c in cols or (c == i and r not in h) or (c == j and (r in h) == lower):
                    continue
                cost += m[r][c]
        if n*x - cost != (z if lower else x-z):
            return False
    return True
