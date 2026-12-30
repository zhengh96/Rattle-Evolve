"""Exact adaptive pricing of persistent scalar readings, in positive integer cost units."""

from fractions import Fraction
from heapq import heappush, heappop
from math import lcm


from ._exact import _fraction


class Guaranteed(ValueError):
    """The requested first purchase leaves no defeating response."""


def _number(x):
    if type(x) not in (int, Fraction):
        raise ValueError("expected int or Fraction")
    return _fraction(x)


def _inputs(n, edges, panels, known, cap):
    if type(n) is not int or n < 1 or type(cap) is not int or cap < 0:
        raise ValueError("invalid size or budget")

    def vertex(i):
        if type(i) is not int or not 0 <= i < n:
            raise ValueError("unknown vertex")
        return i

    spans = []
    scale = 1
    for u, v, a, b in edges:
        u, v, a, b = vertex(u), vertex(v), _number(a), _number(b)
        if u == v or a > b:
            raise ValueError("invalid interval")
        scale = lcm(scale, a.denominator, b.denominator)
        spans.append((u, v, a, b))
    initial = {vertex(i): _number(x) for i, x in known.items()}
    for x in initial.values():
        scale = lcm(scale, x.denominator)
    actions = []
    for cost, group in panels:
        ids = tuple(vertex(v) for v in group)
        if type(cost) is not int or cost < 1 or not ids or len(set(ids)) != len(ids):
            raise ValueError("bad price or panel")
        actions.append((cost, ids))
    return (
        [(u, v, int(a * scale), int(b * scale)) for u, v, a, b in spans],
        actions,
        {i: int(x * scale) for i, x in initial.items()},
        scale,
    )


def _raise(row, v, value):
    if v not in row or row[v] < value:
        row[v] = value


def _close(table, pivots):
    # Only the named vertices may be internal. A positive loop at an unobserved
    # endpoint outside the panel does not by itself block the adversary.
    rows = [r.copy() for r in table]
    for k in pivots:
        if rows[k][k] > 0:
            return None
        for row in rows:
            if k in row:
                x = row[k]
                for j, y in rows[k].items():
                    _raise(row, j, x + y)
    return rows


def _failed(table, known):
    return table is None or any(
        w > known[v] - x
        for u, x in known.items()
        for v, w in table[u].items()
        if v in known
    )


def _search(n, edges, panels, known, cap, *, defend=()):
    failures = tuple(
        i
        for i, (u, v, a, b) in enumerate(edges)
        if u in known and v in known and not a <= known[v] - known[u] <= b
    )
    if failures:
        return (0, "edge", failures), None
    base = [{i: 0} for i in range(n)]
    for u, v, a, b in edges:
        _raise(base[u], v, a)
        _raise(base[v], u, -b)
    # The optimistic test must include the pending action when constructing
    # a reply. Failure to refute without those extra readings is insufficient.
    prices = {}
    accessible = set(defend)
    for i, (price, panel) in enumerate(panels):
        if price <= cap:
            prices.setdefault(price, []).append((i, panel))
            accessible.update(panel)
    full = _close(base, sorted(accessible))
    if not _failed(full, known):
        return None, full

    pending = []
    levels = {0: base}

    def notify(level):
        for c in prices:
            if c + level <= cap:
                heappush(pending, (level + c, c))

    notify(0)
    last = base
    while pending:
        b = pending[0][0]
        merged = [r.copy() for r in last]
        choices = []
        while pending and pending[0][0] == b:
            _, price = heappop(pending)
            for i, ids in prices[price]:
                projected = _close(levels[b - price], ids)
                if _failed(projected, known):
                    choices.append(i)
                elif not choices:
                    for row, src in zip(merged, projected):
                        for v, w in src.items():
                            _raise(row, v, w)
        if choices:
            return (b, "buy", tuple(sorted(choices))), None
        if merged != last:
            last = levels[b] = merged
            notify(b)
    return None, last


def options(n, edges, panels, known, cap):
    """Return (minimum spend, 'edge' or 'buy', all optimal indices), or None by cap."""
    e, p, x, _ = _inputs(n, edges, panels, known, cap)
    return _search(n, e, p, x, cap)[0]


def reply(n, edges, panels, known, cap, action):
    """Extend the readings to defeat a specified next purchase, or refuse if impossible."""
    e, p, x, scale = _inputs(n, edges, panels, known, cap)
    if type(action) is not int or not 0 <= action < len(p) or p[action][0] > cap:
        raise ValueError("unknown or unaffordable action")
    cost, group = p[action]
    outcome, table = _search(n, e, p, x, cap - cost, defend=group)
    if outcome is not None:
        raise Guaranteed("remaining budget alone suffices")
    closure = _close(table, group)
    if _failed(closure, x):
        raise Guaranteed("action guarantees success")
    for k in group:
        if k not in x:
            low = max(
                (z + closure[i][k] for i, z in x.items() if k in closure[i]),
                default=None,
            )
            high = min(
                (z - closure[k][i] for i, z in x.items() if i in closure[k]),
                default=None,
            )
            x[k] = low if low is not None else (0 if high is None else high)
    if _failed(table, x):
        raise ArithmeticError("failed to construct a consistent extension")
    return {v: Fraction(z, scale) for v, z in x.items()}
