"""Small finite reversible selectors, optimized for occupancy outside state zero.

Each row gives the joint stationary masses of a pool and the current state.
An off-diagonal flow is the unnormalized stationary mass in each direction.
"""

from dataclasses import dataclass
from fractions import Fraction
from functools import cache
from math import lcm

from ._exact import _fraction


@dataclass(frozen=True)
class Selection:
    potential: tuple[Fraction, ...]
    flows: tuple[dict[tuple[int, int], Fraction], ...]
    ratio: Fraction


def _number(value):
    if type(value) not in (int, Fraction):
        raise ValueError("Use exact int or Fraction values.")
    return _fraction(value)


def _inputs(masses):
    a = tuple(tuple(map(_number, row)) for row in masses)
    if not a or not 2 <= len(a[0]) <= 8:
        raise ValueError("Supply at least one pool on 2 to 8 states.")
    n = len(a[0])
    neighbors = [set() for _ in range(n)]
    for row in a:
        if len(row) != n or min(row) < 0 or not any(row):
            raise ValueError("Use aligned nonnegative masses with a positive total in every pool.")
        active = {i for i, v in enumerate(row) if v}
        for i in active:
            neighbors[i].update(active)
    seen = {0}
    todo = [0]
    while todo:
        more = neighbors[todo.pop()] - seen
        todo.extend(more)
        seen.update(more)
    if len(seen) != n:
        raise ValueError("Every state must be reachable from zero through shared pools.")
    return a


def _max_energy(row, h):
    # Opposite quantiles maximize the mean squared difference. Integrate over
    # the original and reflected intervals, counting each unordered edge once.
    order = sorted(range(len(row)), key=h.__getitem__)
    total = sum(row)
    left = 0
    intervals = {}
    for i in order:
        intervals[i] = left, left + row[i]
        left += row[i]
    energy = 0
    for i, (lo, hi) in intervals.items():
        for j in range(i):
            a, b = intervals[j]
            length = max(0, min(hi, total - a) - max(lo, total - b))
            energy += length * (h[i] - h[j]) ** 2
    return energy


def certify(masses, potential, flows):
    """Return the exact optimal variance factor or raise ValueError on a failed check.

    Supply one dict per row, keyed by increasing pairs of state indices. The
    test checks a certificate of equality and does not run the optimizer.
    """
    rows = _inputs(masses)
    return _certify(rows, tuple(map(_number, potential)), tuple(flows))


def _certify(rows, h, flows):
    n = len(rows[0])
    if len(h) != n or h[0] or min(h[1:]) <= 0 or len(flows) != len(rows):
        raise ValueError("Ground h at 0, with other entries positive. Match every pool.")
    divergence = [0] * n
    cap = 0
    for row, edges in zip(rows, flows):
        if type(edges) is not dict:
            raise ValueError("Supply each pool's edges as a dict.")
        remaining = list(row)
        for pair, mass in edges.items():
            if (type(pair) is not tuple or len(pair) != 2 or
                    any(type(i) is not int for i in pair) or not 0 <= pair[0] < pair[1] < n):
                raise ValueError("Each edge needs two increasing in-range state indices.")
            i, j = pair
            w = _number(mass)
            if w < 0:
                raise ValueError("Negative edge mass.")
            remaining[i] -= w
            remaining[j] -= w
            current = w * (h[i] - h[j])
            divergence[i] += current
            divergence[j] -= current
        if min(remaining) < 0:
            raise ValueError("Pool budget exceeded.")
        cap += _max_energy(row, h)
    m = tuple(map(sum, zip(*rows)))
    outside = sum(m[1:])
    scale = -divergence[0] / outside
    if scale <= 0 or any(divergence[i] != scale*m[i] for i in range(1, n)):
        raise ValueError("The potential does not solve the scaled Poisson equation.")
    dot = sum(v*x for v, x in zip(m, h))
    if scale*dot != cap:
        raise ValueError("A feasible flow did not attain the energy bound.")
    return 2 * m[0] * dot / (sum(m) * outside * scale) - 1


def _stationary(matrix, rhs):
    """Solve Qx=b, or return a null direction if the last column is dependent."""
    n = len(rhs)
    a = [row + [b] for row, b in zip(matrix, rhs)]
    previous = 1
    for k in range(n - 1):
        pivot = a[k][k]
        # The old positive support is independent, so only the last pivot can vanish.
        assert pivot > 0
        for i in range(k + 1, n):
            for j in range(k + 1, n + 1):
                a[i][j] = (a[i][j] * pivot - a[i][k] * a[k][j]) // previous
        previous = pivot
    singular = a[-1][-2] == 0
    x = [Fraction(1)] * n
    for i in reversed(range(n - int(singular))):
        value = 0 if singular else a[i][-1]
        for j in range(i + 1, n):
            value -= a[i][j] * x[j]
        x[i] = Fraction(value, a[i][i])
    return x, singular


def _correct(d, demand, cross):
    """Minimize the quadratic on this chain, dropping blocking coordinates."""
    while True:
        sets = list(d)
        matrix = [[cross(s, t) for t in sets] for s in sets]
        y, singular = _stationary(matrix, [demand[s] for s in sets])
        if not singular and min(y) >= 0:
            return {s: v for s, v in zip(sets, y) if v}
        if not singular:
            y = [v - d[s] for s, v in zip(sets, y)]
        step = min(-d[s] / v for s, v in zip(sets, y) if v < 0)
        assert step > 0
        moved = {s: d[s] + step * v for s, v in zip(sets, y)}
        d = {s: v for s, v in moved.items() if v}


def _levels(a, n):
    total = tuple(map(sum, a))
    columns = list(zip(*a))
    count = 1 << (n - 1)
    # A bit mask indexes nonzero states only. State zero stays grounded.
    mass = [(0,) * len(a)]
    for s in range(1, count):
        bit = s & -s
        mass.append(tuple(x + y for x, y in zip(mass[s ^ bit], columns[bit.bit_length()])))
    demand = list(map(sum, mass))

    @cache
    def nested(s, t):
        # s subset t. The crossed mass is maximal for opposite quantile pairing.
        return sum(min(x, z - y) for x, y, z in zip(mass[s], mass[t], total))

    def cross(s, t):
        return nested(s, t) if s <= t else nested(t, s)

    top = count - 1
    d = {top: Fraction(demand[top], cross(top, top))}
    while True:
        scale = lcm(*(v.denominator for v in d.values()))
        jumps = {s: v.numerator * (scale // v.denominator) for s, v in d.items()}
        rank = {0: 0}
        slack = {}
        for s in range(1, count):
            if all((s & t) in (s, t) for t in d):
                rank[s] = sum(cross(s, t) * v for t, v in jumps.items())
                slack[s] = rank[s] - scale * demand[s]
        entering = min(slack, key=slack.get)
        if slack[entering] >= 0:
            assert top in d and slack[top] == 0
            return d, rank, slack
        d[entering] = Fraction(0)
        d = _correct(d, demand, cross)


def _mixture(n, rank, slack):
    """Peel off greedy vertices satisfying all currently tight set constraints."""
    bits = [1 << i for i in range(n - 1)]
    left = Fraction(1)
    while left:
        tight = [s for s in slack if not slack[s]]
        order = sorted(bits, key=lambda b: -sum(bool(s & b) for s in tight))
        prefix = 0
        vertex = {}
        for bit in order:
            vertex[bit] = rank[prefix | bit] - rank[prefix]
            prefix |= bit
        weights = {}
        take = left
        for s in slack:
            v = rank[s] - sum(x for bit, x in vertex.items() if s & bit)
            if v:
                assert v > 0 and slack[s] > 0
                weights[s] = v
                take = min(take, Fraction(slack[s], v))
        yield [b.bit_length() for b in order] + [0], take
        left -= take
        if left:
            for s, v in weights.items():
                slack[s] -= take * v


def _couple(row, parts):
    flow = {}
    for order, weight in parts:
        rem = list(row)
        i, j = 0, len(row) - 1
        while i < j:
            u, v = order[i], order[j]
            moved = min(rem[u], rem[v])
            if moved:
                key = (u, v) if u < v else (v, u)
                flow[key] = flow.get(key, 0) + moved * weight
                rem[u] -= moved
                rem[v] -= moved
            if not rem[u]:
                i += 1
            if not rem[v]:
                j -= 1
    return flow


def optimize(masses):
    """Minimize the stationary asymptotic variance factor for 1{state != 0}.

    Masses are rows of nonnegative integers or Fractions in common units.
    The state count is limited to 2..8 as subsets are enumerated. Unused
    mass stays in place. Returned flows retain the input units.
    """
    rows = _inputs(masses)
    n = len(rows[0])
    scale = lcm(*(x.denominator for row in rows for x in row))
    integers = [tuple(x.numerator * (scale // x.denominator) for x in row)
                for row in rows]
    jumps, rank, slack = _levels(integers, n)
    p0 = sum(row[0] for row in rows) / sum(map(sum, rows))
    h = (Fraction(0),) + tuple(p0 * sum(v for s, v in jumps.items() if s & (1 << i))
                              for i in range(n - 1))
    parts = list(_mixture(n, rank, slack))
    flows = tuple(_couple(row, parts) for row in rows)
    return Selection(h, flows, _certify(rows, h, flows))
