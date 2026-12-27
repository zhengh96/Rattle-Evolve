"""Certify the population weight second moment of a finite sequential proposal."""

from collections.abc import Sequence
from fractions import Fraction
from itertools import product


def _checked(values, count):
    data = tuple(values)
    if len(data) != count or any(type(v) is not int or v <= 0 for v in data):
        raise ValueError("expected the full table of strictly positive integer weights")
    return data


def _sum_out(site, factors, d, budget):
    """Sum three products together over one site in reverse sampling order."""
    earlier = sorted(set().union(*(scope for scope, _ in factors)) - {site})
    size = d ** (len(earlier) + 1)
    if size > budget:
        raise ValueError(f"site {site} needs {size} cells, above the budget {budget}")
    axes = earlier + [site]
    local = [(tuple(axes.index(j) for j in scope), table) for scope, table in factors]
    result = []
    for row in product(range(d), repeat=len(earlier)):
        z = low = high = 0
        for state in range(d):
            x = (*row, state)
            w = a = b = 1
            for positions, table in local:
                offset = 0
                for k in positions:
                    offset = offset * d + x[k]
                f, l, h = table[offset]
                w *= f
                a *= l
                b *= h
            z += w
            low += a
            high += b
        result.append((z, low, high))
    return earlier, result


def moment_bounds(
    states: int,
    pairs: Sequence[tuple[int, int, Sequence[int]]],
    rows: Sequence[tuple[Sequence[int], Sequence[int]]],
    *,
    bits: int = 64,
    max_cells: int = 65_536,
) -> tuple[Fraction, Fraction]:
    """Enclose sum P(x)^2 / Q(x) for a pair-factor target and a fixed proposal.

    Site i is position i in rows. Use (ordered earlier site indices, weights)
    with child state varying fastest. Each pair (i, j, weights) has j fastest.
    The cell budget applies per elimination scope. See the proposal guide.
    """
    if type(states) is not int or states < 2 or type(bits) is not int or bits < 1:
        raise ValueError("choose an integer alphabet size >= 2 and positive integer precision")
    if type(max_cells) is not int or max_cells < states or not rows:
        raise ValueError("require a nonempty proposal and a cell budget covering one site")
    d = states
    scale = 1 << bits
    buckets = [[] for _ in rows]
    for i, j, weights in pairs:
        if (type(i) is not int or type(j) is not int or i == j or
                not 0 <= i < len(rows) or not 0 <= j < len(rows)):
            raise ValueError("invalid pair of site indices")
        if d*d > max_cells:
            raise ValueError("pair exceeds cell budget")
        table = [(w, w*w, w*w) for w in _checked(weights, d*d)]
        buckets[max(i, j)].append(((i, j), table))

    for i, (parents, weights) in enumerate(rows):
        scope = tuple(parents)
        if (any(type(j) is not int or not 0 <= j < i for j in scope) or
                len(set(scope)) != len(scope)):
            raise ValueError("parents must be distinct earlier sites")
        size = d ** (len(scope) + 1)
        if size > max_cells:
            raise ValueError("proposal exceeds cell budget")
        data = _checked(weights, size)
        table = []
        for start in range(0, size, d):
            row = data[start:start+d]
            total = scale * sum(row)
            table.extend((1, total // w, (total + w - 1) // w) for w in row)
        buckets[i].append(((*scope, i), table))

    z = low = high = 1
    for i in reversed(range(len(rows))):
        scope, message = _sum_out(i, buckets.pop(), d, max_cells)
        if scope:
            buckets[scope[-1]].append((scope, message))
        else:
            mass, left, right = message[0]
            z *= mass
            low *= left
            high *= right
    denominator = (z*z) << (bits * len(rows))
    return Fraction(low, denominator), Fraction(high, denominator)
