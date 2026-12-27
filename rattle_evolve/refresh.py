"""Exact lag tests for a binary Gibbs label with reversible coordinate moves."""

from collections import deque
from dataclasses import dataclass
from fractions import Fraction as Q

from ._exact import _fraction

Scalar = int | Q


@dataclass(frozen=True)
class Report:
    """Lag correlations at the requested prior and exact counterexample priors."""

    correlations: tuple[Q, Q, Q]
    two_failure: Q | None
    three_failure: Q | None


def _exact(x):
    if type(x) not in (int, Q):
        raise TypeError("expected int or Fraction")
    return _fraction(x)


def _flow(values):
    rows = tuple(tuple(map(_exact, row)) for row in values)
    if not rows or any(len(row) != len(rows) for row in rows):
        raise ValueError("expected a nonempty square table")
    if any(
        x < 0 or x != rows[j][i]
        for i, row in enumerate(rows)
        for j, x in enumerate(row)
    ):
        raise ValueError("flows must be symmetric and nonnegative")
    mass = tuple(map(sum, rows))
    if min(mass) <= 0 or sum(mass) != 1:
        raise ValueError("expected positive row masses and total mass one")
    return rows, mass


def _prior(prior):
    p = _exact(prior)
    if not 0 < p < 1:
        raise ValueError("prior for label B must lie strictly between zero and one")
    return p


def _pair(flow_a, flow_b):
    fa, a = _flow(flow_a)
    fb, b = _flow(flow_b)
    if len(a) != len(b):
        raise ValueError("expected the same ordered states")
    return fa, a, fb, b, len({y / x for x, y in zip(a, b, strict=True) if x != y})


def audit(flow_a, flow_b, prior: Scalar) -> Report:
    """Check a fixed pair of normalized stationary flows on one finite support.

    At each step redraw the label given the coordinates, then move with the
    selected label's kernel. Start at equilibrium conditional on the initial
    label. A failure field is None iff that lag forgets the initial label for
    every prior strictly between zero and one.
    """
    p = _prior(prior)
    fa, a, fb, b, r = _pair(flow_a, flow_b)
    states = range(len(a))
    if not r:
        return Report((Q(0),) * 3, None, None)

    def evaluate(t):
        mass = [(1 - t) * a[i] + t * b[i] for i in states]
        # Posterior deviation divided by t(1-t), then one reversible move.
        u = [(b[i] - a[i]) / mass[i] for i in states]
        v = [
            sum(((1 - t) * fa[i][j] + t * fb[i][j]) * u[j] for j in states) / mass[i]
            for i in states
        ]

        def inner(x, y):
            return t * (1 - t) * sum(mass[i] * x[i] * y[i] for i in states)

        return inner(u, u), inner(u, v), inner(v, v)

    # With r distinct nonconstant ratios, the second-lag numerator
    # has degree at most 2r-1. Each third-lag square needs degree at most r
    # before squaring. Hence 2r distinct exact evaluations suffice.
    two = three = None
    count = 2 * r
    for j in range(1, count + 1):
        t = Q(j, count + 1)
        _, second, third = evaluate(t)
        if second and two is None:
            two = t
        if third and three is None:
            three = t
        if two and three:
            break
    return Report(evaluate(p), two, three)


@dataclass(frozen=True)
class Witness:
    """A word of labels observed every second draw with its two probabilities."""

    prior: Q
    word: str
    actual: Q
    expected: Q


def _extend(basis, row):
    """Keep an echelon basis, with pivots in insertion order."""
    for i, vec in basis:
        if row[i]:
            row = [x - row[i] * y for x, y in zip(row, vec, strict=True)]
    for i, x in enumerate(row):
        if x:
            basis.append((i, [v / x for v in row]))
            return True
    return False


def _word(fa, a, fb, b, p):
    n = len(a)
    m = [(1 - p) * x + p * y for x, y in zip(a, b, strict=True)]
    mixture = [[(1 - p) * fa[i][j] + p * fb[i][j] for j in range(n)] for i in range(n)]

    def advance(row, flow):
        return [sum(row[i] * flow[i][j] / m[i] for i in range(n)) for j in range(n)]

    # Rows are path measures divided by the independent word probability.
    queue = deque([("", m, Q(1))])
    basis = []
    while queue:
        word, row, expected = queue.popleft()
        if not _extend(basis, row):
            continue
        for symbol, flow, weight in [("A", fa, 1 - p), ("B", fb, p)]:
            observed = advance(row, flow)
            ratio = sum(observed)
            if ratio != 1:
                return Witness(
                    p, word + symbol, expected * weight * ratio, expected * weight
                )
            queue.append((word + symbol, advance(observed, mixture), expected * weight))
    return None


def stride_two(flow_a, flow_b, prior: Scalar | None = None) -> Witness | None:
    """Test joint independence of stationary labels at every other draw.

    Supply a rational prior to test just that value. Omit it to test all
    interior priors exactly. Return a counterexample or None for independence.
    Intended for small models. See the guide for the finite proof and cost.
    """
    fa, a, fb, b, r = _pair(flow_a, flow_b)
    if prior is not None:
        return _word(fa, a, fb, b, _prior(prior))
    if not r:
        return None
    # Every failure has a word of length <= n. After clearing denominators,
    # each residual has degree <= 1 + n*(2*r+1).
    count = 2 + len(a) * (2 * r + 1)
    for j in range(1, count + 1):
        witness = _word(fa, a, fb, b, Q(j, count + 1))
        if witness is not None:
            return witness
    return None
