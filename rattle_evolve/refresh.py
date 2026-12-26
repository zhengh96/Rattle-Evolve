"""Exact lag tests for a binary Gibbs label with reversible coordinate moves."""

from dataclasses import dataclass
from fractions import Fraction as Q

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
    return Q(x)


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


def audit(flow_a, flow_b, prior: Scalar) -> Report:
    """Check a fixed pair of normalized stationary flows on one finite support.

    At each step redraw the label given the coordinates, then move with the
    selected label's kernel. Start at equilibrium conditional on the initial
    label. A failure field is None iff that lag forgets the initial label for
    every prior strictly between zero and one.
    """
    p = _exact(prior)
    if not 0 < p < 1:
        raise ValueError("prior for label B must lie strictly between zero and one")
    fa, a = _flow(flow_a)
    fb, b = _flow(flow_b)
    if len(a) != len(b):
        raise ValueError("expected the same ordered states")
    states = range(len(a))
    ratios = {b[i] / a[i] for i in states if a[i] != b[i]}
    if not ratios:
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
    count = 2 * len(ratios)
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
