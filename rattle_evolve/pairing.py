"""Plan a set of exact score means to retain before separating two streams.

Each score matrix describes every possible pair. Streams have equal length,
uniform marginals and one coupling shared by all scores. See research/pairing.md.
"""
from collections.abc import Iterable
from dataclasses import dataclass
from fractions import Fraction

from ._exact import _fraction


def _exact(x):
    if type(x) not in (int, Fraction):
        raise TypeError("expected int or Fraction")
    return _fraction(x)


@dataclass(frozen=True, slots=True)
class Plan:
    """Row i decodes as offsets[i] + sum(weights[i][j] * retained[j])."""

    keep: tuple[int, ...]
    offsets: tuple[Fraction, ...]
    weights: tuple[tuple[Fraction, ...], ...]

    def restore(self, values: Iterable[int | Fraction]) -> tuple[Fraction, ...]:
        """Decode from retained paired means in keep order. Assumes valid observations."""
        kept = tuple(map(_exact, values))
        if len(kept) != len(self.keep):
            raise ValueError("expected one mean for every retained score")
        return tuple(_exact(b) + sum(_exact(c) * v for c, v in zip(row, kept, strict=True))
                     for b, row in zip(self.offsets, self.weights, strict=True))


def plan(matrices: Iterable[Iterable[Iterable[int | Fraction]]]) -> Plan:
    """Keep the first scores independent modulo arbitrary row and column offsets.

    The minimum counts fixed linear measurements for universal recovery over
    all doubly stochastic couplings. It does not measure bits or privacy.
    """
    keep = []
    means = []
    coefficients = []
    basis = []
    n = None
    for index, matrix in enumerate(matrices):
        a = [list(map(_exact, row)) for row in matrix]
        if n is None:
            n = len(a)
        if not n or len(a) != n or any(len(row) != n for row in a):
            raise ValueError("expected nonempty square matrices of one size")

        means.append(sum(map(sum, a)) / (n*n))
        # Subtract a row and a column function. Only this interaction varies.
        residual = [row[j] - row[0] - a[0][j] + a[0][0]
                    for row in a[1:] for j in range(1, n)]
        mix = [Fraction(0)] * len(keep)
        for pivot, direction, origin in basis:
            factor = residual[pivot]
            if factor:
                residual = [x - factor*y for x, y in zip(residual, direction, strict=True)]
                for j, c in enumerate(origin):
                    mix[j] += factor*c
        pivot = next((i for i, x in enumerate(residual) if x), None)
        if pivot is not None:
            # The new basis vector is (input - previous combination) / scale.
            scale = residual[pivot]
            direction = [x / scale for x in residual]
            origin = [-x / scale for x in mix] + [1 / scale]
            basis.append((pivot, direction, origin))
            keep.append(index)
            mix = [Fraction(0)] * (len(keep)-1) + [Fraction(1)]
        coefficients.append(mix)

    if n is None:
        raise ValueError("expected at least one score matrix")
    weights = tuple(tuple(row + [Fraction(0)] * (len(keep) - len(row))) for row in coefficients)
    offsets = tuple(m - sum(c * means[k] for c, k in zip(row, keep, strict=True))
                    for m, row in zip(means, weights, strict=True))
    return Plan(tuple(keep), offsets, weights)


def capture(matrices: Iterable[Iterable[Iterable[int | Fraction]]],
            links: Iterable[int]) -> tuple[Plan, tuple[Fraction, ...]]:
    """Collect all required paired means in one pass using one recorded permutation."""
    order = tuple(links)
    n = len(order)
    if not n or any(type(j) is not int for j in order) or sorted(order) != list(range(n)):
        raise ValueError("expected a permutation of 0 through n-1")
    readings = []

    def collect():
        for matrix in matrices:
            a = [list(row) for row in matrix]
            if len(a) != n:
                raise ValueError("matrix and link counts disagree")
            yield a  # plan validates the shape and elements before advancing
            readings.append(sum(_fraction(a[i][j]) for i, j in enumerate(order)) / n)

    decoder = plan(collect())
    return decoder, tuple(readings[k] for k in decoder.keep)
