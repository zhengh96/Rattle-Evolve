"""A deterministic upper bound on contrast errors in finite matrix balancing."""
from collections.abc import Mapping, Set
from fractions import Fraction
from typing import NamedTuple

from .distance import _rational

_BITS = 128
_SCALE = 1 << _BITS
_STEPS = 20
_SLACK = 9 << _STEPS


class Certificate(NamedTuple):
    """A radius of None means the sufficient test could not certify an error."""
    radius: Fraction | None
    deficit: Fraction
    edges: tuple[tuple[int, int, Fraction], ...]

    def within(self, tolerance):
        """True only for a strict guarantee. False may be inconclusive."""
        limit = _rational(tolerance)
        return self.radius is not None and _rational(self.radius) < limit


def _exp_lower(gap):
    """Floor enclosure for scale * exp(-gap), with error <= _SLACK."""
    if gap == 0:
        return _SCALE
    if gap >= _BITS:
        return 0
    x = (gap.numerator << (_BITS - _STEPS)) // gap.denominator
    value = _SCALE
    for j in range(9, 0, -1):
        value = _SCALE - ((x * value >> _BITS) // j)
    value -= 4
    for _ in range(_STEPS):
        value = value * value >> _BITS
    return value


def _vector(xs, k):
    if not isinstance(xs, (list, tuple)) or len(xs) != k:
        raise ValueError("pass one ordered list or tuple entry per column")
    return tuple(map(_rational, xs))


def _inputs(counts, candidate):
    if (not isinstance(counts, (list, tuple)) or len(counts) < 2 or
            any(type(n) is not int or n <= 0 for n in counts)):
        raise ValueError("need at least two positive integer counts")
    counts = tuple(counts)
    offsets = _vector(candidate, len(counts))
    return counts, offsets


class ProbabilityRow(NamedTuple):
    """Nominal probabilities are at least lower[i] / scale, simultaneously."""
    lower: tuple[int, ...]
    scale: int

    @property
    def missing(self) -> int:
        """Shared missing probability mass, in units of 1 / scale."""
        return self.scale - sum(self.lower)


def _lower(counts, offsets, row):
    logits = [v-u for v, u in zip(offsets, _vector(row, len(counts)))]
    peak = max(logits)
    numerators = []
    upper = 0
    for n, v in zip(counts, logits):
        value = n * _exp_lower(peak-v)
        numerators.append(value)
        upper += value + (n * _SLACK if v != peak else 0)
    return tuple((num << _BITS) // upper for num in numerators)


def lower_row(counts, candidate, reduced_row):
    """Enclose one row at the supplied candidate, excluding input uncertainty.

    The denominator is common to all rows in this release. Preserve it
    with the lower numerators. Never renormalize the lower bounds.
    """
    n, offsets = _inputs(counts, candidate)
    return ProbabilityRow(_lower(n, offsets, reduced_row), _SCALE)


def _overlaps(counts, offsets, rows):
    k = len(counts)
    expected = sum(counts)
    remaining = [n * _SCALE for n in counts]
    products = [[0] * k for _ in counts]
    seen = 0
    for row in rows:
        seen += 1
        if seen > expected:
            raise ValueError("too many rows for the supplied counts")
        lower = _lower(counts, offsets, row)
        for i, p in enumerate(lower):
            remaining[i] -= p
            for j in range(i):
                products[i][j] += p * lower[j]
    if seen != expected:
        raise ValueError("too few rows for the supplied counts")
    for i in range(k):
        for j in range(i):
            products[j][i] = products[i][j]
    return sum(max(0, r) for r in remaining), products


def _links(products):
    # Every cut separating i from j also cuts each two-edge path via h.
    out = [row.copy() for row in products]
    for i, row in enumerate(products):
        for j in range(i):
            extra = sum(map(min, row, products[j]))  # diagonal is zero
            out[i][j] = out[j][i] = row[j] + extra
    return out


def _tree(weights):
    """Grow a maximum spanning tree from vertex zero."""
    outside = set(range(1, len(weights)))
    parent = [0] * len(weights)
    while outside:
        j = max(outside, key=lambda x: (weights[parent[x]][x], -x))
        i = parent[j]
        yield i, j, weights[i][j]
        outside.remove(j)
        for h in outside:
            if weights[j][h] > weights[parent[h]][h]:
                parent[h] = j


def bound(counts, candidate, reduced_work, error=0):
    """Bound all pairwise contrast errors for a fixed finite MBAR candidate.

    counts and candidate are ordered lists or tuples. Stream sum(counts)
    such rows of reduced work, with each entry uncertain by at most error.
    Use exact int or Fraction values and strictly positive int counts.
    See research/contrast.md for conventions, proof and failure modes.
    """
    counts, offsets = _inputs(counts, candidate)
    uncertainty = _rational(error)
    if uncertainty < 0:
        raise ValueError("negative error allowance")
    if isinstance(reduced_work, (Mapping, Set)):
        raise TypeError("preserve all individual rows with multiplicity")
    loss, products = _overlaps(counts, offsets, reduced_work)
    edges = tuple((i, j, Fraction(w, _SCALE**2))
                  for i, j, w in _tree(_links(products)))
    deficit = Fraction(loss, _SCALE)
    radius = None
    if all(w > deficit for _, _, w in edges):
        radius = 2 * len(edges) * uncertainty
        radius += sum(deficit / (w - deficit) for _, _, w in edges)
    return Certificate(radius, deficit, edges)
