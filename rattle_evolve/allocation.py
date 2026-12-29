"""Fit positive unbiased totals to a finite calibration table, without a tuple table."""
from collections.abc import Iterable, Iterator
from dataclasses import dataclass
from fractions import Fraction as Q
from math import lcm, prod
from typing import TypeAlias

from ._exact import _fraction

Row: TypeAlias = Iterable[int | Q]


def _positive(value: int | Q) -> Q:
    if type(value) not in (int, Q):
        raise TypeError("expected an integer or Fraction")
    x = _fraction(value)
    if x <= 0:
        raise ValueError("responses must be strictly positive")
    return x


@dataclass(frozen=True)
class _List:
    blocked: int
    order: tuple[int, ...]
    amount: Q


@dataclass(frozen=True)
class Plan:
    """Use fit() to construct. Variance is for the calibration table only."""

    variance: Q
    _rows: tuple[tuple[int, ...], ...]
    _history: tuple[Q, ...]
    _lists: tuple[_List, ...]

    @property
    def list_count(self) -> int:
        """Number of weighted priority lists stored in the plan."""
        return len(self._lists)

    def weights(self, indices: Iterable[int]) -> tuple[Q, ...]:
        """One exact coefficient per row, given its selected zero-based index."""
        cells = []
        for row, j in zip(self._rows, indices, strict=True):
            if type(j) is not int:
                raise TypeError("indices must be integers")
            if not 0 <= j < len(row):
                raise ValueError("index out of range")
            cells.append(row[j])
        selected = sum(1 << i for i in cells)
        credited = dict.fromkeys(cells, Q(0))
        for rule in self._lists:
            if selected & rule.blocked:
                continue
            for i in rule.order:
                if i in credited:
                    credited[i] += rule.amount
                    break
        return tuple(credited[i] / self._history[i] for i in cells)

    def estimate(self, indices: Iterable[int], observed: Row) -> Q:
        """Apply the frozen plan using only the selected responses in row order."""
        return sum((w * _positive(y) for w, y in zip(
            self.weights(indices), observed, strict=True)), Q(0))


@dataclass(frozen=True)
class _Design:
    rows: tuple[tuple[int, ...], ...]
    cell_rows: tuple[int, ...]
    size: int

    def widths(self, blocked: int) -> list[int]:
        return [sum(not (blocked >> i & 1) for i in row) for row in self.rows]

    def frontier(self, blocked: int, values: dict[int, Q]) -> Iterator[tuple[int, Q, int]]:
        """Maximum signed mass and a witness mask for each positive hit count."""
        scale = lcm(*(x.denominator for x in values.values()))
        scores = {i: x.numerator * (scale // x.denominator) for i, x in values.items()}
        best = {1: (0, 0)}
        widths = self.widths(blocked)
        for row, width in zip(self.rows, widths):
            # Count inactive but unblocked cells as possible misses.
            choices = [(width, 0, 0)]
            mass = mask = 0
            for i in sorted((i for i in row if i in scores), key=scores.get, reverse=True):
                mass += scores[i]
                mask |= 1 << i
                choices.append((width - len(choices), mass, mask))
            new = {}
            for before, (weight, bits) in best.items():
                for count, addition, subset in choices:
                    key = before * count
                    candidate = weight + addition, bits | subset
                    if key not in new or candidate > new[key]:
                        new[key] = candidate
            best = new
        count = prod(widths)
        for misses, (mass, subset) in best.items():
            if count > misses:
                yield count - misses, Q(mass, scale), subset

    def first_hits(self, blocked: int, order: tuple[int, ...]) -> dict[int, int]:
        widths = self.widths(blocked)
        left = prod(widths)
        hits = {}
        for i in order:
            row = self.cell_rows[i]
            hits[i] = left // widths[row]
            left -= hits[i]
            widths[row] -= 1
        return hits


def _split(design: _Design, blocked: int, demand: dict[int, Q], cap: Q,
           hits: dict[int, int]) -> tuple[Q, int]:
    """Find the least capacity that must remain after taking this priority list."""
    gap = {i: y - cap * hits[i] for i, y in demand.items()}
    if not any(gap.values()):
        return Q(0), 0
    left = Q(0)
    tight = 0
    while True:
        rest = {i: d + left * hits[i] for i, d in gap.items()}
        excess, count, mask = max(
            (value - left * h, h, subset)
            for h, value, subset in design.frontier(blocked, rest)
        )
        if excess <= 0:
            return left, tight
        # The current cut is violated. Raise left to make it tight.
        slack = count - sum(hits[i] for i in hits if mask >> i & 1)
        if slack <= 0 or left + excess / slack > cap:
            raise ArithmeticError("infeasible priority allocation")
        left += excess / slack
        tight = mask


def _allocate(design: _Design, base: int, mass: dict[int, Q], limit: Q) -> Iterator[_List]:
    """Split at a newly tight proper cut until each piece is a priority order."""
    todo = [(base, mass, limit)]
    while todo:
        blocked, demand, cap = todo.pop()
        order = tuple(sorted(demand, key=lambda i: (-demand[i], i)))
        hits = design.first_hits(blocked, order)
        left, tight = _split(design, blocked, demand, cap, hits)
        take = cap - left
        if take:
            yield _List(blocked, order, design.size * take)
        if left:
            yes, no = {}, {}
            for i, y in demand.items():
                (yes if tight >> i & 1 else no)[i] = y - take * hits[i]
            if not yes or not no:
                raise ArithmeticError("missing proper cut")
            todo.extend(((blocked, yes, left), (blocked | tight, no, left)))


def fit(history: Iterable[Row]) -> Plan:
    """Fit the lowest variance on this table among universally nonnegative
    unbiased totals. Independently sample one uniform entry in every row.
    Freeze before measuring. The guarantee on new positive responses is
    positivity and unbiasedness, not variance reduction.
    """
    rows, values, cell_rows = [], [], []
    for r, source in enumerate(history):
        row = tuple(_positive(x) for x in source)
        if not 1 <= len(row) <= 4:
            raise ValueError("expected one to four entries per row")
        rows.append(tuple(range(len(values), len(values) + len(row))))
        values.extend(row)
        cell_rows.extend([r] * len(row))
    if not rows:
        raise ValueError("empty calibration table")
    design = _Design(tuple(rows), tuple(cell_rows), prod(map(len, rows)))
    total = sum(values)
    active = dict(enumerate(values))
    rules = []
    blocked = 0
    variance = Q(0)
    while active:
        # A densest set fixes the output level of every tuple hitting it first.
        cap, count, mask = max((mass / hits, hits, subset)
                               for hits, mass, subset in design.frontier(blocked, active))
        group = {i: active.pop(i) for i in tuple(active) if mask >> i & 1}
        variance += Q(count, design.size) * (cap * design.size - total)**2
        rules.extend(_allocate(design, blocked, group, cap))
        blocked |= mask
    return Plan(variance, design.rows, tuple(values), tuple(rules))
