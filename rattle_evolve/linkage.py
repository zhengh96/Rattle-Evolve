"""Compare two fixed repeat policies against partially linked external records."""

from collections import Counter
from collections.abc import Mapping
from dataclasses import dataclass
from fractions import Fraction

from .repeat import _number, _sequence, _triple, evaluate


@dataclass(frozen=True)
class Contrast:
    """Expected mean squared error of the first policy minus the second."""

    intercept: Fraction
    weights: tuple[Fraction, ...]

    def value(self, labels) -> Fraction:
        """Evaluate a complete vector of external references in trial row order."""
        if len(_sequence(labels)) != len(self.weights):
            raise ValueError("expected one external reference per row")
        return self.intercept + sum(w * _number(y)
                                    for w, y in zip(self.weights, labels, strict=True))

    def bounds(self, catalog, known: Mapping) -> tuple[Fraction, Fraction]:
        """Sharp extrema when every unlinked row can use any remaining record once.

        Map zero-based row indices to reference values. Even a linked row
        with zero weight consumes one copy. Surplus records may be unused.
        """
        n = len(self.weights)
        if len(_sequence(catalog)) < n or not isinstance(known, Mapping):
            raise ValueError("need at least one record per row and a mapping of known values")
        remaining = Counter(map(_number, catalog))
        fixed = self.intercept
        free = list(self.weights)
        for i, label in known.items():
            if type(i) is not int or not 0 <= i < n:
                raise ValueError("invalid row index")
            value = _number(label)
            if not remaining[value]:
                raise ValueError("linked value missing or already exhausted")
            remaining[value] -= 1
            fixed += self.weights[i] * value
            free[i] = None
        weights = sorted([w for w in free if w is not None] + [Fraction()] * (len(catalog) - n))
        records = sorted(remaining.elements())

        def total(order):
            return fixed + sum(w * v for w, v in zip(weights, order, strict=True))

        return total(reversed(records)), total(records)


def compare(values, first, second, budget: int) -> Contrast:
    """Integrate the external loss difference over permutations of trial roles.

    Each row has three trials and each policy assigns one priority per
    possible pilot. Higher scores win, ties go to earlier rows. Both
    policies buy the same number of repeats. Negative favors the first.
    """
    rows = tuple(map(_triple, _sequence(values)))
    a = evaluate(rows, first, budget).probabilities
    b = evaluate(rows, second, budget).probabilities
    intercept = Fraction()
    weights = []
    for row, p, q in zip(rows, a, b, strict=True):
        slope = Fraction()
        for j, pilot in enumerate(row):
            # One pilot out of three and one further trial out of two.
            scale = (p[j] - q[j]) / (6 * len(rows))
            for k, other in enumerate(row):
                if k == j:
                    continue
                report = (pilot + other) / 2
                intercept += scale * (report**2 - pilot**2)
                slope -= 2 * scale * (report - pilot)
        weights.append(slope)
    return Contrast(intercept, tuple(weights))
