"""Estimate the squared-loss change from choosing which of three runs to finish."""
from collections.abc import Callable, Iterable
from dataclasses import dataclass
from fractions import Fraction
from itertools import islice, permutations
from statistics import mean

from ._exact import _fraction

Number = int | Fraction
Policy = Callable[[tuple[Fraction, ...]], Iterable[Number]]


@dataclass(frozen=True, slots=True)
class Run:
    """One start. The optional final reading must continue this same pilot."""

    origin: str
    pilot: Number
    final: Number | None = None


def _number(value: Number) -> Fraction:
    if type(value) not in (int, Fraction):
        raise TypeError("expected an int or Fraction")
    return _fraction(value)


def _snapshot(records: Iterable[Run]) -> tuple[Run, ...]:
    rows = {}
    for r in records:
        if not isinstance(r, Run):
            raise TypeError("expected Run records")
        key = r.origin
        if type(key) is not str or not key.strip() or key in rows:
            raise ValueError("expected distinct nonblank origins")
        rows[key] = Run(key, _number(r.pilot), None if r.final is None else _number(r.final))
        if len(rows) > 4:
            raise ValueError("expected four runs")
    if len(rows) != 4 or sum(r.final is not None for r in rows.values()) < 2:
        raise ValueError("expected four runs with at least two final readings")
    return tuple(rows.values())


def _farthest(x: tuple[Fraction, ...]) -> tuple[Fraction, ...]:
    distances = [abs(v - mean(x)) for v in x]
    edge = max(distances)
    return tuple(Fraction(int(d == edge), distances.count(edge)) for d in distances)


def compare(records: Iterable[Run], policy: Policy | None = None) -> Fraction:
    """Estimate policy MSE minus uniform-choice MSE against a fresh final reading.

    Use four iid starts. Predetermine the completed subset before seeing data.
    The policy maps three pilots in random order to three exact probabilities.
    Default to the most distant from their mean, splitting ties evenly.
    """
    rows = _snapshot(records)
    choose = _farthest if policy is None else policy
    complete = [r for r in rows if r.final is not None]
    terms = []
    for ref in complete:
        for triple in permutations(r for r in rows if r is not ref):
            pilots = tuple(r.pilot for r in triple)
            weights = tuple(islice(choose(pilots), 4))
            if len(weights) != 3:
                raise ValueError("policy must supply exactly three probabilities")
            probabilities = tuple(map(_number, weights))
            if min(probabilities) < 0 or sum(probabilities) != 1:
                raise ValueError("policy must supply three nonnegative probabilities summing to one")
            # Subtract the all-pilot squared loss. Its coefficient sums to zero.
            residual = mean(pilots) - ref.final
            for r, p in zip(triple, probabilities, strict=True):
                if r.final is not None:
                    step = (r.final - r.pilot) / 3
                    change = (residual + step) ** 2 - residual ** 2
                    terms.append((3 * p - 1) * change)
    return mean(terms)
