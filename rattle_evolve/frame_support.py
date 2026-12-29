"""Check a necessary condition for a shared exponential average."""

from collections.abc import Iterable
from dataclasses import dataclass
from fractions import Fraction
from typing import TypeAlias

from ._exact import _fraction

Number: TypeAlias = int | Fraction


@dataclass(frozen=True)
class Obstruction:
    """Zero-based target column and limiting row, minimum gap, Taylor degree."""

    state: int
    frame: int
    gap: Fraction
    terms: int


def _exact(value: Number) -> Fraction:
    if type(value) not in (int, Fraction):
        raise TypeError("Use integers or Fractions in a common energy unit")
    return _fraction(value)


def obstruction(
    target: Iterable[Number],
    energies: Iterable[Iterable[Number]],
    *,
    max_rt: Number,
    error: Number = 0,
) -> Obstruction | None:
    """Can a frame-wise competitor rule out all shared weights and reference shifts?

    Target convention: F_state minus F_reference. A row contains all state
    energies for one frame. Use a positive upper bound on RT and a nonnegative
    absolute error bound on each target minus energy residual. All inputs use
    the same unit. Return None if the sufficient rejection test is inconclusive.
    """
    rt, tol = _exact(max_rt), _exact(error)
    if rt <= 0 or tol < 0:
        raise ValueError("Need max_rt > 0 and error >= 0")
    z = tuple(map(_exact, target))
    if len(z) < 2:
        raise ValueError("Need at least two states")
    minima: list[tuple[Fraction, int]] = []
    for t, row in enumerate(energies):
        residual = [a - _exact(e) for a, e in zip(z, row, strict=True)]
        best = max(residual)
        if not minima:
            minima = [(best - v, t) for v in residual]
        else:
            for i, v in enumerate(residual):
                minima[i] = min(minima[i], (best - v, t))
    if not minima:
        raise ValueError("Need at least one complete frame")

    i = max(range(len(z)), key=lambda j: minima[j][0])
    gap, t = minima[i]
    x = (gap - 2 * tol) / rt
    if x <= 0:
        return None
    # A strict lower bound on exp(x) suffices. Stop conservatively near a tie.
    term = total = Fraction(1)
    for k in range(1, 41):
        term *= x / k
        total += term
        if total > len(z) - 1:
            return Obstruction(i, t, gap, k)
    return None
