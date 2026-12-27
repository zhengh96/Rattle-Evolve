"""Bound finite weighted MBAR drift from the actual restored rows."""
from collections.abc import Mapping, Set
from fractions import Fraction
from typing import NamedTuple

from .distance import _rational


class Drift(NamedTuple):
    rows: int
    states: int
    spread: Fraction
    radius: Fraction


def _row(values):
    if not isinstance(values, (list, tuple)):
        raise TypeError("supply each ordered row as a list or tuple")
    if len(values) < 2:
        raise ValueError("need at least two states")
    return tuple(map(_rational, values))


def ticks(row, step) -> tuple[int, ...]:
    """Minimize the range of rounding errors on a grid, fixing tick zero at column zero.

    Multiply each returned integer by the exact positive step to restore
    the row up to a common shift and a bounded error. See research/archive.md.
    """
    step = _rational(step)
    if step <= 0:
        raise ValueError("need a positive grid step")
    values = _row(row)
    parts = [divmod(v-values[0], step) for v in values]
    # The first remainder is zero. The last circular gap ends at step.
    ends = sorted(r for _, r in parts) + [step]
    _, cut = max((b-a, a) for a,b in zip(ends, ends[1:]))
    return tuple(q + (r > cut) for q,r in parts)


def audit(original, restored) -> Drift:
    """Bound any pairwise difference's drift at the two exact optima.

    Stream two ordered tables of aligned rational rows, including duplicates.
    Use identical weights and positive target masses in both fits. The
    caller checks identities, coverage and eligibility of the later query.
    """
    if isinstance(original, (Mapping, Set)) or isinstance(restored, (Mapping, Set)):
        raise TypeError("preserve row order and multiplicity")
    left, right = iter(original), iter(restored)
    if left is right:
        raise ValueError("need separate row streams")
    rows = states = 0
    spread = Fraction()
    # Freeze each row before the other stream can overwrite a shared buffer.
    for a, b in zip(map(_row, left), map(_row, right), strict=True):
        if not rows:
            states = len(a)
        if len(a) != states or len(b) != states:
            raise ValueError("all rows must have the same width")
        errors = [v-u for u,v in zip(a, b, strict=True)]
        spread = max(spread, max(errors)-min(errors))
        rows += 1
    if not rows:
        raise ValueError("empty archive")
    return Drift(rows, states, spread, (states-1)*spread)
