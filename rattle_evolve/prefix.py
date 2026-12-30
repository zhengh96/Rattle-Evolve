"""Dependence between a stopped prefix and the winners of an independent ranking rule."""
from collections.abc import Sequence
from fractions import Fraction
from typing import NamedTuple

from ._exact import _fraction


class Bound(NamedTuple):
    """TV upper bound and shortest prefix cutoff achieving it in this calculation."""

    upper: Fraction
    cutoff: int


def bound(size: int, keep: int, tails: Sequence[int | Fraction]) -> Bound:
    """Bound TV from the independent product when a context reads K iid candidates.

    tails[i-1] bounds P(K >= i). The last entry accounts for the unread tail.
    Rank the entire pool by iid per-item keys with independent tie breaking.
    Only the selected records, their indices and their relative order may survive.
    See research/prefix.md for the stopping and independence requirements.
    """
    if type(size) is not int or type(keep) is not int or not 1 <= keep <= size:
        raise ValueError("need integer 1 <= keep <= size")
    if not isinstance(tails, Sequence) or not 1 <= len(tails) <= size + 1:
        raise ValueError("need one through size + 1 tail bounds")
    previous = Fraction(1)
    exposure = Fraction(0)
    best = Bound(previous, 0)
    for cutoff, raw in enumerate(tails):
        if type(raw) not in (int, Fraction):
            raise ValueError("tail bounds must be integers or Fractions")
        tail = _fraction(raw)
        if not 0 <= tail <= previous:
            raise ValueError("tail bounds must decrease weakly within [0,1]")
        best = min(best, Bound(exposure + tail, cutoff))
        if cutoff < size:
            suffix = size - cutoff
            exposure += tail * (Fraction(keep, size) + Fraction(min(keep, suffix), suffix))
        previous = tail
    return best
