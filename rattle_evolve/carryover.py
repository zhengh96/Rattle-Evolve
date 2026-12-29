"""Compare a reused measurement with fresh controls in both orders."""
from collections.abc import Callable, Iterable
from dataclasses import dataclass
from fractions import Fraction
from math import isfinite

from ._exact import _fraction

Number = int | float | Fraction
Read = Callable[[int], Iterable[Number]]
Vector = tuple[Fraction, ...]


@dataclass(frozen=True)
class Comparison:
    """Second readings of 01 and 10 against the first readings of 00 and 11."""

    forward: str
    reverse: str
    traces: tuple[tuple[Vector, Vector], ...]


def _exact(value: Number) -> Fraction:
    if type(value) is float:
        if not isfinite(value):
            raise ValueError("nonfinite component")
        return Fraction.from_float(value)
    if type(value) in (int, Fraction):
        return _fraction(value)
    raise TypeError("use plain Python integers, floats or Fractions")


def probe(start: Callable[[], Read], atol: Iterable[Number]) -> Comparison:
    """Run 00, 11, 01 and 10, each from a fresh session. Make eight reads.

    Call start() to obtain a new callable taking 0 or 1 and returning a vector.
    Supply one inclusive absolute tolerance per component. Each label should
    identify a deterministic setting at the same physical input.
    """
    limits = tuple(map(_exact, atol))
    if not limits or min(limits) < 0:
        raise ValueError("provide a nonempty vector of nonnegative tolerances")

    def within(x, y, factor=1):
        return all(abs(a-b) <= factor*d for a,b,d in zip(x, y, limits, strict=True))

    sessions = []

    def run(first, second):
        read = start()
        if any(read is old for old in sessions):
            raise ValueError("start must return a fresh callable")
        sessions.append(read)

        def snapshot(label):
            result = tuple(map(_exact, read(label)))
            if len(result) != len(limits):
                raise ValueError("one observation per tolerance required")
            return result
        return snapshot(first), snapshot(second)

    aa, bb, ab, ba = run(0,0), run(1,1), run(0,1), run(1,0)
    traces = (aa, bb, ab, ba)
    a, b = aa[0], bb[0]
    if not (within(a,aa[1]) and within(b,bb[1]) and within(a,ab[0]) and within(b,ba[0])):
        return Comparison("unstable", "unstable", traces)
    if within(a,b,factor=2):
        return Comparison("indistinguishable", "indistinguishable", traces)

    def classify(obs, previous, requested):
        if within(obs, requested):
            return "requested"
        if within(obs, previous):
            return "previous"
        return "neither"

    return Comparison(classify(ab[1],a,b), classify(ba[1],b,a), traces)
