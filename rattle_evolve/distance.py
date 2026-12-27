"""Certify comparisons between a sum of Euclidean lengths and a rational threshold."""
from fractions import Fraction
from math import isqrt
from typing import NamedTuple

from ._exact import _fraction


class Report(NamedTuple):
    lower: Fraction
    upper: Fraction
    bits: int
    decision: str


def _rational(value):
    if type(value) not in (int, Fraction):
        raise TypeError("supply integers or fractions.Fraction values")
    return _fraction(value)


def _precision(bits):
    if type(bits) is not int or bits < 1:
        raise ValueError("precision must be a positive integer")


def _path(vectors, dimension=None):
    result = []
    for vector in vectors:
        row = tuple(map(_rational, vector))
        if dimension is None:
            dimension = len(row)
        if not dimension or len(row) != dimension:
            raise ValueError("vectors must have one common positive dimension")
        result.append(sum(x*x for x in row))
    return result, dimension


def _bounds(squares, bits):
    scale = 1 << bits
    lo = Fraction()
    uncertain = 0
    for q in squares:
        n, d = q.as_integer_ratio()
        a, b = isqrt(n), isqrt(d)
        if a*a == n and b*b == d:
            lo += Fraction(a, b)
        else:
            lo += Fraction(isqrt((n << (2*bits)) // d), scale)
            uncertain += 1
    return lo, lo + Fraction(uncertain, scale)


def enclose(vectors, bits=32):
    """Return a closed interval for the sum, with width at most len(vectors)/2**bits."""
    _precision(bits)
    return _bounds(_path(vectors)[0], bits)


def refine(vectors, threshold, *, start=8, limit=256):
    """Double precision until the comparison is certified or the cap is reached."""
    _precision(start)
    _precision(limit)
    if limit < start:
        raise ValueError("limit must be at least start")
    target = _rational(threshold)
    squares = _path(vectors)[0]
    bits = start
    while True:
        lo, hi = _bounds(squares, bits)
        if hi < target:
            decision = "below"
        elif lo > target:
            decision = "above"
        elif lo == hi:
            decision = "equal"
        elif bits == limit:
            decision = "unresolved"
        else:
            bits = min(bits*2, limit)
            continue
        return Report(lo, hi, bits, decision)
