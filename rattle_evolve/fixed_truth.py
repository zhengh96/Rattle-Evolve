"""One-sided check of a 95% per-run accuracy claim, 1..32 ordered reports.

Use the same scalar target and precommitted absolute tolerance throughout.
Under the null some fixed truth has conditional miss probability <= 1/20
on each complete attempt given all previous outcomes. The probability
of ever rejecting in this one stream is then <= 0.049977. Predeclare
the stream. Do not omit failures, reorder, restart after looking or count
correlated frames as independent restarts. No result certifies accuracy.
"""

from fractions import Fraction
from operator import index
from struct import pack

CUTS = (5,5) + (2,)*4 + (3,)*3 + (4,)*6 + (5,)*17


def _exact(x):
    if type(x) is int:
        return Fraction(x)
    if type(x) is Fraction:
        return Fraction(index(x.numerator), index(x.denominator))
    if type(x) is float:
        bits = int.from_bytes(pack(">d", x), "big")
        exponent = (bits >> 52) & 2047
        if exponent == 2047:
            raise ValueError("use None for a failed run")
        mantissa = (bits & ((1 << 52)-1)) + (1 << 52 if exponent else 0)
        return (-mantissa if bits >> 63 else mantissa) * Fraction(2)**(max(exponent,1)-1075)
    raise TypeError("use a Python int, finite float or Fraction")


def first_rejection(reports, tolerance):
    """Return the first rejecting prefix length or None for unresolved.

    reports must be a nonempty list or tuple. Use None for a failed
    attempt, counted as a miss for every truth. Floats denote the exact
    stored values. Represent decimal cutoffs with Fraction('0.1'), etc.
    A distance exactly equal to tolerance counts as success.
    """
    if type(reports) not in (list,tuple):
        raise TypeError("expected ordered reports")
    if not 1 <= len(reports) <= len(CUTS):
        raise ValueError("one stream has 1..32 reports")
    radius = _exact(tolerance)
    if radius < 0:
        raise ValueError("negative tolerance")
    values = [None if x is None else _exact(x) for x in reports]
    # If some truth ever hits, the greatest left endpoint among its hits
    # preserves all of them. A dummy witness covers an all-failure prefix.
    alive = {x-radius:0 for x in values if x is not None} or {Fraction(0):0}
    for t,(value,cut) in enumerate(zip(values,CUTS),1):
        live = {}
        for center,misses in alive.items():
            misses += value is None or abs(center-value) > radius
            if misses < cut:
                live[center] = misses
        if not live:
            return t
        alive = live
    return None
