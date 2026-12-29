"""Exact joint second-moment budgets for two direct importance estimates."""

from dataclasses import dataclass
from fractions import Fraction
from itertools import pairwise
from typing import TypeAlias

from . import tilt
from ._exact import _fraction

Number = int | Fraction
Points: TypeAlias = list[Number] | tuple[Number, Number, Number, Number]


@dataclass(frozen=True)
class Assessment:
    feasible: bool
    reason: str


def _positive(x: Number) -> Fraction:
    if type(x) in (int, Fraction):
        value = _fraction(x)
        if value > 0:
            return value
    raise ValueError("Use positive integers or Fractions")


def symmetric_floor(b: Number, d: Number) -> Fraction:
    """Least common cap for just the half-work population means b and d."""
    overlap = _positive(b) * _positive(d)
    if overlap > 1:
        raise ValueError("The squared affinity b*d cannot exceed one")
    return 4/overlap - 3


def _excess(a, b, c, d, cap):
    """Coefficients of the eighth moment divided by Z² minus cap.

    The constant term also gives the two-node answer on a singular input.
    Coefficients are ordered from lowest to highest power of the node product.
    """
    z = b/d
    third = c*z
    det = a*third - b*b
    # The nodes solve X³ - S X² + R X - p = 0, with S,R affine in p.
    s0, s1 = (a*z - b*third)/det, (b - a*a)/det
    r0, r1 = (b*z - third**2)/det, (third - a*b)/det
    zero = Fraction(0)
    m2, m3, m4 = ([v, zero, zero, zero, zero] for v in (b, third, z))
    for degree in range(1, 5):
        following = [zero]*5
        for j in range(degree+1):
            following[j] = s0*m4[j] - r0*m3[j]
            if j:
                following[j] += s1*m4[j-1] - r1*m3[j-1] + m2[j-1]
        m2, m3, m4 = m3, m4, following
    excess = [v/z**2 for v in m4]
    excess[0] -= cap
    return excess


def _sign_at_crossing(rising, other):
    """Sign of other at the only positive root, a simple rising crossing."""
    left, right = [], []
    while rising:
        left.append(next(x for x in rising if x))
        right.append(rising[-1])
        if not other:
            break
        # Scaling by a positive value preserves variations and limits bit growth.
        divisor = [x / abs(other[-1]) for x in other]
        remainder = rising.copy()
        while len(remainder) >= len(divisor):
            factor = remainder[-1] / divisor[-1]
            for j, term in enumerate(reversed(divisor), start=1):
                remainder[-j] -= factor*term
            while remainder and not remainder[-1]:
                remainder.pop()
        rising, other = divisor, [-x for x in remainder]

    def changes(values):
        return sum((a < 0) != (b < 0) for a, b in pairwise(values))

    return changes(left) - changes(right)


def assess(reports: Points, forward: Number, reverse: Number) -> Assessment:
    """Can one positive tilt meet both closed normalized second-moment caps?

    Supply four exact population means in tilt order, using a list or tuple.
    Under P, X > 0 and Z = E_P X⁴. Under Q with density X⁴/Z relative to P,
    the reverse weight is Z/X⁴. Caps apply to mean squares of these weights.
    Each input must be a positive integer or Fraction. A pass proves existence
    only. See symmetric_floor if only the second and fourth reports are known.
    """
    if not isinstance(reports, (tuple, list)) or len(reports) != 4:
        raise ValueError("Supply four exact population means")
    a, b, c, d = map(_positive, reports)
    forward, reverse = _positive(forward), _positive(reverse)
    check = tilt.assess([(x, x) for x in (a, b, c, d)])
    if not check.feasible:
        return Assessment(False, "inconsistent")
    if check.reason == "constant":
        return Assessment(min(forward, reverse) >= 1, "constant")

    direct = _excess(a, b, c, d, forward)
    backward = _excess(c, d, a, b, reverse)
    if (a*c - b*d)**2 == (b-a*a)*(d-c*c):
        return Assessment(max(direct[0], backward[0]) <= 0, "two_sites")
    if direct[0] >= 0 or backward[0] >= 0:
        return Assessment(False, "limit")
    # Reciprocal nodes have product 1/p. Multiply the reverse excess by p⁴.
    sign = _sign_at_crossing(direct, backward[::-1])
    return Assessment(sign <= 0, {-1: "slack", 0: "touch", 1: "joint"}[sign])
