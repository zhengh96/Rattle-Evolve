"""Decide compatibility of two pairs of moments under a fourth-power tilt."""

from dataclasses import dataclass
from fractions import Fraction
from itertools import product
from typing import TypeAlias

from ._exact import _fraction

Number = int | Fraction
Pair: TypeAlias = list[Number] | tuple[Number, Number]
Reports: TypeAlias = list[Pair] | tuple[Pair, Pair, Pair, Pair]


@dataclass(frozen=True)
class Assessment:
    """A feasibility decision and the branch that established it."""

    feasible: bool
    reason: str
    square: tuple[Fraction, Fraction] | None = None


def _read(bounds: Pair) -> tuple[Fraction, Fraction]:
    if (isinstance(bounds, (tuple, list)) and len(bounds) == 2
            and all(type(v) in (int, Fraction) for v in bounds)):
        lo, hi = map(_fraction, bounds)
        if 0 < lo <= hi:
            return lo, hi
    raise ValueError("Each interval must be a list or tuple of two ordered positive ints or Fractions")


def assess(reports: Reports, *, ratio: Pair | None = None) -> Assessment:
    """Test four simultaneous population ranges on strictly positive support.

    Under P let X > 0 with finite Z = E_P[X**4]. Set dQ/dP = X**4/Z.
    Use ranges for E_P[X], E_P[X**2], E_Q[1/X], E_Q[1/X**2] in that order.
    The optional ratio bounds Z. All ranges are closed. Use lists or tuples
    with positive integer or Fraction endpoints, including for point reports.
    A feasible result demonstrates existence under the supplied constraints.
    It does not establish that sample means enclose population values.
    """
    if not isinstance(reports, (tuple, list)) or len(reports) != 4:
        raise ValueError("Supply four moment intervals")
    (a, high_a), (b, high_b), (c, high_c), (d, high_d) = map(_read, reports)
    low_z, high_z = _read(ratio) if ratio is not None else (b / high_d, high_b / d)

    # A constant has second moments x^2 and x^-2 and ratio x^4.
    left = max(a*a, b, 1/(high_c*high_c), 1/high_d)
    right = min(high_a*high_a, high_b, 1/(c*c), 1/d)
    if left <= right and left*left <= high_z and right*right >= low_z:
        return Assessment(True, "constant")

    # A nonconstant support requires strict variances. Start with the
    # coordinatewise extrema of the closed second-moment rectangle and strip.
    if b > high_z*high_d or high_b < low_z*d:
        return Assessment(False, "ratio")
    b_floor, d_floor = max(b, a*a), max(d, c*c)
    min_b = max(b_floor, low_z*d_floor)
    min_d = max(d_floor, b_floor/high_z)
    max_b = min(high_b, high_z*high_d)
    max_d = min(high_d, high_b/low_z)
    if min_b > max_b or min_d > max_d or max_b <= a*a or max_d <= c*c:
        return Assessment(False, "spread")

    # The best potential overlap is approached at the least pair. Equality
    # would require a zero atom or the constant case already considered.
    cap = min(high_a**2, min_b) * min(high_c**2, min_d)
    if cap <= (min_b * min_d)**2:
        return Assessment(False, "strict_overlap")

    # At the greatest pair the gap is smallest and both variances are largest.
    gap = a*c - max_b*max_d
    if gap > 0 and gap**2 > (max_b - a*a)*(max_d - c*c):
        v = max_d * gap / (max_b * (max_d - c*c))
        u = a/max_b + v*c/max_d
        return Assessment(False, "gram", (u, v))
    return Assessment(True, "nonconstant")


def verify_square(reports: Reports, square: Pair, *, ratio: Pair | None = None) -> bool:
    """Check that the reports force E_P[(1-uX+vX²)²] < 0 for (u, v).

    Use the same ranges as assess. The coefficients may be signed.
    False means this certificate did not establish a contradiction.
    """
    if not isinstance(reports, (tuple, list)) or len(reports) != 4:
        raise ValueError("Supply four moment intervals")
    if (not isinstance(square, (tuple, list)) or len(square) != 2
            or any(type(x) not in (int, Fraction) for x in square)):
        raise ValueError("Supply two integer or Fraction coefficients")
    u, v = map(_fraction, square)
    first, (b, B), third, (d, D) = map(_read, reports)
    if ratio is not None:
        low, high = _read(ratio)
        b, B, d, D = max(b, low*d), min(B, high*D), max(d, b/high), min(D, B/low)
        if b > B or d > D:
            return False

    # Multiply by the positive fourth report. The resulting polynomial
    # is affine in each report separately, so its maximum is at a vertex.
    return all(delta * (1 - 2*u*alpha + (u*u + 2*v)*beta)
               + beta*v*(v - 2*u*gamma) < 0
               for alpha, beta, gamma, delta in product(first, (b, B), third, (d, D)))
