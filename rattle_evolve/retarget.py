"""Sharp second-moment guarantees for changes to a finite target."""
from fractions import Fraction
from typing import TypeAlias

from ._exact import _fraction

Number: TypeAlias = int | Fraction


def guarantees(moment: Number, spread: Number, *, limit: Number) -> bool:
    """Does every allowed change keep the new population moment <= limit?

    For positive finite probability laws R and Q, moment bounds sum R²/Q.
    Change R to P proportional to R*w with max(w)/min(w) <= spread.
    False means that the supplied summaries alone cannot guarantee the limit.
    """
    if any(type(v) not in (int, Fraction) for v in (moment, spread, limit)):
        raise TypeError("expected int or Fraction")
    c, b, h = map(_fraction, (moment, spread, limit))
    if c < 1 or b < 1:
        raise ValueError("moment and spread must each be at least one")
    if h < c:
        return False
    if b == 1:
        return True
    if b*(c-1) >= 1:
        return 1 + b*b*(c-1) <= h

    # For the interior peak, isolate a nonnegative square root before squaring.
    left = h*(4*b + (b-1)**2*(c-1)) - c*(b+1)**2
    return left >= 0 and left*left >= 16*h*h*b*(b-1)**2*(c-1)
