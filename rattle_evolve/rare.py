"""Exact sampling requirements for distinguishing single-site failures."""
from collections.abc import Iterable
from dataclasses import dataclass
from fractions import Fraction
from math import ceil, floor

from ._exact import _fraction


def _number(x: int | Fraction) -> Fraction:
    if type(x) not in (int, Fraction):
        raise ValueError("Use Python integers or fractions")
    return _fraction(x)


def _draws(rate: Fraction, limit: Fraction) -> Fraction:
    """Invert the piecewise linear interpolation of misses at integer counts."""
    if rate == 1:
        return 1-limit
    miss = 1-rate
    # Bound the size of individual exact powers before exponentiating.
    last = 1_000_000 // miss.denominator.bit_length()
    lo, hi = 0, min(1, last)
    while miss**hi > limit:
        if hi == last:
            raise OverflowError("Exact power size limit exceeded")
        lo, hi = hi, min(last, 2*hi)
    while hi-lo > 1:
        mid = (lo+hi)//2
        if miss**mid > limit:
            lo = mid
        else:
            hi = mid
    prob = miss**lo
    return lo + (prob-limit)/(prob*rate)


@dataclass(frozen=True)
class Audit:
    """Allocation conditional on starting the audit at the requested power."""
    power: Fraction
    means: tuple[Fraction, ...]

    @property
    def cap(self) -> int:
        """Least hard draw limit with randomized allocation."""
        return ceil(sum(self.means))

    @property
    def fixed(self) -> int:
        """Least draw budget if the per-site counts must be fixed in advance."""
        return sum(map(ceil, self.means))

    @property
    def expected(self) -> Fraction:
        """Least expected draws under the event-free law, counting abstentions."""
        return self.power*sum(self.means)

    def counts(self, offset: int | Fraction) -> tuple[int, ...]:
        """Round with one shared uniform offset, independent of all outcomes."""
        prefix = _number(offset)
        if not 0 <= prefix < 1:
            raise ValueError("Offset must lie in [0,1)")
        result = []
        for mean in self.means:
            end = prefix + mean
            result.append(floor(end)-floor(prefix))
            prefix = end
        return tuple(result)


def audit_budget(rates: Iterable[int | Fraction], alpha: int | Fraction,
                 power: int | Fraction) -> Audit:
    """Plan binary checks against an event at any one site.

    Under the good law no event can occur. Under alternative i each draw at
    site i independently reveals an event with probability rates[i] in (0,1].
    All other sites remain silent. One draw costs one. Pass probability must
    be at least power under the good law and at most alpha under each alternative.
    Use exact rational inputs with 0 < alpha < power <= 1.

    See the rare guide for randomized abstention and rounding. A power-size
    guard can raise OverflowError without making a statistical decision.
    """
    a, b = _number(alpha), _number(power)
    if not 0 < a < b <= 1:
        raise ValueError("Require 0 < alpha < power <= 1")
    q = tuple(map(_number, rates))
    if not q or not all(0 < x <= 1 for x in q):
        raise ValueError("Supply one or more detection probabilities in (0,1]")
    return Audit(b, tuple(_draws(x, a/b) for x in q))
