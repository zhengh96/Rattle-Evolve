"""Finite-lot inspections with exact replacement of every checked answer."""
from fractions import Fraction
from math import comb
from typing import NamedTuple

from ._exact import _fraction


class Report(NamedTuple):
    stops: tuple[tuple[int, int], ...]
    checks: tuple[Fraction, ...]
    risk: tuple[Fraction, ...]

    @property
    def worst_risk(self) -> Fraction:
        return max(map(_fraction, self.risk))


def _fixed(stops, last):
    if not isinstance(stops, (list, tuple)) or not stops:
        raise ValueError("supply a nonempty list or tuple of checkpoints")
    fixed = {}
    previous = -1
    for pair in stops:
        if not isinstance(pair, (list, tuple)) or len(pair) != 2:
            raise ValueError("a checkpoint needs (count, threshold)")
        t, cut = pair
        if type(t) is not int or type(cut) is not int or not (previous < t <= last and -1 <= cut <= t):
            raise ValueError("invalid checkpoint or threshold")
        fixed[t] = cut
        previous = t
    if fixed.get(last) != last:
        raise ValueError("the final checkpoint must be (n-k, n-k)")
    return fixed


def assess(n: int, k: int, stops=None) -> Report:
    """Return exact mean checks and violation risks indexed by initial defect count.

    Fix predictions and draw a uniform permutation without replacement.
    At (t, cut), stop if the first t items contain at most cut defects.
    Replace all inspected predictions with trusted answers. A violation
    leaves more than k defective items. With stops=None, construct a
    schedule with worst risk at most 1/20. A supplied schedule is scored
    even if unsafe. Compare report.worst_risk with your limit before use.
    """
    if type(n) is not int or type(k) is not int or not 0 <= k <= n <= 512:
        raise ValueError("need integer 0 <= k <= n <= 512")
    last = n - k
    if stops is None:
        limits = {min(last, (n*i + 19)//20): None for i in range(1, 21)}
    else:
        limits = _fixed(stops, last)
    totals = [comb(n, f) for f in range(n + 1)]
    cost, unsafe, mass = ([0] * (n + 1) for _ in range(3))
    active = [1]
    previous = 0
    schedule = []
    for t, limit in limits.items():
        # Count only prefixes that have not already stopped.
        for _ in range(previous, t):
            active = [a + b for a, b in zip([0] + active, active + [0])]
        previous = t
        suffixes = [comb(n - t, r) for r in range(n - t + 1)]
        cut = -1
        for j in range((t if limit is None else limit) + 1):
            if active[j]:
                # j observed defects and r unseen ones imply total j+r.
                ways = [active[j] * count for count in suffixes]
                if limit is None and any(
                    20 * (unsafe[j+r] + ways[r]) > totals[j+r]
                    for r in range(k + 1, len(ways))
                ):
                    break
                for r, count in enumerate(ways):
                    mass[j+r] += count
                    cost[j+r] += t * count
                    if r > k:
                        unsafe[j+r] += count
                active[j] = 0
            cut = j
        schedule.append((t, cut))
    if mass != totals:
        raise ArithmeticError("incomplete stopping distribution")
    return Report(tuple(schedule),
                  tuple(map(Fraction, cost, totals)),
                  tuple(map(Fraction, unsafe, totals)))


def severe_floor(required: int, mutable: int, alpha=Fraction(1, 20)) -> Fraction:
    """Necessary expected checks for a uniform bound on missing any severe error.

    Pay for required items unconditionally. Count only OTHER positions
    that can be severe with every other observation unchanged. Unchecked
    predictions stay frozen and a purchase reveals only a single answer.
    """
    if any(type(x) is not int or x < 0 for x in (required, mutable)):
        raise ValueError("counts must be nonnegative integers")
    if type(alpha) in (int, Fraction):
        alpha = _fraction(alpha)
        if 0 <= alpha < 1:
            return required + (1 - alpha) * mutable
    raise ValueError("use an exact risk in [0, 1)")
