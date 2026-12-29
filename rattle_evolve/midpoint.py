"""Draw from a geometric midpoint using two independent stopped rejection runs."""
from collections.abc import Callable, Sequence
from dataclasses import dataclass
from fractions import Fraction
from typing import Generic, TypeVar

from ._exact import _fraction

T = TypeVar("T")
Pick = Callable[[int], int]


@dataclass(frozen=True)
class Run(Generic[T]):
    """Ordered successful marks and (G/M1)/(F/M0) at each, always in this direction."""

    trials: int
    marks: tuple[T, ...]
    ratios: tuple[int | Fraction, ...]

    def __post_init__(self) -> None:
        if (type(self.trials) is not int or not isinstance(self.marks, tuple)
                or not isinstance(self.ratios, tuple) or not 1 <= len(self.marks) <= self.trials
                or len(self.ratios) != len(self.marks)):
            raise ValueError("need a trial count and nonempty matching tuples of hits and ratios")
        if any(type(q) not in (int, Fraction) for q in self.ratios):
            raise ValueError("need positive integer or Fraction ratios")
        # A Fraction may retain fixed-width components even after reduction.
        ratios = tuple(q if type(q) is int else _fraction(q) for q in self.ratios)
        if any(q <= 0 for q in ratios):
            raise ValueError("need positive integer or Fraction ratios")
        object.__setattr__(self, "ratios", ratios)


def _pick(draw: Pick, n: int) -> int:
    x = draw(n)
    if type(x) is not int or not 0 <= x < n:
        raise ValueError("expected a uniform integer in range(n)")
    return x


def _thin(a: int, b: int, draw: Pick) -> bool:
    """Compare a uniform with 2 sqrt(ab)/(a+b) without rounding the root."""
    if a == b:
        return True
    unit = 1 << 32
    left = 0
    size = 1
    while True:
        left = left * unit + _pick(draw, unit)
        size *= unit
        target = 4 * a * b * size * size
        if ((left + 1) * (a + b))**2 <= target:
            return True
        if (left * (a + b))**2 >= target:
            return False


def sample(left: Run[T], right: Run[T], count: int,
           fresh: Callable[[int], Sequence[T]], randbelow: Pick) -> tuple[T, ...]:
    """Always keep the entire result, including any fresh independent midpoint draws.

    Acquisition, ratios and randomness must satisfy the midpoint guide. Replaying
    a fixed pair of runs cannot supply additional independent batches.
    """
    if type(count) is not int or count < 1:
        raise ValueError("count must be a positive integer")
    if left is right:
        raise ValueError("need two independent runs")
    runs = (left, right)
    remaining = [len(r.marks) for r in runs]
    used = [0, 0]
    ticks = [0, 0]
    out = []
    while len(out) < count and min(remaining):
        # Relative speeds depend on revealed trials only. The final trial numbers
        # enter only the reconstruction of the chosen stream.
        a = remaining[0] * (1 + ticks[0]) * (1 + used[1])
        b = remaining[1] * (1 + ticks[1]) * (1 + used[0])
        i = int(_pick(randbelow, a + b) >= a)
        ticks[i] += 1
        r = runs[i]
        future = r.trials - ticks[i]
        if future and _pick(randbelow, future) >= remaining[i] - 1:
            continue
        j = used[i]
        used[i] += 1
        remaining[i] -= 1
        q = r.ratios[j]
        if _thin(q.numerator * b, q.denominator * a, randbelow):
            out.append(r.marks[j])
    missing = count - len(out)
    if missing:
        suffix = tuple(fresh(missing))
        if len(suffix) != missing:
            raise ValueError("incorrect number of fresh midpoint draws")
        out.extend(suffix)
    return tuple(out)
