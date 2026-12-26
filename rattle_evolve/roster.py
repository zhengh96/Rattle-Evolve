"""Count outcomes on a fixed list of origins, allowing truncated observations."""
from collections.abc import Iterable
from dataclasses import dataclass
from fractions import Fraction


@dataclass(frozen=True)
class Counts:
    missed: int
    hit: int
    unresolved: int

    @property
    def fractions(self) -> tuple[Fraction, Fraction]:
        size = self.missed + self.hit + self.unresolved
        return Fraction(self.missed, size), Fraction(size - self.hit, size)


def first_window(
    duration: int, records: Iterable[tuple[str, int, int | None]]
) -> Counts:
    """Supply (unique origin ID, prefix length, one-based first hit or None).

    Count the original starts only. A continuation must be joined to its
    parent before calling. Every observation up to the prefix length must
    have been checked, even if the prefix is shorter than the requested
    duration. The fractions bound the listed outcomes only.
    """
    if type(duration) is not int or duration < 1:
        raise ValueError("duration must be a positive integer")
    seen = set()
    hit = missed = 0
    for key, through, first in records:
        if not isinstance(key, str) or not key.strip() or key in seen:
            raise ValueError("supply one nonempty, unique string per origin")
        seen.add(key)
        if type(through) is not int or through < 0:
            raise ValueError("prefix length must be a nonnegative integer")
        if first is not None and (type(first) is not int or not 1 <= first <= through):
            raise ValueError("first hit must be an observed one-based index or None")
        if first is not None and first <= duration:
            hit += 1
        elif through >= duration:
            missed += 1
    if not seen:
        raise ValueError("an empty roster has no defined fraction")
    return Counts(missed, hit, len(seen) - hit - missed)
