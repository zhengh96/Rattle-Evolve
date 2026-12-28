"""Replay independent rejection runs with external integer proposal masses."""
from bisect import bisect_right
from collections.abc import Callable, Sequence
from dataclasses import dataclass
from itertools import accumulate


@dataclass(frozen=True)
class Stop:
    """Stop exactly at hit number hits, on trial trials. Mass includes any prior."""

    hits: int
    trials: int
    mass: int

    def __post_init__(self) -> None:
        if not all(type(x) is int and x > 0 for x in (self.hits, self.trials, self.mass)):
            raise ValueError("hits, trials and mass must be positive integers")
        if self.trials < self.hits:
            raise ValueError("fewer trials than hits")


def replay(sources: Sequence[Stop], count: int,
           randbelow: Callable[[int], int]) -> tuple[tuple[int, int], ...]:
    """Return zero-based (source, accepted mark) indices.

    The distributional promise averages over fresh, independent archives.
    See the stopped guide for acquisition assumptions and cost limits.
    """
    if not sources or type(count) is not int or not 1 <= count <= min(s.hits for s in sources):
        raise ValueError("request between one and the smallest stored hit count")

    def choice(n: int) -> int:
        x = randbelow(n)
        if type(x) is not int or not 0 <= x < n:
            raise ValueError("randbelow must return a uniform integer in range(n)")
        return x

    cuts = list(accumulate(s.mass for s in sources))
    remaining = [s.trials for s in sources]
    used = [0] * len(sources)
    selected = []
    while len(selected) < count:
        i = bisect_right(cuts, choice(cuts[-1]))
        remaining[i] -= 1
        # Reserve the final successful trial. The earlier positions are exchangeable.
        if remaining[i] == 0 or choice(remaining[i]) < sources[i].hits - used[i] - 1:
            selected.append((i, used[i]))
            used[i] += 1
    return tuple(selected)
