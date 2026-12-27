"""Fixed-size stratified retention for future bounded measurements."""
from collections.abc import Mapping, Sequence
from dataclasses import dataclass
from fractions import Fraction as Q
from functools import cache
from itertools import pairwise
from math import isqrt, lcm
from random import Random

from ._exact import _fraction

_SCALE = 1 << 72


def _squared(v):
    return sum(x*x for x in v)


def _balance(block):
    """Minimize the signed norm. A simultaneous sign flip leaves it unchanged."""
    states = [(block[0], (1,))]
    for row in block[1:]:
        states = [(tuple(x+s*y for x, y in zip(v, row)), bits+((1+s)//2,))
                  for v, bits in states for s in (-1, 1)]
    return min((_squared(v), bits) for v, bits in states)


@dataclass(frozen=True)
class Plan:
    """Create via plan(). Risk is expected squared error averaged over coordinates."""
    rows: tuple[tuple[int, ...], ...]
    ends: tuple[int, ...]
    probabilities: tuple[Q, ...]
    lower: Q
    worst: Q
    witness: tuple[int, ...]

    def _blocks(self):
        return pairwise((0,) + self.ends)

    def sample(self, rng: Random) -> tuple[int, ...]:
        """Use one fresh uniform integer per block. Record the returned indices."""
        retained = []
        for lo, hi in self._blocks():
            p = self.probabilities[lo:hi]
            scale = lcm(*(x.denominator for x in p))
            ticket = rng.randrange(scale)
            for i, x in enumerate(p, lo):
                ticket -= x.numerator * (scale // x.denominator)
                if ticket < 0:
                    retained.append(i)
                    break
        return tuple(retained)

    def _check(self, observed):
        if not isinstance(observed, Mapping) or len(observed) != len(self.ends):
            raise ValueError("A mapping with one index per block is required")
        labels = {}
        message = "Use integer indices and exact labels in [0,1]"
        for i, y in observed.items():
            if type(i) is not int or type(y) not in (int, Q):
                raise ValueError(message)
            labels[i] = _fraction(y)
            if not 0 <= labels[i] <= 1:
                raise ValueError(message)
        if any(not lo <= i < hi for i, (lo, hi) in zip(sorted(labels), self._blocks())):
            raise ValueError("Expected one zero-based index per block")
        return labels

    def estimate(self, observed: Mapping[int, int | Q]) -> tuple[Q, ...]:
        """Midpoint estimator. The labels must be independent of the draw."""
        observed = self._check(observed)
        result = [Q(sum(col), 2) for col in zip(*self.rows)]
        for i, y in observed.items():
            delta = (y - Q(1, 2)) / self.probabilities[i]
            for j, x in enumerate(self.rows[i]):
                result[j] += x * delta
        return tuple(result)

    def bounds(self, observed: Mapping[int, int | Q]) -> tuple[tuple[Q, Q], ...]:
        """Sharp separate ranges, including for labels chosen after seeing the draw."""
        observed = self._check(observed)
        answer = []
        for col in zip(*self.rows):
            low = high = Q(0)
            for i, x in enumerate(col):
                if i in observed:
                    low += x * observed[i]
                    high += x * observed[i]
                else:
                    low += min(x, 0)
                    high += max(x, 0)
            answer.append((low, high))
        return tuple(answer)


def plan(rows: Sequence[Sequence[int]], count: int, *, max_size: int = 12) -> Plan:
    """Choose count contiguous blocks, one observation per block.

    Row i is the signed coefficient vector multiplying one unknown label h_i.
    Each label is in [0,1]. See the guide for the minimax class and the gap.
    """
    if not isinstance(rows, Sequence) or any(
            not isinstance(row, Sequence) or isinstance(row, (str, bytes, bytearray))
            for row in rows):
        raise ValueError("Expected an ordered sequence of integer rows")
    data = tuple(tuple(row) for row in rows)
    n = len(data)
    if (type(max_size) is not int or not 1 <= max_size <= 12 or
            type(count) is not int or not 1 <= count <= n <= count * max_size):
        raise ValueError("Infeasible count or block size outside 1..12")
    d = len(data[0])
    if any(len(row) != d or any(type(x) is not int for x in row) or not any(row)
           for row in data):
        raise ValueError("Use nonzero integer vectors of the same dimension")

    lengths = [isqrt(_squared(v)*_SCALE**2) for v in data]

    @cache
    def block(lo, hi):
        minimum, bits = _balance(data[lo:hi])
        # Round norms down before summing. The optimal cost is nonnegative.
        lower = max(0, sum(lengths[lo:hi])**2 - minimum*_SCALE**2)
        return lower, minimum, bits

    # Prefix length -> (lower bound in scaled units, exclusive right ends).
    best = {0: (0, ())}
    for used in range(1, count+1):
        remaining = count-used
        first = max(used, n-remaining*max_size)
        last = min(used*max_size, n-remaining)
        best = {
            hi: min((best[lo][0]+block(lo, hi)[0], best[lo][1]+(hi,))
                    for lo in range(max(0, hi-max_size), hi) if lo in best)
            for hi in range(first, last+1)
        }

    lower, ends = best[n]
    probabilities = []
    witness = []
    cost = Q(0)
    for lo, hi in pairwise((0,)+ends):
        _, minimum, bits = block(lo, hi)
        total = sum(lengths[lo:hi])
        witness.extend(bits)
        cost -= minimum
        for i in range(lo, hi):
            p = Q(lengths[i], total)
            probabilities.append(p)
            cost += _squared(data[i]) / p
    return Plan(data, ends, tuple(probabilities), Q(lower, 4*d*_SCALE**2),
                cost/(4*d), tuple(witness))
