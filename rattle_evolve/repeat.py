"""Evaluate a fixed rule for buying second measurements on a triplicate archive."""

from collections.abc import Sequence
from dataclasses import dataclass
from fractions import Fraction
from math import comb, isfinite

from ._exact import _fraction

Triple = tuple[Fraction, Fraction, Fraction]


@dataclass(frozen=True)
class Evaluation:
    """Losses and gains per item, plus conditional purchase probabilities."""

    baseline: Fraction
    loss: Fraction
    between: Fraction
    within: Fraction
    probabilities: tuple[Triple, ...]

    def expected_cost(self, costs) -> Fraction:
        """Price only the additional trials in the same row and trial order.

        Supply positive costs in one common unit. The policy still buys a
        fixed count. An expected cost cannot enforce a per-run limit.
        """
        if len(_sequence(costs)) != len(self.probabilities):
            raise ValueError("expected one cost triple per item")
        bill = Fraction()
        for prices, probs in zip(costs, self.probabilities, strict=True):
            t = _triple(prices)
            if min(t) <= 0:
                raise ValueError("trial costs must be positive")
            for j, probability in enumerate(probs):
                bill += _fraction(probability) * (t[j-1] + t[j-2]) / 6
        return bill


def _number(x):
    if type(x) in (int, Fraction):
        return _fraction(x)
    if type(x) is float and isfinite(x):
        return Fraction(x)
    raise ValueError("expected a finite float, int or Fraction")


def _sequence(x):
    if not isinstance(x, Sequence) or isinstance(x, (str, bytes, bytearray)):
        raise ValueError("expected an ordered sequence")
    return x


def _triple(row):
    if len(_sequence(row)) != 3:
        raise ValueError("each item requires exactly three trials")
    return tuple(map(_number, row))


def _probabilities(scores, budget):
    # Before a candidate, a rival has 0, 1, 2 or 3 winning pilot choices.
    # A descending sweep tracks how many rivals belong to each category.
    n = len(scores)
    counts = [n, 0, 0, 0]
    previous = [0] * n
    result = [[None] * 3 for _ in scores]
    order = sorted((-s, i, j) for i, row in enumerate(scores)
                   for j, s in enumerate(row))
    prefixes = {}

    def probability():
        _, b, c, certain = counts
        last = budget - certain - 1
        if last < 0:
            return Fraction(0)
        if last >= b + c:
            return Fraction(1)
        # Cumulative coefficients of (1 + 2z)^c.
        if c not in prefixes:
            cumulative = [1]
            for k in range(1, c + 1):
                cumulative.append(cumulative[-1] + comb(c, k) * 2**k)
            prefixes[c] = cumulative
        # Convolve with (2 + z)^b only as far as the budget allows.
        successes = sum(comb(b, j) * 2**(b - j) * prefixes[c][min(c, last - j)]
                        for j in range(min(b, last) + 1))
        return Fraction(successes, 3**(b + c))

    for _, i, j in order:
        counts[previous[i]] -= 1
        result[i][j] = probability()
        previous[i] += 1
        counts[previous[i]] += 1
    return tuple(tuple(row) for row in result)


def evaluate(values, priorities, budget: int) -> Evaluation:
    """Integrate all assignments of the three trials to pilot, repeat and target.

    Each row is a single item. A priority must use only its matching pilot
    and information available before purchasing any repeats. Higher scores
    win, with input row order breaking ties. Freeze this order in advance.
    The actual prediction averages the pilot and repeat if selected.
    All arithmetic uses rational values, including exact stored floats.
    """
    x = tuple(map(_triple, _sequence(values)))
    s = tuple(map(_triple, _sequence(priorities)))
    n = len(x)
    if not n or len(s) != n:
        raise ValueError("expected matching nonempty tables")
    if type(budget) is not int or not 0 <= budget <= n:
        raise ValueError("budget must be an integer between zero and the item count")
    p = _probabilities(s, budget)
    total = gain = between = Fraction()
    for row, probs in zip(x, p):
        energy = sum((row[j] - row[j-1])**2 for j in range(3))
        total += energy / 3
        between += sum(probs) * energy / 36
        for j, q in enumerate(probs):
            a, b = row[j] - row[j-1], row[j] - row[j-2]
            gain += q * (a*b - (a*a + b*b)/8) / 3
    return Evaluation(total/n, (total-gain)/n, between/n, (gain-between)/n, p)
