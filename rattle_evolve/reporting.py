"""Worst loss from merging initial signals before a two-action funding decision."""
from bisect import bisect_left
from dataclasses import dataclass
from fractions import Fraction


@dataclass(frozen=True)
class Certificate:
    loss: Fraction
    budget: Fraction
    successes: tuple[int, ...]


def audit(counts, labels, *, max_states: int = 10000) -> Certificate:
    """Compare keeping a distinct signal per row with keeping only its label.

    counts are positive integer relative frequencies, labels are nonempty
    strings. Allow randomized funding subject to an expected budget. Future
    conditional rewards can range independently over [0,1]. Return the largest
    achievable loss and a binary witness at a common budget. Witness indices
    are zero based. This is a finite decision model with known frequencies.
    max_states limits the total number of distinct subset masses across
    non-singleton groups, counting zero once per group. It does not cap time.
    """
    counts, labels = tuple(counts), tuple(labels)
    if not counts or len(counts) != len(labels):
        raise ValueError("provide the same nonzero number of counts and labels")
    if type(max_states) is not int or max_states < 1:
        raise ValueError("max_states must be a positive integer")
    groups = {}
    for i, (n, label) in enumerate(zip(counts, labels, strict=True)):
        if type(n) is not int or n < 1 or not isinstance(label, str) or not label.strip():
            raise ValueError("positive integer counts and nonempty string labels required")
        groups.setdefault(label, []).append(i)

    # A state is a distinct subset mass in one merged group. Retain a
    # predecessor for a binary reward witness without storing entire subsets.
    tables = []
    prices = {Fraction(0)}
    remaining = max_states
    for indices in groups.values():
        if len(indices) == 1:
            continue
        parent = {0: None}
        remaining -= 1
        for i in indices:
            for before in list(parent):
                after = before + counts[i]
                if after not in parent:
                    if remaining <= 0:
                        raise OverflowError("subset mass limit exceeded")
                    remaining -= 1
                    parent[after] = (before, i)
        keys = sorted(parent)
        total = keys[-1]
        prices.update(Fraction(x, total) for x in keys)
        tables.append((total, keys, parent))

    best = Fraction(0)
    selected = []
    for price in sorted(prices):
        value = Fraction(0)
        choices = []
        for total, keys, _ in tables:
            # Only the subset masses bracketing price * total can be optimal.
            k = bisect_left(keys, price * total)
            left = keys[max(0, k-1)]
            right = keys[k]
            gain, choice = max((left*(1-price), left), ((total-right)*price, right))
            value += gain
            choices.append(choice)
        if value > best:
            best, selected = value, choices

    witness = []
    for mass, (_, _, parent) in zip(selected, tables, strict=True):
        while mass:
            mass, i = parent[mass]
            witness.append(i)
    scale = sum(counts)
    budget = Fraction(sum(counts[i] for i in witness), scale)
    return Certificate(best / scale, budget, tuple(sorted(witness)))
