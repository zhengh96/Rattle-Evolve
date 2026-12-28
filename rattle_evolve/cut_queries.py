"""Minimum fixed rank questions for an event along two ordered records with gaps."""
from dataclasses import dataclass
from itertools import product

Pair = tuple[int, int]
Triple = tuple[int, int, int]


def _counts(m, n, k):
    return range(max(0, m-k), min(m, n-k)+1)


def _neighbors(pair, step):
    i, j = pair
    return {(i, j), (i+step, j), (i, j+step), (i+step, j+step)}


def _avoiding(layers, step):
    """Reachable through the supplied layers without hitting the event."""
    reached = [layers[0]]
    for layer in layers[1:]:
        reached.append({v for v in layer if _neighbors(v, -step) & reached[-1]})
    return reached


@dataclass(frozen=True)
class Plan:
    slots: int
    counts: Pair
    last: int
    hits: frozenset[Triple]
    questions: tuple[Triple, ...]

    def decide(self, answers):
        """Return whether the event occurs. Supply bools in question order."""
        if not isinstance(answers, (tuple, list)) or not all(type(v) is bool for v in answers):
            raise TypeError("answers must be a list or tuple of booleans")
        if len(answers) != len(self.questions):
            raise ValueError("one answer per question required")
        low = [[max(0, m-k) for m in self.counts] for k in range(self.last+1)]
        high = [[min(m, self.slots-k) for m in self.counts] for k in range(self.last+1)]
        for (k, axis, r), answer in zip(self.questions, answers):
            if answer:
                low[k][axis] = max(low[k][axis], r)
            else:
                high[k][axis] = min(high[k][axis], r-1)

        # Smallest consistent count path. Each step loses at most one record per stream.
        for axis in (0, 1):
            for k in reversed(range(self.last)):
                low[k][axis] = max(low[k][axis], low[k+1][axis])
            for k in range(1, self.last+1):
                low[k][axis] = max(low[k][axis], low[k-1][axis]-1)
        if any(x > y for a, b in zip(low, high) for x, y in zip(a, b)):
            raise ValueError("answers cannot come from an ordered history")
        return any((k, *v) in self.hits for k, v in enumerate(low))


def plan(slots, counts, last, hits):
    """Find essential (cut, stream, rank from end) comparisons.

    Each stream independently occupies an arbitrary subset of the slots, one
    record per occupied slot. After cutting the first k slots the remaining
    counts are i and j. Provide every triggering (k, i, j) through cut last.
    """
    if (not isinstance(counts, (tuple, list)) or len(counts) != 2
            or any(type(x) is not int for x in (slots, last, *counts))):
        raise TypeError("expected integers and two counts")
    if not 0 <= last <= slots or any(not 0 <= m <= slots for m in counts):
        raise ValueError("counts and last cut must be in [0, slots]")
    counts = tuple(counts)
    blocked = [set() for _ in range(last+1)]
    for entry in hits:
        if (not isinstance(entry, (tuple, list)) or len(entry) != 3
                or any(type(v) is not int for v in entry)):
            raise TypeError("each hit must be a triple of integers")
        k, i, j = entry
        if not (0 <= k <= last and i in _counts(counts[0], slots, k)
                and j in _counts(counts[1], slots, k)):
            raise ValueError("hit outside feasible states")
        blocked[k].add((i, j))

    safe = [set(product(*(_counts(m, slots, k) for m in counts))) - bad
            for k, bad in enumerate(blocked)]
    left = _avoiding(safe, -1)
    right = _avoiding(safe[::-1], 1)[::-1]
    essential = set()
    for k in range(1, last+1):
        for v in left[k] & right[k]:
            for axis, step in product((0, 1), (-1, 1)):
                u = (v[0]+step, v[1]) if axis == 0 else (v[0], v[1]+step)
                if u not in blocked[k]:
                    continue
                # Two histories differing only here must share both sides.
                if not left[k-1] & _neighbors(v, 1) & _neighbors(u, 1):
                    continue
                if k < last and not right[k+1] & _neighbors(v, -1) & _neighbors(u, -1):
                    continue
                essential.add((k, axis, max(v[axis], u[axis])))
    events = frozenset((k, *v) for k, layer in enumerate(blocked) for v in layer)
    return Plan(slots, counts, last, events, tuple(sorted(essential)))
