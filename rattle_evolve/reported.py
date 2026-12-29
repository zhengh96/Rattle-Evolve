"""Exact consistency of the requested differences on a common integer scale."""
from typing import Iterable, NamedTuple


Row = tuple[str, str, str, int, int]


class Assignment(NamedTuple):
    values: dict[str, int]


class Conflict(NamedTuple):
    # +1 uses the lower bound, -1 uses the negated upper bound.
    steps: tuple[tuple[str, int], ...]


def _links(rows):
    links, names = {}, set()
    for row in rows:
        if type(row) not in (tuple, list) or len(row) != 5:
            raise ValueError("expected ID, left, right, lower, upper")
        key, a, b, lo, hi = row
        if any(type(x) is not str or not x.strip() for x in (key, a, b)):
            raise ValueError("expected nonempty string identifiers")
        if type(lo) is not int or type(hi) is not int or lo > hi:
            raise ValueError("expected ordered integer bounds")
        if (key, 1) in links:
            raise ValueError("duplicate report ID")
        names.update((a, b))
        links[key, 1] = (b, a, lo)
        links[key, -1] = (a, b, -hi)
    if not links:
        raise ValueError("no reports")
    return links, names


def _check(links, names, answer):
    if isinstance(answer, Assignment):
        values = answer.values
        if (type(values) is not dict or values.keys() != names
                or any(type(v) is not int for v in values.values())):
            raise ValueError("one integer required per item")
        for s, t, weight in links.values():
            if values[t] - values[s] < weight:
                raise ValueError("violated report")
        return
    if not isinstance(answer, Conflict) or type(answer.steps) is not tuple or not answer.steps:
        raise ValueError("expected assignment or nonempty conflict")
    start = last = None
    total = 0
    for step in answer.steps:
        if (type(step) is not tuple or len(step) != 2 or type(step[0]) is not str
                or type(step[1]) is not int or step not in links):
            raise ValueError("unrecognized report or direction")
        s, t, weight = links[step]
        if start is None:
            start = s
        elif last != s:
            raise ValueError("disconnected walk")
        last = t
        total += weight
    if start != last or total <= 0:
        raise ValueError("expected a strictly positive closed walk")


def verify(rows: Iterable[Row], answer: Assignment | Conflict) -> None:
    """Check a certificate against the source rows without running the solver."""
    links, names = _links(rows)
    _check(links, names, answer)


def solve(rows: Iterable[Row]) -> Assignment | Conflict:
    """Each row asserts lower <= value[left] - value[right] <= upper.

    Use unique report IDs and one integer unit for all bounds. A feasible
    assignment need not be unique. No comparison is added between unpaired items.
    """
    links, names = _links(rows)
    # Only the largest lower bound on a directed difference is binding.
    active = {}
    for key, (s, t, weight) in links.items():
        if (s, t) not in active or weight > active[s, t][0]:
            active[s, t] = (weight, key)
    height = dict.fromkeys(sorted(names), 0)
    parent = {}
    for _ in names:
        changed = None
        for (s, t), (weight, key) in active.items():
            if height[t] < height[s] + weight:
                height[t] = height[s] + weight
                parent[t] = (s, key)
                changed = t
        if changed is None:
            result = Assignment(height)
            _check(links, names, result)
            return result
        trail, seen = [], {}
        u = changed
        while u in parent:
            if u in seen:
                result = Conflict(tuple(reversed(trail[seen[u]:])))
                _check(links, names, result)
                return result
            seen[u] = len(trail)
            u, direction = parent[u]
            trail.append(direction)
    raise ArithmeticError("relaxation did not produce a certificate")


class Packing(NamedTuple):
    """A feasible table and walks that must miss distinct target rows."""

    witness: Assignment
    conflicts: tuple[Conflict, ...]


class Bounds(NamedTuple):
    lower: int
    upper: int


def _scope(required, targets):
    rows = required + targets
    links, names = _links(rows) if rows else ({}, set())
    return links, names, {row[0] for row in targets}


def _consume(links, names, targets, unused, conflict):
    if type(conflict) is not Conflict:
        raise ValueError("expected a signed conflict")
    _check(links, names, conflict)
    charged = {key for key, _ in conflict.steps} & targets
    if not charged:
        raise ValueError("required rows are inconsistent")
    if not charged <= unused:
        raise ValueError("a target occurs in more than one conflict")
    unused.difference_update(charged)


def verify_packing(required: Iterable[Row], targets: Iterable[Row], proof: Packing) -> Bounds:
    """Certify bounds on the most target rows that can hold on one scale.

    No search is performed. The witness must cover all named items and
    satisfy every required row. Each target counts once, even if repeated
    within one walk. Required rows may recur across walks.
    """
    hard, goals = list(required), list(targets)
    links, names, ids = _scope(hard, goals)
    if (type(proof) is not Packing or type(proof.conflicts) is not tuple
            or type(proof.witness) is not Assignment):
        raise ValueError("expected an assignment and a tuple of conflicts")
    _check({k: v for k, v in links.items() if k[0] not in ids}, names, proof.witness)
    values = proof.witness.values
    lower = sum(lo <= values[a] - values[b] <= hi for _, a, b, lo, hi in goals)
    unused = ids.copy()
    for conflict in proof.conflicts:
        _consume(links, names, ids, unused, conflict)
    return Bounds(lower, len(ids) - len(proof.conflicts))


def pack_conflicts(required: Iterable[Row], targets: Iterable[Row], *,
                   initial: Iterable[Conflict] = ()) -> Packing:
    """Greedily collect conflicts that share no target IDs, starting from optional seeds.

    IDs must be unique across both inputs. Infeasible required rows raise
    ValueError. Use verify_packing to get the achieved count and the upper
    bound. An open gap is possible and depends on order and seeds.
    """
    hard, goals = list(required), list(targets)
    links, names, ids = _scope(hard, goals)
    unused = ids.copy()
    conflicts = list(initial)
    for conflict in conflicts:
        _consume(links, names, ids, unused, conflict)
    while True:
        rows = hard + [row for row in goals if row[0] in unused]
        answer = solve(rows) if rows else Assignment({})
        if isinstance(answer, Assignment):
            values = dict.fromkeys(sorted(names), 0)
            values.update(answer.values)
            return Packing(Assignment(values), tuple(conflicts))
        _consume(links, names, ids, unused, answer)
        conflicts.append(answer)
