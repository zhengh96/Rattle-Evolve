"""Exact stationary binary return bounds on a sparse histogram of future words."""
from dataclasses import dataclass, fields


@dataclass(frozen=True)
class Certificate:
    """A maximizing score (zero outside the histogram) and a matching upper bound."""
    total: int
    scores: dict[str, int]
    plan: tuple[tuple[str, str, int], ...]
    left: dict[str, int]
    right: dict[str, int]


def _words(counts):
    if type(counts) is not dict or not counts:
        raise ValueError("Expected a nonempty histogram")
    for word, n in counts.items():
        if type(word) is not str or not word or set(word) - {"0", "1"}:
            raise ValueError("Expected nonempty binary strings")
        if type(n) is not int or n <= 0:
            raise ValueError("Expected positive integer counts")
    if len({len(w) for w in counts}) != 1:
        raise ValueError("All words must have the same width")
    return sorted(counts)


def _edges(words):
    """Yield overlap length, endpoints and cost using linear-time prefix matching."""
    for y in words:
        target = "0" + y
        # KMP failure links for the prefixes of this target.
        failure = [0] * len(target)
        for i in range(1, len(target)):
            k = failure[i-1]
            while k and target[k] != target[i]:
                k = failure[k-1]
            failure[i] = k + (target[k] == target[i])
        for x in words:
            # Omitting the leading zero of 0x forces a proper overlap, even on loops.
            k = 0
            for bit in x:
                while k and target[k] != bit:
                    k = failure[k-1]
                k += target[k] == bit
            yield k, x, y, x.count("1", 0, len(x) - k)


def _potentials(words, costs, plan):
    # Bellman-Ford in pairs of steps. Forward costs apply to every edge,
    # reverse costs only to occupied edges. Start at distance 0 on the left.
    distance = dict.fromkeys(words, 0)
    for _ in words:
        right = {y: min(distance[x] + costs[x, y] for x in words) for y in words}
        changed = False
        for x, y, _ in plan:
            candidate = right[y] - costs[x, y]
            if candidate < distance[x]:
                distance[x] = candidate
                changed = True
        if not changed:
            return {x: -distance[x] for x in words}, right
    raise ArithmeticError("Negative cycle in the transport residual graph")


def solve(counts: dict[str, int]) -> Certificate:
    """Maximize sum(counts[w] * f(w)) for a nonempty positive integer histogram.

    Words are equal-width, nonempty binary strings. For every stationary binary
    process with P(1)=p<1, the nonnegative f of the next word must have mean
    at most p/(1-p) conditional on a zero at the current position.
    """
    words = _words(counts)
    supply, demand = counts.copy(), counts.copy()
    plan = []
    costs = {}
    for _, x, y, cost in sorted(_edges(words), key=lambda edge: edge[0], reverse=True):
        costs[x, y] = cost
        n = min(supply[x], demand[y])
        if n:
            plan.append((x, y, n))
            supply[x] -= n
            demand[y] -= n
    left, right = _potentials(words, costs, plan)
    scores = {w: max(0, left[w] + right[w]) for w in words}
    total = sum(n * costs[x, y] for x, y, n in plan)
    return Certificate(total, scores, tuple(plan), left, right)


def verify(counts: dict[str, int], certificate: Certificate) -> None:
    """Raise ValueError unless the plan and scores certify the same optimum."""
    words = _words(counts)
    c = certificate
    if type(c) is not Certificate or any(not hasattr(c, f.name) for f in fields(Certificate)):
        raise ValueError("Incomplete certificate")
    if type(c.total) is not int or type(c.plan) is not tuple:
        raise ValueError("Invalid certificate structure")
    for table in (c.left, c.right, c.scores):
        if (type(table) is not dict or
                any(type(k) is not str or type(v) is not int for k, v in table.items()) or
                table.keys() != counts.keys()):
            raise ValueError("Expected integer values on exactly the observed words")
    for w in words:
        if c.scores[w] != max(0, c.left[w] + c.right[w]):
            raise ValueError("Score does not match potentials")
    supply, demand = counts.copy(), counts.copy()
    flow = {}
    for edge in c.plan:
        if type(edge) is not tuple or len(edge) != 3:
            raise ValueError("Expected transport triples")
        x, y, n = edge
        if (type(x) is not str or type(y) is not str or x not in counts or y not in counts
                or type(n) is not int or n <= 0):
            raise ValueError("Invalid transport edge")
        supply[x] -= n
        demand[y] -= n
        flow[x, y] = flow.get((x, y), 0) + n
    if any(supply.values()) or any(demand.values()):
        raise ValueError("Wrong transport margins")
    primal = 0
    for _, x, y, cost in _edges(words):
        n = flow.get((x, y), 0)
        dual = c.left[x] + c.right[y]
        if dual > cost or (n and dual != cost):
            raise ValueError("Infeasible dual or slack on an occupied edge")
        primal += n * cost
    if primal != c.total or sum(counts[w] * c.scores[w] for w in words) != c.total:
        raise ValueError("Inconsistent objectives")
