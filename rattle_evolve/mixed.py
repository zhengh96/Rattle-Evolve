"""Research implementation for several completions. Small finite rational alphabets."""

from collections import Counter
from fractions import Fraction as F
from itertools import combinations, combinations_with_replacement, product
from math import comb
from types import MappingProxyType

from .grouped import Policy, number


def _inclusions(alphabet, k, s, choose):
    """Check the full action law, including interchangeable labels and omitted zeros."""
    bags, one, two = {}, {}, {}
    actions = tuple(combinations(range(k), s))
    baseline = F(comb(s, 2), comb(k, 2))
    for xs in product(alphabet, repeat=k):
        dist = choose(xs)
        if not isinstance(dist, dict):
            raise TypeError("expected an action dictionary")
        if not all(
            type(key) is tuple and all(type(i) is int for i in key) and key in actions
            for key in dist
        ):
            raise ValueError("expected sorted distinct indices for each action")
        masses = {a: number(w) for a, w in dist.items()}
        if any(w < 0 for w in masses.values()) or sum(masses.values()) != 1:
            raise ValueError("bad action probabilities")
        bag = tuple(sorted(xs))
        p = Counter()
        both = F(0)
        for a in actions:
            key = bag, tuple(sorted(xs[i] for i in a))
            w = masses.get(a, F(0))
            if bags.setdefault(key, w) != w:
                raise ValueError("action law must respect permutations and ties")
            for i in a:
                p[i] += w
            if a[:2] == (0, 1):
                both += w
        one[xs] = tuple(p[i] / s for i in range(k))
        two[xs] = both - baseline
    return one, two


class Plan:
    """The two widths apply separately to rows containing one and two finals.

    choose(xs) returns {sorted tuple of s distinct zero-based indices: mass}.
    The fixed mass function is over sets, so one pilot is replaced at most once.
    """

    __slots__ = ("_one", "_s", "_two", "widths")

    def __setattr__(self, name, value):
        if hasattr(self, name):
            raise AttributeError("immutable plan")
        object.__setattr__(self, name, value)

    def __delattr__(self, name):
        raise AttributeError("immutable plan")

    def __init__(self, alphabet, k, s, choose):
        if type(k) is not int or type(s) is not int or not 2 <= s < k:
            raise ValueError("need 2 <= s < k")
        alphabet = tuple(sorted(map(number, alphabet)))
        if not alphabet or len(alphabet) != len(set(alphabet)):
            raise ValueError("expected distinct pilot values")
        one, two = _inclusions(alphabet, k, s, choose)
        # Choosing one uniformly among the s selected pilots is a legal single rule.
        self._one = Policy(alphabet, k, one.__getitem__)
        if not self._one.width:
            raise ValueError("uniform marginal selection is outside this theorem")
        self._s = s
        terms = {}
        degree = -1
        for pair in combinations_with_replacement(alphabet, 2):
            for j in range(k - 1):
                for peers in combinations_with_replacement(alphabet[1:], j):
                    key = pair + (alphabet[0],) * (k - 2 - j) + peers
                    q = two[key] - sum(
                        terms[pair, u] for i in range(j) for u in combinations(peers, i)
                    )
                    terms[pair, peers] = q
                    if q:
                        degree = max(degree, j)
        if degree < 0:
            raise ArithmeticError("missing joint inclusion contrast")
        self._two = MappingProxyType(terms)
        self.widths = self._one.width, 2 + degree

    def covers(self, designs):
        a = b = False
        for r, n in designs:
            if (
                type(r) is not int
                or type(n) is not int
                or not 1 <= n <= r <= self._one.k
            ):
                raise ValueError("invalid (records, finals)")
            a |= r >= self.widths[0]
            b |= r >= self.widths[1] and n >= 2
        return a and b

    def single(self, x, y, peers, target):
        """Average this with t1-1 linked pilots and a fresh independent target."""
        return self._s * self._one.value(x, y, peers, target)

    def pair(self, first, second, peers):
        """Separately average this with t2-2 linked pilots. Then add the two means."""
        x, y = map(number, first)
        u, v = map(number, second)
        peers = tuple(sorted(map(number, peers)))
        alphabet = self._one.alphabet
        k = self._one.k
        if len(peers) != self.widths[1] - 2 or not {x, u, *peers} <= set(alphabet):
            raise ValueError("incompatible linked pilots")
        key = tuple(sorted((x, u)))
        rest = tuple(t for t in peers if t != alphabet[0])
        q = F(0)
        for j in range(len(rest) + 1):
            scale = F(comb(k - 2, j), comb(len(peers), j))
            q += scale * sum(self._two[key, a] for a in combinations(rest, j))
        return q * (y - x) * (v - u) * F(k - 1, k)
