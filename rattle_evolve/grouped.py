"""Exact grouped-data requirements for a deterministic, finite-alphabet selection rule."""

from fractions import Fraction as F
from itertools import combinations, combinations_with_replacement, islice, product
from math import comb, prod
from types import MappingProxyType

from ._exact import _fraction
from ._grouped_check import verify

__all__ = ["Policy", "verify"]


def number(x):
    if type(x) not in (int, F):
        raise TypeError("expected int or Fraction")
    return _fraction(x)


def _grid(alphabet, degree):
    """Interior points obtained by shrinking the degree lattice towards its centroid."""
    for multiset in combinations_with_replacement(alphabet, degree):
        yield {x: F(1 + multiset.count(x), degree + len(alphabet)) for x in alphabet}


class Policy:
    """Snapshot every ordered pilot tuple. Complexity is exponential in k.

    Each candidate has pilot X and terminal Y. A choice replaces its X by Y
    in the group mean. Compare squared error against a new independent terminal.
    """

    __slots__ = ("_prob", "_terms", "alphabet", "degree", "k", "width")

    def __setattr__(self, name, value):
        if hasattr(self, name):
            raise AttributeError("immutable snapshot")
        object.__setattr__(self, name, value)

    def __delattr__(self, name):
        raise AttributeError("immutable snapshot")

    def __init__(self, alphabet, k: int, choose):
        self.alphabet = tuple(sorted(map(number, alphabet)))
        if (
            type(k) is not int
            or k < 2
            or not self.alphabet
            or len(set(self.alphabet)) != len(self.alphabet)
        ):
            raise ValueError("need k>=2 and distinct pilot values")
        self.k = k
        table = {}
        for xs in product(self.alphabet, repeat=k):
            p = tuple(map(number, islice(choose(xs), k + 1)))
            if len(p) != k or min(p) < 0 or sum(p) != 1:
                raise ValueError("expected k probabilities")
            for x, w in zip(xs, p, strict=True):
                key = tuple(sorted(xs)), x
                if table.setdefault(key, w) != w:
                    raise ValueError("policy is not permutation equivariant")
        self._prob = MappingProxyType(table)
        # Anchored interactions for q and q times the pilot sum.
        terms = {}
        for x in self.alphabet:
            for j in range(k):
                for peers in combinations_with_replacement(self.alphabet[1:], j):
                    base = (self.alphabet[0],) * (k - 1 - j)
                    word = (x,) + base + peers
                    q = self.probabilities(word)[0] - F(1, k)
                    h = q * sum(word)
                    for i in range(j):
                        for subset in combinations(peers, i):
                            a, b = terms[x, subset]
                            q -= a
                            h -= b
                    terms[x, peers] = (q, h)
        self._terms = MappingProxyType(terms)
        self.degree = max((len(v) for (_, v), (q, _) in terms.items() if q), default=-1)
        self.width = max(
            (1 + len(v) for (_, v), (q, h) in terms.items() if q or h), default=0
        )
        if self.width != (0 if self.degree < 0 else min(k, self.degree + 2)):
            raise ArithmeticError("inconsistent interaction orders")

    def probabilities(self, xs):
        xs = tuple(map(number, xs))
        if len(xs) != self.k or not set(xs) <= set(self.alphabet):
            raise ValueError("pilot tuple outside the compiled domain")
        key = tuple(sorted(xs))
        return tuple(self._prob[key, x] for x in xs)

    def value(self, x, y, peers, target):
        """One unbiased contribution. Roles must be sampled before observing data.

        x,y form a single complete record. The width-1 other pilots are from
        that same preparation. Target is from an independent preparation.
        """
        if not self.width:
            return F(0)
        x, y, target = map(number, (x, y, target))
        peers = tuple(sorted(map(number, peers)))
        if len(peers) != self.width - 1 or not {x, *peers} <= set(self.alphabet):
            raise ValueError("incompatible pilots")
        q = h = F(0)
        others = tuple(t for t in peers if t != self.alphabet[0])
        for j in range(len(others) + 1):
            scale = F(comb(self.k - 1, j), comb(len(peers), j))
            for subset in combinations(others, j):
                a, b = self._terms[x, subset]
                q += a * scale
                h += b * scale
        z = y - x
        return (q * z * (z - 2 * self.k * target) + 2 * h * z) / self.k

    def _direction(self):
        # Highest homogeneous part on a simplex. Anchored interactions vanish
        # whenever one of their arguments is the anchor.
        t = self.width
        idx = 0 if self.degree == self.k - 1 else 1
        x = next(x for (x, v), c in self._terms.items() if len(v) == t - 1 and c[idx])
        weights = [
            (v, self._terms[x, tuple(sorted(v))][idx])
            for v in product(self.alphabet[1:], repeat=t - 1)
        ]
        center = F(1, len(self.alphabet))
        for point in _grid(self.alphabet, t):
            delta = {a: p - center for a, p in point.items()}
            if delta[x] and sum(c * prod(delta[a] for a in v) for v, c in weights):
                return x, delta
        raise ArithmeticError("no direction on the simplex lattice")

    def witness(self):
        """Return two exact mixture laws indistinguishable below width, or None."""
        if self.width == 0:
            return None
        special, delta = self._direction()
        t = self.width
        shift = (1, -2, 1) if self.degree == self.k - 1 else (-1, 0, 1)

        def world(sign):
            batches = []
            for j in range(t + 1):
                b = sign * (-1) ** (t - j)
                mass = {}
                for x in self.alphabet:
                    u = F(1, len(self.alphabet)) + delta[x] * F(j, t)
                    for step, slope in zip((-1, 0, 1), shift):
                        pr = F(1, 3) + (F(b * slope, 12) if x == special else 0)
                        mass[x, x + step] = pr * u
                batches.append((F(comb(t, j), 2**t), mass))
            return tuple(batches)

        return world(1), world(-1)
