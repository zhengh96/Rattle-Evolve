"""Small independent oracles for the stationary return bound."""
from dataclasses import replace
from functools import cache
from itertools import product
import unittest

from rattle_evolve.return_bound import solve, verify


def words(width):
    return ["".join(bits) for bits in product("01", repeat=width)]


def matching_oracle(counts):
    """Exhaust all bijections of individual marks without using a greedy match."""
    copies = ["0" + w for w, n in counts.items() for _ in range(n)]

    def price(x, y):
        for gap in range(1, len(x) + 1):
            if y.startswith(x[gap:]):
                return x[:gap].count("1")

    @cache
    def best(remaining):
        if not remaining:
            return 0
        x = copies[len(copies) - len(remaining)]
        return min(price(x, y) + best(remaining[:i] + remaining[i+1:])
                   for i, y in enumerate(remaining))

    return best(tuple(copies))


def has_negative_cycle(width, scores):
    """Check every periodic input via the full binary shift graph."""
    distance = dict.fromkeys(words(width), 0)
    for _ in range(len(distance)):
        updated = distance.copy()
        for x, value in distance.items():
            for bit in "01":
                y = x[1:] + bit
                weight = 1 if x[0] == "1" else -scores.get(y, 0)
                updated[y] = min(updated[y], value + weight)
        if updated == distance:
            return False
        distance = updated
    return True


class ReturnBound(unittest.TestCase):
    def test_small_histograms(self):
        for width, limit in [(2, 3), (3, 2)]:
            labels = words(width)
            for freq in product(range(limit), repeat=len(labels)):
                counts = {w: n for w, n in zip(labels, freq) if n}
                if counts:
                    c = solve(counts)
                    self.assertIsNone(verify(counts, c))
                    self.assertEqual(c.total, matching_oracle(counts), counts)
                    self.assertEqual(c.total, sum(n * c.scores[w] for w, n in counts.items()))
                    self.assertFalse(has_negative_cycle(width, c.scores), counts)

    def test_proper_self_overlap(self):
        for w, price in [("000", 0), ("111", 3), ("10101", 1), ("11011011", 2)]:
            self.assertEqual(solve({w: 1}).scores, {w: price})

    def test_long_sparse_high_multiplicity(self):
        x, y = "01" * 8192, "10" * 8192
        n = 10**100
        counts = {x: n, y: n}
        c = solve(counts)
        verify(counts, c)
        self.assertEqual(c.total, 8192 * n)
        self.assertLessEqual(len(c.plan), 3)

    def test_bad_histograms(self):
        good = solve({"0": 1})
        for data in [None, [], {}, {"": 1}, {1: 1}, {"00": 1, "0": 1},
                     {"0x": 2}, {"0": True}, {"0": 1.0}, {"0": -1}, {"0": 0}]:
            with self.assertRaises(ValueError):
                solve(data)
            with self.assertRaises(ValueError):
                verify(data, good)

    def test_bad_certificates(self):
        counts = {"1": 1}
        c = solve(counts)
        for bad in [
            None, object.__new__(type(c)), replace(c, total=True), replace(c, total=2),
            replace(c, plan=list(c.plan)), replace(c, plan=(("1",),)),
            replace(c, plan=(("1", "1", True),)), replace(c, plan=(("0", "1", 1),)),
            replace(c, plan=c.plan + (("1", "1", 0),)), replace(c, plan=()),
            replace(c, left={"1": False}), replace(c, right={}), replace(c, left=None),
            replace(c, scores={"1": 1, "0": 1}), replace(c, scores={"1": 1.0}),
            replace(c, scores={"1": 0}), replace(c, left={"1": -100}),
        ]:
            with self.assertRaises(ValueError):
                verify(counts, bad)

    def test_unused_dual_constraint(self):
        counts = {"01": 1, "10": 1}
        diagonal_plan = (("01", "01", 1), ("10", "10", 1))
        diagonal = replace(solve(counts), total=2, scores=counts, left=counts,
                           right={"01": 0, "10": 0}, plan=diagonal_plan)
        self.assertTrue(has_negative_cycle(2, diagonal.scores))
        with self.assertRaises(ValueError):
            verify(counts, diagonal)
        with self.assertRaises(ValueError):
            verify(counts, replace(solve(counts), plan=diagonal_plan))
