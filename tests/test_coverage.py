"""Exact extrema, constructive certificates and rejection of invalid evidence."""

from dataclasses import replace
from fractions import Fraction as Q
from itertools import combinations, product
from random import Random
import unittest

from rattle_evolve.coverage import bounds, verify


def exhaustive_upper(rows, labels):
    # A path covering S needs at least |S|-|R| hits outside any R.
    best = Q(1)
    for n in range(1, len(labels) + 1):
        for subset in combinations(labels, n):
            for k in range(n):
                for skip in combinations(range(len(rows)), k):
                    mass = sum((row[i] for j, row in enumerate(rows)
                                if j not in skip for i in subset), Q())
                    best = min(best, mass / (n - k))
    return best


class Coverage(unittest.TestCase):
    def test_competing_labels(self):
        # Two labels have the same individual totals across these two designs.
        a = [[Q(x, 10) for x in r] for r in [(4, 4, 2), (1, 1, 8), (1, 1, 8)]]
        b = [[Q(x, 10) for x in r] for r in [(4, 1, 5), (1, 4, 5), (1, 1, 8)]]
        self.assertEqual(list(map(sum, zip(*a))), list(map(sum, zip(*b))))
        result = bounds(a)
        self.assertEqual((result.lower, result.upper), (0, Q(2, 5)))
        self.assertEqual((result.labels, result.rows), ((0, 1), (0,)))
        self.assertEqual(bounds(b).upper, Q(3, 5))
        self.assertTrue(verify(a, result))
        self.assertFalse(verify(b, result))
        for bad in (replace(result, upper=Q(1)), replace(result, lower=Q(1, 4)),
                    replace(result, labels=(0, 0)), replace(result, rows=()),
                    replace(result, rows=(True,)), replace(result, flow=())):
            self.assertFalse(verify(a, bad))

    def test_extremes_and_optional_labels(self):
        for rows, targets, lo, hi in [
            ([[1]], None, 1, 1),
            ([[1, 0]], None, 0, 0),
            ([[1, 0], [1, 0]], (1,), 0, 0),
            ([[Q(1, 2)] * 2] * 2, None, 0, 1),
            ([[Q(9, 10), Q(1, 10)], [Q(1, 5), Q(4, 5)]], None, Q(7, 10), Q(9, 10)),
            ([[Q(1, 3)] * 3] * 2, (2, 0), 0, Q(2, 3)),
            ([[Q(1, 3)] * 3] * 2, (1,), Q(1, 3), Q(2, 3)),
        ]:
            item = bounds(rows, targets)
            self.assertEqual((item.lower, item.upper), (lo, hi))
            self.assertTrue(verify(rows, item, targets))

    def test_independent_cuts(self):
        rng = Random(960)
        for t, n in product(range(1, 6), range(2, 6)):
            for _ in range(7):
                data = [[rng.randrange(5) for _ in range(n)] for _ in range(t)]
                for row in data:
                    row[0] += 1
                rows = [[Q(x, sum(r)) for x in r] for r in data]
                labels = rng.sample(range(n), rng.randint(1, n))
                item = bounds(rows, labels)
                self.assertEqual(item.upper, exhaustive_upper(rows, labels))
                self.assertTrue(verify(rows, item, labels))

    def test_scale_and_invalid_input(self):
        rows = [[Q(1, 24)] * 24] * 24
        item = bounds(rows)
        self.assertEqual((item.lower, item.upper), (0, 1))
        self.assertTrue(verify(rows, item))
        for invalid in ([], [[]], [[True]], [[1.0]], [[2, -1]], [[0]], [[1], [0, 1]],
                        [[Q(1, 2), 0]], [[0, 1], [0, 2]], [b"\x01"], "1"):
            with self.assertRaises(ValueError):
                bounds(invalid)
        for bad in ([], [0, 0], [-1], [True], [2]):
            with self.assertRaises(ValueError):
                bounds([[0, 1]], bad)
