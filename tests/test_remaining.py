"""Independent rational replay on synthetic traces."""
from fractions import Fraction as Q
from itertools import accumulate
from operator import mul
import unittest

from rattle_evolve.remaining import first_rejection


def oracle(y, methods, b, share, alpha, stake):
    by_time = [True] * len(y)
    for i in range(b):
        terms = [0] * len(y)
        for forecasts in methods:
            gains = []
            for v, g in zip(y, forecasts, strict=True):
                gap = max(0, Q(i, b) - v, v - Q(i + 1, b))
                gains.append(1 + stake * ((1 - share) * gap**2 - (v - g)**2))
            for j, capital in enumerate(accumulate(gains, mul)):
                terms[j] += capital
        by_time = [ok and alpha * z >= len(methods)
                   for ok, z in zip(by_time, terms, strict=True)]
    return next((j for j, ok in enumerate(by_time, 1) if ok), None)


class Remaining(unittest.TestCase):
    def test_cells_predictors_and_decline(self):
        y = [0, 1] * 38
        early = y[:42] + y[42:][::-1]
        moderate = [Q(1, 7), Q(7, 8)] * 38
        for group in [[early], [moderate, early], [moderate, moderate, early]]:
            for cells in (1, 3, 24):
                share, alpha, stake = Q(1, 4), Q(1, 10), Q(7, 8)
                expected = oracle(y, group, cells, share, alpha, stake)
                self.assertEqual(first_rejection(y, group, fraction=share, alpha=alpha,
                                                 stake=stake, cells=cells), expected)

    def test_equal_boundary_constant_and_inverted(self):
        # The closest half-cell to each endpoint has one zero distance and one 1/2.
        self.assertEqual(first_rejection([0, 1], [[0, 1]], fraction=0,
                                         alpha=Q(4, 5), cells=2), 2)
        self.assertIsNone(first_rejection([0, 1], [[0, 1]], fraction=0,
                                          alpha=Q(4, 5) - Q(1, 10**40), cells=2))
        for y in [[0, 1] * 40, [Q(1, 3)] * 80]:
            self.assertIsNone(first_rejection(y, [y[::-1]], fraction=Q(1, 2)))
        self.assertIsNone(first_rejection([], [[]], fraction=1))

    def test_fixed_stake_and_hidden_bad_suffix(self):
        y = [0, 1] * 40
        p = [Q(1, 4), Q(3, 4)] * 40
        self.assertIsNotNone(first_rejection(y, [p], fraction=0, stake=Q(16, 9)))
        for g in [p + [0], p[:-1], p[:-1]+[False], p[:-1]+[2],
                  p[:-1]+[1.0], p[:-1]+[1], set(p), dict.fromkeys(p)]:
            with self.assertRaises(ValueError):
                first_rejection(y, [g], fraction=0, stake=Q(16, 9))
        for bad in [dict(alpha=0), dict(alpha=1), dict(cells=False), dict(cells=0),
                    dict(stake=Q(-2)), dict(stake=5), dict(fraction=Q(-1)),
                    dict(fraction=2), dict(fraction=0.2)]:
            with self.assertRaises(ValueError):
                first_rejection(y, [p], **({'fraction': 0} | bad))
        for obs, predictors in [([True], [[1]]), ([2], [[1]]), ([0], []),
                                ({0: 1}, [[1]]), ([0], {1: [1]})]:
            with self.assertRaises(ValueError):
                first_rejection(obs, predictors, fraction=0)
