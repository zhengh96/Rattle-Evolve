"""Small exact games over all feasible inspection count pairs."""
from fractions import Fraction as F
from itertools import product
from math import comb
import unittest

from rattle_evolve.clean import plan


def miss(size, draws, gap):
    if size < gap:
        return F(0)
    return F(comb(size - gap, draws), comb(size, draws))


class CleanTests(unittest.TestCase):
    def test_mixing_is_needed(self):
        out = plan(6, 6, 2, risk=F(1, 3))
        self.assertEqual(out.budget, 5)
        self.assertEqual(out.expected, F(14, 3))
        self.assertEqual(set(out.mixture), {(2, 2, F(1, 3)), (2, 3, F(1, 3)), (3, 2, F(1, 3))})
        self.assertEqual(plan(6, 6, 2, risk=F(1, 5)).mixture, ((3, 3, F(1)),))

    def test_extremes(self):
        self.assertEqual(plan(2, 0, 1, risk=F(1, 10)).budget, 2)
        self.assertEqual(plan(4, 3, 5).budget, 0)
        self.assertEqual(plan(0, 9, 3, risk=0).mixture, ((0, 7, F(1)),))
        self.assertEqual(plan(11, 1, 1, risk=0).budget, 12)
        self.assertEqual(plan(1, 1, 1, risk=F(1, 2)).budget, 1)
        self.assertEqual(plan(1, 2, 2, risk=F(1, 10**50)).expected, 1 - F(1, 10**50))

    def test_all_count_pairs(self):
        for left, right in product(range(6), repeat=2):
            for gap in range(1, left + right + 1):
                for limit in (F(0), F(1, 20), F(1, 4), F(2, 3)):
                    out = plan(left, right, gap, risk=limit)
                    self.assertEqual(sum(w for _, _, w in out.mixture), 1)
                    for i, j, w in out.mixture:
                        self.assertTrue(0 <= i <= left and 0 <= j <= right and w > 0)
                    for index, n in enumerate([left, right]):
                        self.assertLessEqual(sum(t[2] * miss(n, t[index], gap) for t in out.mixture), limit)
                    # Any cheaper strategy induces a mixture over these points
                    # against a uniformly hidden set in each class. Test the
                    # convex hull vertices and the cuts by first risk = limit.
                    pts = [(miss(left, i, gap), miss(right, j, gap))
                           for i in range(left + 1) for j in range(right + 1)
                           if i + j < out.budget]
                    for x, y in pts:
                        self.assertGreater(max(x, y), limit)
                        for u, v in pts:
                            if x < limit < u:
                                self.assertGreater((u - limit)*y + (limit - x)*v, limit*(u - x))

    def test_invalid(self):
        for args in [(False, 2, 1), (1, 2.0, 2), (2, 1, True), (2, -1, 1), (2, 1, 4),
                     (1, 1, 0), (0, 0, 0)]:
            with self.assertRaises((TypeError, ValueError)):
                plan(*args)
        for alpha in (True, 1, -1, F(-1, 2), .1, float("nan")):
            with self.assertRaises((TypeError, ValueError)):
                plan(4, 7, 2, risk=alpha)
