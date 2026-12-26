"""Verify the contribution from a recipient using independent role enumeration."""
from fractions import Fraction as Q
from itertools import permutations, product
from unittest import TestCase

from rattle_evolve.repeat import evaluate


class RepeatPrices(TestCase):
    def test_same_average_price_different_bills(self):
        costs = [(10, 1, 1), (4, 4, 4)]
        for rule, expected in [((2, 0, 0), 3), ((0, 2, 0), Q(9, 2))]:
            out = evaluate([(-1, 0, 1), (7, 7, 7)], [rule, (1, 1, 1)], 1)
            self.assertEqual(out.expected_cost(costs), expected)

    def test_direct_allocation(self):
        values = [(-1, 0, 1), (4, 4, 4), (2, 5, 9)]
        priorities = [(2, 1, 4), (3, 3, 3), (4, 3, 1)]
        costs = [(.1, 1, 5), (8, 1, 2), (2, Q(9, 7), 9)]
        bills = [Q(0)] * 4
        for role in product(permutations(range(3)), repeat=3):
            rank = sorted(range(3), key=lambda i: -priorities[i][role[i][0]])
            for k in range(4):
                bills[k] += sum(Q(costs[i][role[i][1]]) for i in rank[:k])
        for k, total in enumerate(bills):
            out = evaluate(values, priorities, k)
            self.assertEqual(out.expected_cost(costs), total / 216)

    def test_invalid_prices(self):
        out = evaluate([(1, 1, 1)], [(0, 1, 0)], 0)
        for costs in [None, [], [(1, 2)], [(1, 2, 3)] * 2, [(1, True, 2)],
                      [(1, 0, 2)], [(2, -3, 5)], [(1, 1, float("inf"))]]:
            with self.assertRaises(ValueError):
                out.expected_cost(costs)
