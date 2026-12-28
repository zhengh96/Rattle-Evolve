from fractions import Fraction as F
from itertools import combinations, product
import unittest

from rattle_evolve.allocation import fit


def second_moment(table, draws):
    """Integrate the upper envelope by brute force on tiny tables."""
    cells = [(i, j) for i, row in enumerate(table) for j in range(len(row))]
    events = [set(enumerate(draw)) for draw in draws]
    # For each slope, keep only the largest intercept, including the empty set.
    lines = {}
    for size in range(len(cells) + 1):
        for subset in combinations(cells, size):
            hits = sum(not event.isdisjoint(subset) for event in events)
            p = F(hits, len(events))
            mass = sum(table[i][j] for i, j in subset)
            lines[p] = max(lines.get(p, 0), mass)

    # All changes of maximizer are pairwise crossings. Beyond the last
    # crossing the empty set wins. Twice the trapezoid area is exact.
    points = {F(0)}
    for (p, a), (q, b) in combinations(lines.items(), 2):
        x = (a - b) / (p - q)
        if x > 0:
            points.add(x)
    xs = sorted(points)
    ys = [max(mass - x * p for p, mass in lines.items()) for x in xs]
    return sum((b - a) * (u + v) for a, b, u, v in zip(xs, xs[1:], ys, ys[1:]))


class TestAllocation(unittest.TestCase):
    def check_table(self, table):
        plan = fit(iter(row) for row in table)
        self.assertIsInstance(plan.variance, F)
        draws = list(product(*(range(len(row)) for row in table)))
        totals = [[F(0)] * len(row) for row in table]
        squares = F(0)
        for draw in draws:
            weights = plan.weights(iter(draw))
            self.assertIsInstance(weights, tuple)
            self.assertEqual(len(weights), len(table))
            self.assertGreater(sum(weights), 0)
            for i, (j, w) in enumerate(zip(draw, weights)):
                self.assertIsInstance(w, F)
                self.assertGreaterEqual(w, 0)
                totals[i][j] += w
            observed = [row[j] for row, j in zip(table, draw)]
            value = plan.estimate(iter(draw), iter(observed))
            self.assertIsInstance(value, F)
            self.assertEqual(value, sum(w * y for w, y in zip(weights, observed)))
            squares += value**2

        # Every cell has expected coefficient one, even after changing responses.
        for row in totals:
            self.assertEqual(row, [len(draws)] * len(row))
        optimum = second_moment(table, draws)
        self.assertEqual(squares / len(draws), optimum)
        self.assertEqual(plan.variance, optimum - sum(map(sum, table))**2)

    def test_exact_optimum(self):
        for table in [
            ((1,),),
            ((1, 7, 3, 7),),
            ((2, 2), (2, 2), (2, 2)),
            ((F(2, 7), 13), (5, 31, F(1, 3)), (3, 3)),
            ((1, 1, 2**80, 1), (1, 2**79), (1,)),
        ]:
            with self.subTest(table=table):
                self.check_table(table)

    def test_zero_variance_boundary(self):
        epsilon = F(1, 2**80)
        for delta in (-epsilon, 0, epsilon):
            with self.subTest(delta=delta):
                self.check_table(((1, 3 + delta), (2,)))

    def test_adverse_transfer(self):
        plan = fit(((1, 3), (2,)))
        self.assertEqual(plan.variance, 0)
        # On all ones, ordinary row expansion gives 3 on both draws.
        # The frozen plan still averages 3 but its variance rises to 1.
        self.assertEqual([plan.estimate((j, 0), (1, 1)) for j in (0, 1)], [4, 2])

    def test_large_support(self):
        history = [(2, 2, 2, 2)] * 24
        plan = fit(history)
        self.assertLessEqual(plan.list_count, 2 * 96 - 1)
        self.assertEqual(plan.variance, 0)
        self.assertEqual(plan.estimate([0, 1, 2, 3] * 6, [2] * 24), 192)

    def test_binding_first_cell_forces_a_loss(self):
        a = [[6, 1, 1, 1], [3] * 4]
        b = [a[0], [100, 1, 1, 1]]
        plan = fit(a)
        risk = F(0)
        for i, j in product(range(4), repeat=2):
            self.assertEqual(plan.estimate([i, j], [a[0][i], 3]), 24 if i == 0 else 20)
            if i == 0:
                self.assertEqual(plan.weights([i, j])[1], 0)
            x = plan.estimate([i, j], [b[0][i], b[1][j]])
            risk += (x - 112)**2 / 16
        self.assertGreaterEqual(risk, F(1597696, 39))
        self.assertGreater(risk, 29478)

    def test_invalid_inputs(self):
        for table in ((), ((1,), ()), ((1,) * 5,)):
            with self.assertRaises(ValueError):
                fit(table)
        plan = fit(((1, 2), (1,)))
        for value, error in [(True, TypeError), (1.0, TypeError), (0, ValueError),
                             (F(-1, 3), ValueError)]:
            with self.assertRaises(error):
                fit(((1, value),))
            with self.assertRaises(error):
                plan.estimate((1, 0), (1, value))
        for wrong_size in ((1,), (1, 0, 1)):
            with self.assertRaises(ValueError):
                plan.weights(wrong_size)
        for wrong_size in ((1,), (1, 1, 1)):
            with self.assertRaises(ValueError):
                plan.estimate((1, 0), wrong_size)
        for index in (True, 1.0):
            with self.assertRaises(TypeError):
                plan.weights((index, 0))
        for draw in ((-1, 0), (2, 0), (0, 1)):
            with self.assertRaises((ValueError, IndexError)):
                plan.weights(draw)
