"""Compare retention certificates with the complete finite sampling law."""

from fractions import Fraction as F
from itertools import product
from math import prod
from random import Random
import unittest

from rattle_evolve.retention import plan


class RetentionTests(unittest.TestCase):
    def test_all_draws_and_binary_populations(self):
        rows = ((2, -1, 0), (-3, 0, 1), (1, 1, 1), (0, 1, -2), (1, 0, 0))
        design = plan(rows, 2, max_size=3)
        self.assertIn(design.ends, ((2, 5), (3, 5)))
        groups = (range(design.ends[0]), range(design.ends[0], len(rows)))
        p = design.probabilities
        self.assertIsInstance(p, tuple)
        self.assertEqual(len(p), len(rows))
        self.assertTrue(all(isinstance(q, F) and q > 0 for q in p))
        for group in groups:
            self.assertEqual(sum(p[i] for i in group), 1)

        draws = {draw: prod(p[i] for i in draw) for draw in product(*groups)}
        rng = Random(431)
        self.assertEqual({design.sample(rng) for _ in range(512)}, set(draws))
        columns = tuple(zip(*rows))

        def risk(labels):
            target = tuple(sum(v * h for v, h in zip(col, labels)) for col in columns)
            mean = [F(0)] * len(columns)
            mse = F(0)
            for draw, chance in draws.items():
                estimate = design.estimate({i: labels[i] for i in reversed(draw)})
                self.assertIsInstance(estimate, tuple)
                self.assertTrue(all(isinstance(x, F) for x in estimate))
                for j, (col, x) in enumerate(zip(columns, estimate, strict=True)):
                    expected = F(sum(col), 2) + sum(
                        col[i] * (labels[i] - F(1, 2)) / p[i] for i in draw
                    )
                    self.assertEqual(x, expected)
                    mean[j] += chance * x
                    mse += chance * (x - target[j]) ** 2
            self.assertEqual(tuple(mean), target)
            return mse / len(columns)

        risks = {h: risk(h) for h in product((0, 1), repeat=len(rows))}
        self.assertIsInstance(design.lower, F)
        self.assertIsInstance(design.worst, F)
        self.assertLessEqual(0, design.lower)
        self.assertLessEqual(design.lower, design.worst)
        self.assertEqual(design.worst, max(risks.values()))
        self.assertEqual(risks[design.witness], design.worst)
        self.assertLessEqual(risk((0, F(1, 3), F(1, 2), 1, F(2, 7))), design.worst)

    def test_optimal_scalar_cut(self):
        # For a pair (a,b) the worst variance is (|a|t + |b|/t)^2 / 4,
        # t = sqrt((1-p)/p). Its minimum is |ab|, here 2 versus 14.
        design = plan(((1,), (-2,), (7,)), 2)
        self.assertEqual(design.ends, (2, 3))
        self.assertEqual(design.probabilities, (F(1, 3), F(2, 3), F(1)))
        self.assertEqual(design.lower, 2)
        self.assertEqual(design.worst, 2)

    def test_census(self):
        design = plan(((1, -2), (-3, 4)), 2, max_size=1)
        self.assertEqual(design.sample(Random(7)), (0, 1))
        self.assertEqual(design.estimate({0: F(1, 2), 1: 1}), (F(-5, 2), F(3)))
        self.assertEqual((design.lower, design.worst), (0, 0))

    def test_invalid_plans(self):
        rows = ((1,), (2,), (3,))
        for bad in ((), ((),), ((1,), (0,)), ((1,), (2, 3)), ((True,),), ((1.0,),)):
            with self.subTest(rows=bad), self.assertRaises(ValueError):
                plan(bad, 1)
        for count, size in ((0, 3), (4, 3), (True, 3), (1, True), (2, 1), (1, 0), (1, 13)):
            with self.subTest(count=count, size=size), self.assertRaises(ValueError):
                plan(rows, count, max_size=size)

    def test_invalid_observations(self):
        design = plan(((1,), (-2,), (3,), (4,)), 2, max_size=2)
        for observed in ({0: 1}, {0: 0, 1: 1}, {0: 0, 1: 1, 2: 1},
                         {-1: 1, 0: 1}, {0: 0, 4: 1}, {False: 1, 2: 1}):
            with self.subTest(observed=observed), self.assertRaises(ValueError):
                design.estimate(observed)
        for bad in (True, 0.5, -1, F(4, 3)):
            with self.subTest(label=bad), self.assertRaises(ValueError):
                design.estimate({0: bad, 3: 0})
