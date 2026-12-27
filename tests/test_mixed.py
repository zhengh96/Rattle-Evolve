"""Independent action-level enumeration on synthetic mixtures and complete rows."""

import unittest
from collections import Counter
from fractions import Fraction as F
from itertools import combinations, permutations, product
from math import comb, prod

from rattle_evolve.mixed import Plan


def extremes(xs):
    w = Counter()
    for trio in permutations(range(len(xs)), 3):
        i, _, j = sorted(trio, key=xs.__getitem__)
        w[tuple(sorted((i, j)))] += 1
    return {a: F(n, w.total()) for a, n in w.items()}


def direct(row, choose, s, target):
    xs = tuple(x for x, y in row)
    weights = choose(xs)
    total = F(0)
    for ids in combinations(range(len(row)), s):
        result = F(sum(pair[i in ids] for i, pair in enumerate(row)), len(row))
        total += (weights.get(ids, 0) - F(1, comb(len(row), s))) * (
            result - target
        ) ** 2
    return total


def score(row, plan, target):
    a, b = plan.widths
    indices = range(len(row))
    single = pair = F(0)
    for i in indices:
        for more in combinations([j for j in indices if j != i], a - 1):
            single += plan.single(*row[i], [row[j][0] for j in more], target)
    for i, j in combinations(indices, 2):
        for more in combinations([h for h in indices if h not in (i, j)], b - 2):
            pair += plan.pair(row[i], row[j], [row[h][0] for h in more])
    n = len(row)
    return single / (n * comb(n - 1, a - 1)) + pair / (comb(n, 2) * comb(n - 2, b - 2))


def coin_world(shared_at):
    for p, weight in ((F(1, 4), F(9, 10)), (F(3, 4), F(1, 10))):
        if p == shared_at:
            for terminal in (0, 2):
                yield weight / 2, {(0, 0): 1 - p, (1, terminal): p}
        else:
            yield weight, {(0, 0): 1 - p, (1, 0): p / 2, (1, 2): p / 2}


def law(model, r, b):
    table = Counter()
    for w, atoms in model:
        for row in product(atoms, repeat=r):
            key = row[:b] + tuple(x for x, _ in row[b:])
            table[key] += w * prod(atoms[pair] for pair in row)
    return table


def balanced(xs):
    mark = tuple(i for i, x in enumerate(xs) if x)
    if len(mark) == 2:
        other = tuple(i for i, x in enumerate(xs) if not x)
        return {mark: F(1, 2), other: F(1, 2)}
    return dict.fromkeys(combinations(range(4), 2), F(1, 6))


def coupled(xs):
    # Half balanced, half tournament winner plus one random companion.
    actions = tuple(combinations(range(4), 2))
    wins = Counter()
    for i, j in actions:
        wins[i] += F(1 + (xs[i] > xs[j]) - (xs[i] < xs[j]), 12)
        wins[j] += F(1 + (xs[j] > xs[i]) - (xs[j] < xs[i]), 12)
    dist = balanced(xs)
    return {a: (dist.get(a, 0) + sum(wins[i] for i in a) / 3) / 2 for a in actions}


class SplitTests(unittest.TestCase):
    def test_opposite_decisions(self):
        plan = Plan([0, 1], 5, 2, extremes)
        self.assertEqual(plan.widths, (4, 3))
        self.assertTrue(plan.covers([(4, 1), (3, 2)]))
        self.assertTrue(plan.covers([(4, 2)]))
        self.assertFalse(plan.covers([(5, 1), (2, 2)]))
        self.assertFalse(plan.covers([(3, 3)]))
        a, b = [list(coin_world(x)) for x in (F(1, 4), F(3, 4))]
        for r, n in [(5, 1), (2, 2)]:
            self.assertEqual(law(a, r, n), law(b, r, n))
        for world, expected in ((a, F(-3, 8000)), (b, F(3, 1600))):
            one, two = law(world, 4, 1), law(world, 3, 2)
            mu = sum(row[0][1] * p for row, p in one.items())
            value = sum(p * plan.single(*row[0], row[1:], mu) for row, p in one.items())
            value += sum(p * plan.pair(*row[:2], row[2:]) for row, p in two.items())
            self.assertEqual(value, expected)
            self.assertEqual(
                value,
                sum(
                    p * direct(row, extremes, 2, mu)
                    for row, p in law(world, 5, 5).items()
                ),
            )

    def test_joint_wider(self):
        plan = Plan([0, 1], 4, 2, coupled)
        self.assertEqual(plan.widths, (3, 4))
        self.assertFalse(plan.covers([(4, 1), (3, 3)]))
        for xs in product((0, 1), repeat=4):
            row = tuple((x, i - 2 * x) for i, x in enumerate(xs))
            self.assertEqual(
                direct(row, coupled, 2, F(-3, 5)), score(row, plan, F(-3, 5))
            )

    def test_three_finals(self):
        def choose(xs):
            low = min(xs)
            return {
                tuple(j for j in range(4) if i != j): F(1, xs.count(low))
                for i, x in enumerate(xs)
                if x == low
            }

        plan = Plan([-1, 0, F(1, 3)], 4, 3, choose)
        for xs in product((-1, 0, F(1, 3)), repeat=4):
            row = tuple((x, i + 1) for i, x in enumerate(xs))
            self.assertEqual(direct(row, choose, 3, 2), score(row, plan, 2))

    def test_boundaries(self):
        for choose in (
            lambda xs: {(0, 1): 1},
            lambda xs: {(0, 1): 0},
            lambda xs: {(1, 0): 1},
            lambda xs: {(0, 1): 1.0},
        ):
            with self.assertRaises((ValueError, TypeError)):
                Plan([0, 1], 4, 2, choose)
        with self.assertRaisesRegex(ValueError, "marginal"):
            Plan([0, 1], 4, 2, balanced)
        plan = Plan([0, 1], 5, 2, extremes)
        with self.assertRaises(AttributeError):
            plan.widths = (3, 3)
        with self.assertRaises(AttributeError):
            del plan.widths
        self.assertFalse(plan.covers([]))
        with self.assertRaises(ValueError):
            plan.pair((0, 1), (0, 1), ())
        with self.assertRaises(ValueError):
            plan.covers([(5, 2), (6, 1)])
