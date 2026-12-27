import unittest
from fractions import Fraction as F
from itertools import product

from rattle_evolve.grouped import Policy


def extreme(v):
    gaps = tuple(abs(len(v) * x - sum(v)) for x in v)
    d = max(gaps)
    return tuple(F(int(z == d), gaps.count(d)) for z in gaps)


def pairwise(v):
    k = len(v)
    return tuple(F(1, k) + sum((x > y) - (x < y) for y in v) * F(1, k * k) for x in v)


class PolicyTest(unittest.TestCase):
    def test_snapshot(self):
        rule = Policy((0, 1), 3, extreme)
        with self.assertRaises(AttributeError):
            rule.width = 1
        with self.assertRaises(AttributeError):
            del rule.alphabet
        with self.assertRaises(ValueError):
            rule.probabilities([0, 0, 2])

    def test_width(self):
        for k in (2, 3, 4, 5, 6):
            a = Policy((0, 1, 3), k, pairwise)
            self.assertEqual((a.degree, a.width), (1, min(k, 3)))
            self.assertEqual(len(a.witness()[0]), a.width + 1)
        self.assertEqual(Policy((0, 1), 3, extreme).width, 3)
        b = Policy((0, 1), 2, extreme)
        self.assertEqual((b.degree, b.width), (-1, 0))
        self.assertIsNone(b.witness())

    def test_one_outcome_and_pilots(self):
        # Compare the width-limited observable with the full decision by exact integration.
        for choose, k in ((pairwise, 2), (pairwise, 5), (extreme, 3)):
            rule = Policy((0, 1), k, choose)
            law = ((0, 1), (0, 2), (1, 1))
            mu = F(4, 3)
            left = right = 0
            for run in product(law, repeat=k):
                xs, ys = zip(*run)
                s = sum(xs)
                left += sum(
                    (p - F(1, k)) * (F(s + y - x, k) - mu) ** 2
                    for p, x, y in zip(choose(xs), xs, ys)
                )
                right += rule.value(xs[0], ys[0], xs[1 : rule.width], mu)
            self.assertEqual(left, right)

    def test_reject(self):
        for policy in (
            lambda v: (1, 0, 0),
            lambda v: (0, 0, 1.0),
            lambda v: (-1, 1, 1),
            lambda v: (1,),
            lambda v: (0, 0, 0),
        ):
            with self.assertRaises((ValueError, TypeError)):
                Policy((0, 1), 3, policy)
        with self.assertRaises(ValueError):
            Policy((0, 0), 3, pairwise)
        r = Policy((0, 1), 4, pairwise)
        for data in [(0, 1, (1,), 0), (2, 1, (1, 0), 0), (0, 1, (1, 3), 0)]:
            with self.assertRaises(ValueError):
                r.value(*data)
