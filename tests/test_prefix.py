"""Count joint laws without using the coupling that supplies the bound."""
from collections import Counter
from fractions import Fraction as Q
from itertools import permutations, product
import unittest

from rattle_evolve.prefix import bound


class Prefix(unittest.TestCase):
    def test_one_extra_look(self):
        self.assertEqual(bound(10, 1, [1, Q(1, 2), 0]), (Q(11, 36), 2))
        self.assertEqual(bound(10, 1, [1, Q(1, 2)]), (Q(7, 10), 1))
        self.assertEqual(bound(10, 1, [1, 0, 0]), (Q(1, 5), 1))
        self.assertEqual(bound(10, 2, [1, 0]), (Q(2, 5), 1))
        self.assertEqual(bound(10, 10, [1, 0]), (1, 0))
        self.assertEqual(bound(10, 1, [0]), (0, 0))

    def test_exact_joint_law(self):
        # One fair bit per candidate. Keep looking until the first 1 or the
        # second bit. Rank by decreasing bit, breaking ties uniformly.
        n = 6
        for keep in (1, 2):
            joint, left, right = Counter(), Counter(), Counter()
            for bits in product(range(2), repeat=n):
                context = bits[:1] if bits[0] else bits[:2]
                for order in permutations(range(n)):
                    winners = sorted(order, key=bits.__getitem__, reverse=True)[:keep]
                    output = tuple((j, bits[j]) for j in winners)
                    joint[context, output] += 1
                    left[context] += 1
                    right[output] += 1
            total = sum(left.values())
            tv = Q(sum(abs(total*joint[x, y] - left[x]*right[y])
                       for x in left for y in right), 2*total**2)
            self.assertGreater(tv, 0)
            self.assertLessEqual(tv, bound(n, keep, [1, Q(1, 2), 0]).upper)

    def test_reject(self):
        for case in [(True, 1, [1]), (4, True, [1]), (0, 1, [1]), (4, 0, [1]),
                     (4, 5, [1]), (4, 1, []), (1, 1, [1, 1, 0]),
                     (3, 1, [1, 0, 1]), (4, 1, [True]), (4, 1, [0.5]),
                     (3, 1, [2]), (3, 1, [1, -1])]:
            with self.subTest(case=case), self.assertRaises(ValueError):
                bound(*case)
