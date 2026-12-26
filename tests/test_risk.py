from fractions import Fraction as F
from itertools import product
from math import prod
from unittest import TestCase

from rattle_evolve.risk import enclose


def direct(a, b, n):
    p = [F(v, sum(a)) for v in a]
    q = [F(v, sum(b)) for v in b]
    return sum(prod(q[i] for i in ids) * abs(1 - sum(p[i]/q[i] for i in ids)/n)
               for ids in product(range(len(p)), repeat=n))


class Risk(TestCase):
    def test_exact_enumeration(self):
        for n in range(1, 6):
            for a, b in [([1, 0, 4], [3, 7, 2]), ([2, 3], [1, 99]), ([1, 2], [2, 4]),
                         ([1, 3, 9], [1, 1, 1]), ([3, 7, 5], [9, 9, 9])]:
                exact = direct(a, b, n)
                parent = (0, 2)
                for m in [1, 2, 4, 8, 16, 32]:
                    lo, hi = enclose(a, b, n, m)
                    self.assertTrue(parent[0] <= lo <= exact <= hi <= parent[1])
                    self.assertLessEqual(hi-lo, F(2, m))
                    parent = lo, hi

    def test_reversal(self):
        a = [4, 96]
        b = [1, 99]
        c = [9, 91]
        self.assertLess(F(25, 9*91), F(9, 99))
        self.assertLess(enclose(a, b, 4, 256)[1], enclose(a, c, 4, 256)[0])
        self.assertEqual(direct(a, b, 4), F("0.05821794"))
        self.assertEqual(direct(a, c, 4), F("0.0753571"))

    def test_exact_lattice_including_threshold(self):
        self.assertEqual(enclose([1, 0], [1, 1], 2, 1), (F(1, 2), F(1, 2)))
        self.assertEqual(enclose([1], [1], 1, 1), (0, 0))

    def test_invalid(self):
        for a, b in [([], []), ([1], [0]), ([0], [1]), ([1], [1, 2]),
                     ([1., 1], [1, 2]), ([1], [True]), ([-1, 2], [1, 1])]:
            with self.assertRaises(ValueError):
                enclose(a, b, 4)
        for n, m in [(0, 1), (True, 3), (2, 1.5), (1, 0), (10000, 1), (4, 10**7)]:
            with self.assertRaises(ValueError):
                enclose([1], [1], n, m)
