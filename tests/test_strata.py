"""Independent enumeration over all binary tables for small margins."""
from fractions import Fraction as F
from itertools import product
from math import sqrt
import unittest

from rattle_evolve.strata import bounds


def coefficient(rows, hits):
    value = 0.
    for (a, b), (x, y) in zip(rows, hits, strict=True):
        # First-order signed contributions from event and complement.
        u, v = x-y, (a-x)-(b-y)
        value += sqrt((abs(u)+abs(v))**2-(u+v)**2)
    return (value / sum(a for a, b in rows))**2


def vectors(n):
    return [(a, b, n-a-b) for a in range(n+1) for b in range(n+1-a)]


class TestMargins(unittest.TestCase):
    def test_all_small_pairings(self):
        for n in range(1, 5):
            for a, b in product(vectors(n), repeat=2):
                rows = list(zip(a, b))
                best = {}
                choices = [product(range(x+1), range(y+1)) for x, y in rows]
                for hits in product(*choices):
                    key = tuple(map(sum, zip(*hits)))
                    best[key] = min(best.get(key, 5.), coefficient(rows, hits))
                for key, value in best.items():
                    result = bounds(rows, *key)
                    self.assertEqual(tuple(map(sum, zip(*result.hits))), key)
                    for counts, pair in zip(rows, result.hits, strict=True):
                        self.assertTrue(all(0 <= h <= c for c, h in zip(counts, pair, strict=True)))
                    self.assertTrue(0 <= result.lower <= result.upper)
                    self.assertLessEqual(float(result.lower), value + 1e-12)
                    self.assertAlmostEqual(float(result.upper), coefficient(rows, result.hits), 11)
                    self.assertLessEqual(value, float(result.upper) + 1e-12)

    def test_exact_and_relaxed(self):
        cert = bounds([(4, 4), (4, 4)], 8, 2)
        self.assertEqual((cert.lower, cert.upper), (F(9, 4), F(9, 4)))
        cert = bounds([(4, 2), (2, 4)], 6, 1)
        self.assertTrue(cert.lower < cert.upper)
        self.assertEqual(bounds([(0, 3), (3, 0)], 0, 3).upper, 0)
        self.assertEqual(bounds([(5, 2), (1, 4)], 1, 2).upper, 0)

    def test_witness_need_not_be_optimal(self):
        rows = [(1, 2), (1, 3), (5, 2)]
        cert = bounds(rows, 5, 0)
        self.assertEqual(cert.hits, ((1, 0), (0, 0), (4, 0)))
        self.assertGreater(coefficient(rows, cert.hits), .95)
        self.assertAlmostEqual(coefficient(rows, ((0, 0), (0, 0), (5, 0))), 40/49)
        self.assertLessEqual(cert.lower, F(40, 49))

    def test_scale_independent_work(self):
        n = 10**80
        cert = bounds([(n,n)], 0, n)
        self.assertEqual((cert.lower, cert.upper), (4, 4))

    def test_bad_inputs(self):
        for rows, a, b in [([], 0, 0), ([(0, 0)], 0, 0), ([(1, 2)], 1, 1),
                            ([(-1, -1)], 1, 1), ([(1,1)], 2, 0), ([(1,1)], 0, -1),
                            ([(True,1)], 1, 1), ([(1,1)], False, 1), ([(1,1.)], 1, 1),
                            ([(2,2,0)], 0, 0)]:
            with self.assertRaises((TypeError, ValueError)):
                bounds(rows, a, b)
