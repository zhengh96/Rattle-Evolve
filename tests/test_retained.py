from fractions import Fraction as Q
from itertools import product
import unittest

from rattle_evolve.retained import regimes


class Retained(unittest.TestCase):
    def test_copy_changes_decision(self):
        events = [(0, 0), (3, 1), (4, 4)]
        r = regimes(events, events, 2, 4)
        self.assertLess(r["independent"][1], Q(2, 5))
        self.assertEqual(r["iid_pairs"], (Q(1, 2),)*2)
        self.assertEqual(r["columns"], (Q(1, 2),)*2)
        self.assertEqual(r["marginals"], (Q(1, 2),)*2)

    def test_two_crossing_curves(self):
        a = [(0, 0), (2, 0), (4, 4)]
        b = [(0, 0), (4, 2), (4, 4)]
        r = regimes(a, b, 2, 4)
        # All draws must be on the common atom. Under each sign just one
        # of the two types has mass 1/2 there, the other has mass 1.
        self.assertEqual(r["independent"], (Q(1, 4),)*2)
        self.assertEqual(r["iid_pairs"], (Q(1, 4),)*2)
        self.assertEqual(r["columns"], (Q(1, 4),)*2)
        self.assertEqual(r["marginals"], (Q(1, 2),)*2)

    def test_pair_assumption_strictly_matters(self):
        a = [(0,0),(2,1),(4,4)]
        b = [(0,0),(3,2),(4,4)]
        values = regimes(a, b, 3, 4)
        self.assertEqual(values["independent"], (Q(69, 128),)*2)
        self.assertEqual(values["iid_pairs"], (Q(39, 64),)*2)
        self.assertEqual(values["columns"], (Q(21, 32),)*2)
        self.assertEqual(values["marginals"], (Q(3, 4),)*2)

    def test_enclosure_against_all_ordered_sequences(self):
        # (4, 3) is below the segment from (3, 1) to (7, 4) on the ROC plot.
        a = [(0, 0), (3, 1), (4, 3), (7, 4), (7, 4), (8, 8)]
        b = [(0, 0), (2, 2), (5, 3), (8, 8)]
        first = [(3, 1), (4, 3), (1, 4)]
        second = [(5, 3), (3, 5)]
        atoms = [(p*x, q*y) for (p,q),(x,y) in product(first, second)]
        for k in range(1, 5):
            correct = 0
            for word in product(atoms, repeat=k):
                p = q = 1
                for x, y in word:
                    p *= x
                    q *= y
                correct += min(p, q)
            answer = Q(correct, 64**k)
            for grid in (1, 2, 11, 2000):
                lo, hi = regimes(a, b, k, 8, cells=grid)["independent"]
                self.assertLessEqual(lo, answer)
                self.assertGreaterEqual(hi, answer)
            self.assertEqual(lo, hi)

    def test_repeated_endpoints_and_singular_masses(self):
        unit = [(0,0),(1,3),(4,4)]
        apart = [(0,0),(0,0),(4,0),(4,4)]
        self.assertEqual(set(regimes(unit, unit, 2, 4).values()), {(1,1)})
        self.assertEqual(set(regimes(apart, unit, 2, 4).values()), {(0,0)})

    def test_invalid_curve(self):
        u = [(0,0),(4,4)]
        for bad in ([], [(0,0)], [(0,0),(4,4),(3,4)], [(0,0),(2,1.0),(4,4)],
                    [(0,0),(True,0),(4,4)], [(0,0),(-1,1),(4,4)]):
            with self.assertRaises(ValueError):
                regimes(bad,u,2,4)
        for k,d,grid in [(0,4,2),(True,4,2),(1,0,1),(1,4,0)]:
            with self.assertRaises(ValueError):
                regimes(u,u,k,d,cells=grid)
