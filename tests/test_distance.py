from fractions import Fraction as F
from math import sqrt
import unittest

from rattle_evolve.distance import enclose, refine


class TestDistance(unittest.TestCase):
    def test_borderline(self):
        # Rounding hides the strictly positive second component.
        self.assertEqual(sqrt(1 + 2**-80), 1)
        report = refine([(1, F(1, 2**40))], 1, start=8, limit=128)
        self.assertEqual(report.decision, "above")
        self.assertGreater(report.lower, 1)
        self.assertEqual(report.bits, 128)

    def test_inconclusive_and_exact(self):
        self.assertEqual(refine([(1, F(1, 2**40))], 1, limit=32).decision, "unresolved")
        self.assertEqual(refine([(0, 0), (F(3,7), F(4,7))], F(5,7)).decision, "equal")
        self.assertEqual(refine([(1, 1)], F(3,2)).decision, "below")

    def test_limits(self):
        self.assertEqual(enclose([], 1), (0, 0))
        for bad in (1., True, '1'):
            with self.assertRaises(TypeError):
                enclose([(bad,)], 16)
        for bad in ([], [1], [0, 1]):
            with self.assertRaises(ValueError):
                enclose([(1, 1, 1), bad], 16)
        with self.assertRaises(ValueError):
            refine([], 0, start=9, limit=8)

    def test_one_pass_and_cap(self):
        r = refine(((1, 1) for _ in range(2)), F(2828427125, 10**9), start=5, limit=19)
        self.assertEqual((r.bits, r.decision), (19, "unresolved"))
        self.assertLess(r.lower**2, 8)
        self.assertGreater(r.upper**2, 8)
        self.assertLessEqual(r.upper-r.lower, F(2, 2**19))

    def test_exact_inequalities(self):
        for bits in (1, 8, 51):
            for i in range(-15, 16):
                x = F(i, 13)
                lo, hi = enclose([(x, 2)], bits)
                self.assertLessEqual(lo**2, x*x + 4)
                self.assertGreaterEqual(hi**2, x*x + 4)
                self.assertLessEqual(hi-lo, F(1, 2**bits))
