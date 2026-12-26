import unittest
from collections import Counter
from fractions import Fraction as Q

from rattle_evolve.bar import bracket, verify, residual


class BAR(unittest.TestCase):
    def test_ambiguous_midpoint_needs_quarter_steps(self):
        f, r = [1, 3], [2]
        width = Q(1, 4)
        mid = residual(f, r, Q(1, 32), bits=4)
        self.assertLess(mid.lower, 0)
        self.assertGreater(mid.upper, 0)
        self.assertIsNone(bracket(f, r, bits=4, width=width, steps=4))
        endpoints = bracket(f, r, bits=4, width=width, steps=5)
        self.assertEqual(endpoints, (-Q(3, 64), Q(3, 16)))
        self.assertTrue(verify(f, r, endpoints, width=width))

    def test_leading_tail_cancellation(self):
        for x in (10, 100, 10000):
            for k in (2, 3, 4, 5):
                f, r = [x]*(2*k), [x, 2*x]
                pos = residual(f, r, 0)
                neg = residual(r, f, 0)
                self.assertEqual(pos.scale, 2*x if k == 2 else x)
                self.assertEqual((pos.lower, pos.upper), (-neg.upper, -neg.lower))
                if k == 2:
                    self.assertGreater(pos.lower, 0)
                else:
                    self.assertLess(pos.upper, 0)

    def test_sample_multiplicity(self):
        counts = Counter([0, 0, 8])
        for ambiguous in (counts, dict(counts), set(counts), counts.keys()):
            with self.assertRaises(TypeError):
                bracket(ambiguous, [0])
            with self.assertRaises(TypeError):
                verify([0], ambiguous, (0, 0))
        self.assertEqual(bracket(counts.elements(), [0]), bracket([0, 0, 8], [0]))
        self.assertNotEqual(bracket([0, 8], [0]), bracket([0, 0, 8], [0]))

    def test_flat(self):
        for a, b in ((1, 2), (10, 20), (30, 40), (40, 50), (60, 70),
                     (110, 120), (110, 110), (110, 100), (1000, 1200)):
            f, r = [10-a, 10+a], [-10-b, -10+b]
            lo, hi = bracket(f, r)
            self.assertTrue(lo <= 10 <= hi and hi-lo <= Q(1, 2**40))
            self.assertTrue(verify(f, r, (lo, hi)))
            self.assertFalse(verify(f, r, (9, 9)))
            self.assertLess(residual(f, r, 9).upper, 0)
            self.assertGreater(residual(f, r, 11).lower, 0)

    def test_asymmetry(self):
        f, r = [0, 2, -1], [1, 2]
        lo, hi = bracket(f, r)
        self.assertTrue(verify(f, r, (lo, hi)))
        self.assertEqual(bracket(r, f), (-hi, -lo))
        self.assertEqual(bracket([x+888 for x in f], [x-888 for x in r]),
                         (lo+888, hi+888))
        self.assertEqual(bracket(f*3, r*3), (lo, hi))
        self.assertEqual(bracket([4, 4], [-4]), (4, 4))

    def test_no_silent_success(self):
        f, r = [1, 3], [2]
        self.assertIsNone(bracket(f, r, steps=1))
        self.assertFalse(verify(f, r, (-2, 3)))
        self.assertFalse(verify(f, r, (3, -2)))
        for sample in ([], [False], [1.0], ["1"]):
            with self.assertRaises((ValueError, TypeError)):
                bracket(f, sample)
        for kwargs in (dict(width=0), dict(bits=0), dict(steps=False)):
            with self.assertRaises(ValueError):
                bracket(f, r, **kwargs)

    def test_unequal_counts_at_an_extreme(self):
        # The single distinct work per direction need not be a mirrored pair.
        f, r = [10001, 10001], [9999]
        lo, hi = bracket(f, r)
        self.assertTrue(verify(f, r, (lo, hi)))
        self.assertTrue(1 < lo <= hi < 2)
        self.assertGreater(residual(f, r, hi).scale, 9000)
