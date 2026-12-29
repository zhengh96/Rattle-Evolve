"""Independent checks of the fixed-truth rule, using synthetic reports only."""
from fractions import Fraction as Q
from itertools import product
from math import comb, nextafter
import unittest

from rattle_evolve.fixed_truth import CUTS, first_rejection


class FixedTruth(unittest.TestCase):
    def test_exact_false_rejection_bound(self):
        # Group counts at the ends of the four constant-boundary stages.
        # A survivor has at most 1, 2, 3 and 4 misses at these times.
        self.assertEqual(CUTS, (5, 5) + (2,)*4 + (3,)*3 + (4,)*6 + (5,)*17)
        counts = [0]*5
        for a, b, c, d in product(range(2), range(3), range(4), range(5)):
            if a+b <= 2 and a+b+c <= 3 and a+b+c+d <= 4:
                counts[a+b+c+d] += comb(6,a)*comb(3,b)*comb(6,c)*comb(17,d)
        self.assertEqual(counts, [1, 32, 481, 4531, 29597])
        risk = 1 - sum(n*Q(19**(32-k),20**32) for k,n in enumerate(counts))
        self.assertLess(risk, Q(1,20))
        self.assertGreater(risk, Q(4997,100000))

    def test_past_centers_stay_excluded(self):
        # There is a fit at every look considered separately. No single
        # center survives both the sixth and eighth reports.
        x = [0, 0, 1.5, 1.5, 1.5, 3, 3, 3]
        for t, cut in enumerate(CUTS[:len(x)],1):
            self.assertTrue(any(sum(abs(y-v)>1 for y in x[:t]) < cut for v in (1,2)))
        self.assertEqual(first_rejection(x,1), 8)
        self.assertIsNone(first_rejection(x[:7],1))

    def test_closed_window_and_early_termination(self):
        self.assertIsNone(first_rejection([0,2]*16,1))
        self.assertEqual(first_rejection([0,nextafter(2.,3.),0,3],1),4)
        self.assertEqual(first_rejection([None,None]+[7]*30,0),3)
        self.assertIsNone(first_rejection([None,None],0))
        self.assertEqual(first_rejection([0,2**-1074]*2,0),4)
        self.assertIsNone(first_rejection([10**40]*32,Q(1,7)))

    def test_exhaustive_prefixes(self):
        # For integer reports and radius 1 all nonempty intersections have
        # an integer witness. Enumerate centers independently of endpoints.
        for x in product((None,0,1,3),repeat=6):
            live = list(range(-1,5))
            expected = None
            for t, cut in enumerate(CUTS[:6],1):
                live = [v for v in live
                        if sum(y is None or abs(y-v)>1 for y in x[:t]) < cut]
                if not live:
                    expected = t
                    break
            self.assertEqual(first_rejection(x,1),expected)

    def test_invalid(self):
        for values, radius in [
            ([],1), ([1]*33,1), ({1,2},1), ([0],-1), ([True],1),
            ([1],True), ([None,None,None,float("inf")],1), ([float("nan")],1),
            ([1],float("inf")), (["1"],1),
        ]:
            with self.assertRaises((ValueError,TypeError)):
                first_rejection(values,radius)
