"""Compare ordered pruning against a separate exhaustive rational root check."""
from fractions import Fraction as Q
from itertools import product
from math import prod
import unittest

from rattle_evolve.profile_box import minimize


def information(costs, mass):
    # Bracket x via the polynomial obtained after multiplying all denominators.
    scale = 10**30
    lo, hi = 0, len(costs)*max(costs)*scale
    while hi-lo>1:
        x = (hi+lo)//2
        den = [x+c*scale for c in costs]
        d = prod(den)
        if x * sum(d//a for a in den) <= mass*d:
            lo = x
        else:
            hi = x
    p = [Q(lo, lo+c*scale) for c in costs]
    # For c>=1 the probability derivative is <=1. The objective's
    # coordinate derivatives with respect to p lie in [-4,4].
    return sum(4*u*(1-u) for u in p), Q(4*len(costs),scale)


class Ordered(unittest.TestCase):
    def test_extreme_tails_share_the_same_root(self):
        box = [(1,1)]*4 + [(10**30,10**75)]*12
        result = minimize(box, 2, max_corners=2)
        self.assertTrue(result.complete)
        self.assertEqual(result.corners, 1)
        self.assertLessEqual(result.lower, 4)
        self.assertGreaterEqual(result.upper, 4)

    def test_reciprocal_costs_and_complement(self):
        box = [(1,2), (10,20), (10**30,10**75), (100,100)]
        reverse = [(Q(1,b), Q(1,a)) for a,b in box]
        a = minimize(box, 1)
        b = minimize(reverse, 3)
        self.assertLessEqual(max(a.lower,b.lower),min(a.upper,b.upper))

    def test_exact_budget_change(self):
        box = [(10**i,10**(i+1)) for i in reversed(range(8))]
        out = minimize(box, 4, max_corners=9)
        self.assertTrue(out.complete)
        self.assertLessEqual(out.corners,9)
        value, err = min(information(v, 4) for v in product(*box))
        self.assertLessEqual(out.lower, value-err)
        self.assertGreaterEqual(out.upper, value+err)
        self.assertLess(out.upper-out.lower, Q(1,10**17))

    def test_linear_reversal_still_checked(self):
        # The equal-coefficient ordering rule cannot prune this case.
        box = [(1,2), (2,4)]
        self.assertFalse(minimize(box, 1, [1,-1], max_corners=3).complete)
        out = minimize(box, 1, [1,-1], max_corners=4)
        self.assertTrue(out.complete)
        self.assertEqual(out.corners, 4)
        self.assertLessEqual(out.lower,2)
        self.assertGreaterEqual(out.upper,2)
        self.assertLess(out.upper-out.lower,Q(1,10**17))

    def test_overlapping_mixed_choices(self):
        box = [(1,10),(1,10),(1,10),(1,10)]
        result = minimize(box, 2, max_corners=5)
        self.assertFalse(result.complete)
