from fractions import Fraction as Q
from itertools import combinations, combinations_with_replacement
import unittest

from rattle_evolve.discount import select


def independent(costs, k, limit):
    """Check the piecewise quadratic dual directly, without finding weights."""
    if k == len(costs):
        return sum(costs) <= k*limit
    if min(costs) > limit:
        return False
    z = sorted(costs)
    for m in range(1, len(z)+1):
        if m <= k:
            continue
        t = (sum(z[:m])-k*limit) / Q(m-k)
        if t < max(limit, z[m-1]) or (m < len(z) and z[m] < t):
            continue
        if sum(max(t-v, 0)**2 for v in z) < k*(t-limit)**2:
            return False
    return True


class Discount(unittest.TestCase):
    def check(self, r, b, q, k, limit):
        result = select(r, budget=b, discount=q, minimum_count=k, limit=limit)
        def charged(chosen):
            return [v*q if i in chosen else v for i,v in enumerate(r)]
        expected = any(independent(charged(m), k, limit) for m in combinations(range(len(r)), b))
        self.assertEqual(result is not None, expected)
        if result is not None:
            chosen, weights = result
            self.assertEqual(len(set(chosen)), b)
            self.assertEqual(len(weights), len(r))
            self.assertEqual(sum(weights), 1)
            self.assertGreaterEqual(min(weights), 0)
            self.assertLessEqual(sum(v*v for v in weights)*k, 1)
            self.assertLessEqual(sum(x*y for x,y in zip(charged(chosen), weights)), limit)

    def test_small_exhaustive(self):
        for r in combinations_with_replacement(range(1,5),4):
            for k in [1,2,3,4,Q(8,3)]:
                for b in [0,1,2,3,4]:
                    self.check(r[::-1], b, Q(1,2), k, Q(3,2))

    def test_no_rounding_at_boundary(self):
        for t in (1-Q(1,10**50), 1, 1+Q(1,10**50)):
            self.check([0, 3, 3], 0, 1, 2, t)
        self.check([3,0,1,0], 1, Q(1,2), 2, 0)

    def test_counterexample(self):
        # Omitting the middle cost succeeds, both adjacent choices fail.
        k, t = Q(1250,451), Q(299,25)
        self.assertTrue(independent([9,20,11], k, t))
        self.assertFalse(independent([9,10,22], k, t))
        self.assertFalse(independent([18,10,11], k, t))
        for costs,u in [([9,10,22],34), ([18,10,11],26)]:
            self.assertEqual(sum((u-x)**2 for x in costs)-k*(u-t)**2, -Q(607,451))
        with self.assertRaises(ValueError):
            select([18,20,22], budget=2, discount=Q(1,2), minimum_count=k, limit=t)

    def test_bad_inputs(self):
        base = dict(budget=1,discount=Q(1,2),minimum_count=1,limit=0)
        for a in [[],[-1],[False],[1.0],[float("nan")]]:
            with self.assertRaises((TypeError,ValueError)):
                select(a, **base)
        for name, bad in [("budget", True),("budget",3),("discount",0),("discount",2),
                          ("limit",False),("minimum_count",0),("minimum_count",3)]:
            with self.assertRaises((TypeError,ValueError)):
                select([1,2], **{**base, name:bad})
