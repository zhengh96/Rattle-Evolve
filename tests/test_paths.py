from fractions import Fraction as F
from itertools import product
from math import isqrt
import unittest

from rattle_evolve.paths import compare_paths, compare_roots, multiply, normalize


class PathTests(unittest.TestCase):
    def test_near_zero_at_four_independent_roots(self):
        scale = 2**180
        terms = [(1, n) for n in (2, 3, 5, 7)]
        floor_sum = sum(isqrt(n * scale**2) for _, n in terms)
        kwargs = dict(constant=-F(floor_sum, scale), start=2, limit=2)
        low = compare_roots(terms, rank_limit=3, **kwargs)
        high = compare_roots(terms, rank_limit=4, **kwargs)
        self.assertEqual(low.decision, "unresolved")
        self.assertEqual((high.decision, high.rank), ("above", 4))
        self.assertGreater(high.lower, 0)
        self.assertLess(high.lower, F(len(terms), scale))

    def test_retracing_and_different_splits(self):
        left = iter([(1, 1), (-1, -1)])
        right = [(2, 2)]
        tie = compare_paths(left, right, rank_limit=0)
        self.assertEqual((tie.decision, tie.lower, tie.upper), ("equal", 0, 0))
        self.assertEqual(compare_paths([], []).decision, "equal")
        self.assertEqual(compare_paths([], [(0, 1)], threshold=-1).decision, "equal")
        same = iter(right)
        self.assertEqual(compare_paths(same, same).decision, "equal")

    def test_near_tie(self):
        a, b = [(1, 1)], [(1, 1 + F(1, 2**300))]
        low = compare_paths(a, b, limit=37, rank_limit=1)
        high = compare_paths(a, b, limit=37, rank_limit=2)
        self.assertEqual((low.decision, low.bits), ("unresolved", 37))
        self.assertEqual((high.decision, high.rank), ("below", 2))
        self.assertLess(high.upper, 0)
        self.assertGreater(compare_paths(b, a).lower, 0)

    def test_upper_and_lower_grid_endpoints(self):
        for q in (1 + F(1, 2**130), 1 - F(1, 2**130)):
            for c in (-1, 1):
                r = compare_roots([(c, q)], constant=-c, limit=8, rank_limit=0)
                lo, hi = sorted((1+c*r.lower, 1+c*r.upper))
                self.assertLessEqual(lo*lo, q)
                self.assertLessEqual(q, hi*hi)
                self.assertGreater(r.lower*r.upper, 0)

    def test_products(self):
        self.assertEqual(normalize([(3, F(2, 9)), (-1, 2)]), ())
        a = iter([(1, 2), (1, 3)])
        self.assertEqual(normalize(multiply(a, a) + ((-2, 6), (-5, 1))), ())
        # A fourth term restores a class whose coefficient vanished earlier.
        result = normalize([(1, 2), (-1, 8), (1, 2), (2, 18)])
        self.assertEqual(result, ((6, 2),))

    def test_two_squarings(self):
        for x, y, z in product((0, F(1, 7), 1, 2, 3, 5, 8, 12), repeat=3):
            gap = z-x-y
            residual = 1 if gap < 0 else 4*x*y-gap*gap
            expected = "above" if residual > 0 else "below" if residual < 0 else "equal"
            r = compare_roots([(1, x), (1, y), (-1, z)], start=1, limit=1)
            self.assertEqual(r.decision, expected)

    def test_dependent_products(self):
        # Compare all seven nonconstant monomials in a three-generator basis.
        scale = 1 << 240
        terms = [(F((-1)**d, d+1), d) for d in (2, 3, 5, 6, 10, 15, 30)]
        lo = hi = 0
        for c, d in terms:
            n = isqrt(d*scale**2)
            lo += min(c*n, c*(n+1))/scale
            hi += max(c*n, c*(n+1))/scale
        for sign in (-1, 1):
            t = -(lo+hi)/2 + F(sign, 2**160)
            result = compare_roots(terms, constant=t, start=2, limit=2)
            self.assertEqual(result.rank, 3)
            self.assertLessEqual(result.lower, lo+t)
            self.assertGreaterEqual(result.upper, hi+t)
            self.assertGreater(min(sign*result.lower, sign*result.upper), 0)

    def test_bad_inputs(self):
        for a, b in (([(1,)], [(1, 2)]), ([], [()])):
            with self.assertRaises(ValueError):
                compare_paths(a, b)
        with self.assertRaises(TypeError):
            compare_roots([(1.0, 2)])
        with self.assertRaises(ValueError):
            compare_roots([(0, -1)])
        for args in (dict(rank_limit=True), dict(rank_limit=-1), dict(start=8, limit=7)):
            with self.assertRaises(ValueError):
                compare_paths([], [], **args)
