"""Exact oracles and rejection cases for the fractional extension."""
from fractions import Fraction as Q
from itertools import product
from math import prod
from unittest import TestCase

from rattle_evolve.profile_box import minimize, minimize_fractional


def oracle(costs, k):
    """Bracket the polynomial zero on a fixed decimal grid for costs >= 1."""
    unit = 10**29
    left, right = 0, max(costs) * len(costs) * unit * k.denominator
    while right - left > 1:
        mid = (left + right) // 2
        factors = [mid + unit * c for c in costs]
        d = prod(factors)
        if mid * sum(d // a for a in factors) <= k * d:
            left = mid
        else:
            right = mid
    p = [Q(left, left + unit * c) for c in costs]
    return sum(4 * t * (1 - t) for t in p), Q(4 * len(costs), unit)


class Fractional(TestCase):
    def test_ratio_uses_two_distinct_other_coordinates(self):
        box = [(1, 64), (8, 9), (8, 8)]
        out = minimize_fractional(box, Q(3, 2))
        ref, err = min(oracle(c, Q(3, 2)) for c in product(*box))
        self.assertLessEqual(out.lower, ref + err)
        self.assertGreaterEqual(out.upper, ref - err)
        self.assertTrue(out.complete)
        with self.assertRaises(ValueError):
            minimize_fractional([(1, 64), (8, 9), (1, 1)], Q(3, 2))

    def test_exact_mass_and_scaling(self):
        for k in (1, Q(1), Q(1, 3), Q(5, 2)):
            out = minimize_fractional([(1, 1)] * 3, k)
            expected = 4 * k * (1 - Q(k, 3))
            self.assertLessEqual(out.lower, expected)
            self.assertGreaterEqual(out.upper, expected)
            self.assertLess(out.upper - out.lower, Q(1, 10**17))
        for k in (True, 0, 1.5, Q(7, 2)):
            with self.assertRaises(ValueError):
                minimize_fractional([(1, 1)] * 3, k)

    def test_exclude_moving_cost(self):
        # Only the two other costs matter, even if the moving one varies widely.
        out = minimize_fractional([(1, 1), (61, 61), (Q(1, 1000), 1000)], Q(3, 2))
        self.assertTrue(out.complete)
        with self.assertRaises(ValueError):
            minimize_fractional([(1, 1), (62, 62), (1, 2)], Q(3, 2))
        self.assertTrue(minimize_fractional([(1, 1000)] * 2, Q(3, 2)).complete)
        fixed = [(1, 1), (1000, 1000), (1, 1)]
        self.assertTrue(minimize_fractional(fixed, Q(3, 2)).complete)
        self.assertEqual(minimize_fractional(fixed, 1), minimize(fixed, 1))

    def test_crossing_the_threshold(self):
        # At total 3/2 and x=3/4, solve for the third cost exactly.
        for s in (Q(7), Q(8)):
            p, q = Q(3, 4) / (Q(3, 4) + s), 3*s / (3*s + 4)
            t = Q(3, 2) - p - q
            c = Q(3, 4) * (1 - t) / t
            box = [(s, s), (1/s, 1/s), (c, 1/c)]
            endpoint = 4 * sum(u * (1-u) for u in (p, q, t))
            center = 1 + 8*s / (1+s)**2
            if s == 7:
                self.assertLess(endpoint, center)
                result = minimize_fractional(box, Q(3, 2))
                self.assertLessEqual(result.lower, endpoint)
                self.assertGreaterEqual(result.upper, endpoint)
            else:
                self.assertGreater(endpoint, center)
                with self.assertRaises(ValueError):
                    minimize_fractional(box, Q(3, 2))

    def test_against_all_endpoints(self):
        for box in ([(1, 2), (2, 4), (4, 8), (8, 16), (16, 32)],
                    [(1, 5), (2, 6), (3, 7), (4, 8)]):
            for k in (Q(1, 3), Q(5, 2), len(box) - Q(1, 7)):
                ref, err = min(oracle(c, k) for c in product(*box))
                for budget in (1, 6, 32):
                    out = minimize_fractional(box, k, max_corners=budget)
                    self.assertLessEqual(out.corners, budget)
                    self.assertLessEqual(out.lower, ref + err)
                    self.assertGreaterEqual(out.upper, ref - err)
                    if budget >= (6 if len(box) == 5 else 32):
                        self.assertTrue(out.complete)
                        self.assertLess(out.upper - out.lower, Q(1, 10**17))
