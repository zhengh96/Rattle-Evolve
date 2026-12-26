"""Consumer checks with analytic optima, independent of the box search."""

import unittest
from fractions import Fraction as Q

from rattle_evolve.profile_box import minimize


class ConsumerTests(unittest.TestCase):
    def check_bounds(self, result, exact, *, complete=True):
        self.assertIsInstance(result.lower, Q)
        self.assertIsInstance(result.upper, Q)
        self.assertIs(result.complete, complete)
        self.assertLessEqual(result.lower, exact)
        self.assertLessEqual(exact, result.upper)
        if complete:
            # A loose accuracy check for the small examples at 80 bits.
            self.assertLess(result.upper - result.lower, Q(1, 2**48))

    def test_independent_identical_intervals(self):
        # For any x, max(p)-min(p) <= 8x/((x+1)(x+9)) <= 1/2.
        # Mean p=1/2, so Var(p)<=1/16 and F>=3. Two 1s and two 9s
        # attain equality at x=3. Tying repeated intervals instead gives 4.
        self.check_bounds(minimize([(1, 9)] * 4, 2), Q(3))

    def test_linear_term_reverses_the_preferred_endpoint(self):
        # For two entries p1=1/(1+sqrt(c1/c2)). F=8p1(1-p1)+2p1-3
        # is concave on [1/4,4/5]. The quadratic alone prefers 4/5.
        result = minimize([(Q(1, 16), 9), (1, 1)], 1, [-1, -3])
        self.check_bounds(result, Q(-1))

    def test_fixed_coordinates_and_noncentral_mass(self):
        # Choose probabilities first. Their sum is 3 and x=17/29.
        p = [Q(1, 2), Q(2, 3), Q(3, 4), Q(5, 6), Q(1, 4)]
        coefficients = [100, 102, 100, Q(203, 2), 101]
        c = [Q(17, 29) * (1 - u) / u for u in p]
        exact = sum(4*u*(1-u) + a*u for u, a in zip(p, coefficients))
        result = minimize([(v, v) for v in c], 3, coefficients, max_corners=1)
        self.check_bounds(result, exact)
        self.assertEqual(result.corners, 1)

    def test_irrational_value_enclosed_on_both_sides(self):
        # F=24 sqrt(2)-32. Squaring after translation checks the direction
        # of each rounding without a floating point reference value.
        result = minimize([(1, 1), (2, 2)], 1)
        self.assertIs(result.complete, True)
        self.assertIsInstance(result.lower, Q)
        self.assertIsInstance(result.upper, Q)
        self.assertGreater(result.lower, 0)
        self.assertLessEqual((result.lower + 32)**2, 1152)
        self.assertGreaterEqual((result.upper + 32)**2, 1152)
        self.assertLess(result.upper - result.lower, Q(1, 2**48))

    def test_budget_does_not_turn_an_incumbent_into_a_lower_bound(self):
        for a in ([-1, -3], [-3, -1]):
            with self.subTest(linear=a):
                result = minimize([(1, 9), (1, 9)], 1, a, max_corners=1)
                # p1 ranges from 1/4 to 3/4. The optimal corner swaps
                # when the coefficients do. Both minima are -1.
                self.check_bounds(result, Q(-1), complete=False)
                self.assertEqual(result.corners, 1)

    def test_reject_uncovered_domains_and_inexact_inputs(self):
        box = [(1, 2), (1, 1)]
        for costs, mass, linear in [
            ([(99, 99), (Q(1, 99), Q(1, 99)),
              (Q(19505, 41386), Q(41386, 19505))], Q(3, 2), None),
            (box, Q(1), None),
            (box, True, None),
            (box, 1.0, None),
            (box, 0, None),
            (box, 2, None),
            ([(1, 0), (1, 1)], 1, None),
            ([(2, 1), (1, 1)], 1, None),
            ([(0, 1), (1, 1)], 1, None),
            ([(True, 2), (1, 1)], 1, None),
            ([(1, 2.0), (1, 1)], 1, None),
            (box, 1, [0]),
            (box, 1, [False, 0]),
            (box, 1, [0, 0.0]),
            (box, 1, [0, 2 + Q(1, 2**90)]),
        ]:
            with self.subTest(costs=costs, mass=mass, linear=linear):
                with self.assertRaises(ValueError):
                    minimize(costs, mass, linear)


if __name__ == "__main__":
    unittest.main()
