from fractions import Fraction as F
from itertools import accumulate, pairwise
import unittest

from rattle_evolve.rare import audit_budget


class RareEvents(unittest.TestCase):
    def test_coupling_saves_a_draw(self):
        plan = audit_budget([F(1, 2)]*2, F(3, 10), F(4, 5))
        self.assertEqual(plan.means, (F(3, 2),)*2)
        self.assertEqual(plan.cap, 3)
        self.assertEqual(plan.fixed, 4)
        self.assertEqual(plan.expected, F(12, 5))
        self.assertEqual(plan.counts(0), (1, 2))
        self.assertEqual(plan.counts(F(1, 2)), (2, 1))

    def test_guaranteed_detection_and_knots(self):
        plan = audit_budget([1, F(1, 2), F(3, 4)], F(1, 4), 1)
        self.assertEqual(plan.means, (F(3, 4), 2, 1))
        self.assertEqual(plan.fixed, plan.cap)
        self.assertEqual(plan.expected, sum(plan.means))

    def test_every_offset_interval(self):
        rates = [F(2, 3), F(1, 5), 1, F(1, 12), F(2, 3)]
        alpha, power = F(1, 20), F(9, 10)
        plan = audit_budget(rates, alpha, power)
        points = {(-x) % 1 for x in accumulate(plan.means)}
        errors = [0]*len(rates)
        expected = 0
        max_draws = 0
        for a, b in pairwise(sorted(points | {0, 1})):
            ns = plan.counts(a)
            self.assertEqual(ns, plan.counts((a+b)/2))
            max_draws = max(max_draws, sum(ns))
            expected += power*(b-a)*sum(ns)
            for i, n in enumerate(ns):
                errors[i] += power*(b-a)*(1-rates[i])**n
        self.assertEqual(max_draws, plan.cap)
        self.assertEqual(errors, [alpha]*len(rates))
        self.assertEqual(expected, plan.expected)
        # Removing one fixed check would exceed the permitted miss rate.
        for r, x in zip(rates, plan.means):
            k = -(-x // 1)
            self.assertLessEqual(power*(1-r)**k, alpha)
            self.assertGreater(power*(1-r)**(k-1), alpha)

    def test_rare_failure(self):
        plan = audit_budget([F(1, 100)], F(1, 20), 1)
        self.assertEqual(plan.cap, 299)
        self.assertLessEqual(F(99,100)**299, F(1,20))
        self.assertGreater(F(99,100)**298, F(1,20))
        with self.assertRaises(OverflowError):
            audit_budget([F(1, 10**15)], F(1,20), 1)

    def test_invalid(self):
        for args in (([], F(1,3), 1), ([1], 0, 1), ([1], F(1,2), F(1,2)),
                     ([1], F(1,2), 2), ([1], True, 1), ([1], F(1,2), 1.0)):
            with self.assertRaises(ValueError):
                audit_budget(*args)
        for x in (0, -1, 2, F(-1, 3), 0.5, True, "0.5"):
            with self.assertRaises(ValueError):
                audit_budget([x], F(1,20), 1)
        for x in (-1, 1, False, .5, "0", F(4, 3)):
            with self.assertRaises(ValueError):
                audit_budget([1], F(1, 2), 1).counts(x)
