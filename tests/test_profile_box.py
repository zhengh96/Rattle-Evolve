from fractions import Fraction as Q
from unittest import TestCase

from rattle_evolve.profile_box import minimize


class Profile(TestCase):
    def test_order_is_required(self):
        for costs, linear in (({(1,2), (2,3)}, None),
                              ([(1,2), (3,4)], {0: 2, 1: 0}),
                              ([{1,2}, (3,4)], None)):
            with self.assertRaises(ValueError):
                minimize(costs, 1, linear)

    def test_completion_is_not_precision(self):
        result = minimize([(1, 1)] * 30, 15, bits=2)
        self.assertTrue(result.complete)
        self.assertLess(result.lower, result.upper)

    def test_two(self):
        result = minimize([(1, 4), (1, 1)], 1)
        self.assertLessEqual(result.lower, Q(16, 9))
        self.assertGreaterEqual(result.upper, Q(16, 9))
        self.assertLess(result.upper - result.lower, Q(1, 10**17))
        self.assertTrue(result.complete)

    def test_noninteger_counterexample(self):
        values=[]
        for x, cost in [(Q(1,2),Q(19505,41386)),(Q(1),Q(1)),(Q(2),Q(41386,19505))]:
            p=[x/(x+c) for c in (99,Q(1,99),cost)]
            self.assertEqual(sum(p),Q(3,2))
            values.append(sum(4*y*(1-y) for y in p))
        self.assertEqual(values[0],values[-1])
        self.assertGreater(values[0],values[1])
        with self.assertRaises(ValueError):
            minimize([(1,2)]*3,Q(3,2))

    def test_budget(self):
        result=minimize([(1,2)]*6,2,max_corners=2)
        self.assertFalse(result.complete)
        self.assertLessEqual(result.corners,2)
        self.assertLessEqual(result.lower,result.upper)

    def test_centered_shift(self):
        q=Q(10**30)
        result=minimize([(1,1)]*3,1,[q+1,q-1,q])
        self.assertLessEqual(result.lower,q+Q(8,3))
        self.assertGreaterEqual(result.upper,q+Q(8,3))
        self.assertLess(result.upper-result.lower,Q(1,10**17))
