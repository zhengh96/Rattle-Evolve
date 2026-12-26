"""Input, cost and uncertainty contracts for the fixed design evaluator."""
import unittest
from fractions import Fraction as Q

from rattle_evolve.group_risk import Plan, audit


class RiskContract(unittest.TestCase):
    def test_mixture(self):
        # Four trays of four readings. Each accessed tray costs two units.
        census = Plan(Q(1, 3), (4,), (1,))
        spread = Plan(Q(2, 3), (1, 1), (Q(1, 2), Q(1, 2)))
        r = audit(4, 4, 2, 6, (census, spread))
        self.assertEqual(r.between, Q(5, 9))
        self.assertEqual(r.within, Q(1, 3))
        self.assertEqual(r.worst, r.between)
        self.assertEqual(r.bounds(Q(1, 4), Q(3, 4)), (Q(7, 18), Q(1, 2)))

    def test_every_branch_must_fit(self):
        small = Plan(Q(5, 6), (1,), (1,))
        large = Plan(Q(1, 6), (4,), (1,))
        with self.assertRaises(ValueError):
            audit(4, 4, 1, 3, (small, large))
        r = audit(4, 4, 1, 5, (small, large))
        self.assertEqual(r.expected_cost, Q(5, 2))
        self.assertEqual(r.maximum_cost, 5)

    def test_reversed_envelope_and_census(self):
        p = Plan(1, (1,)*4, (Q(1, 4),)*4)
        r = audit(4, 4, 0, 4, (p,))
        self.assertEqual(r.bounds(0, 1), (0, Q(1, 4)))
        self.assertEqual(r.loss(Q(1, 2)), Q(1, 8))
        full = Plan(1, (4,)*4, (Q(1, 4),)*4)
        self.assertEqual(audit(4, 4, 0, 16, (full,)).worst, 0)
        with self.assertRaises(ValueError):
            r.bounds(1, 0)
        for bad in (True, 0.5, -1, 2, "0"):
            with self.subTest(bad=bad), self.assertRaises((TypeError, ValueError)):
                r.loss(bad)

    def test_invalid_inputs(self):
        good = Plan(1, (1,), (1,))
        for args in ((1, 4, 1, 10), (2, 1, 1, 10), (4, 4, -1, 10),
                     (4, 4, 1, -1), (4., 4, 0, 1), (4, 4, False, 1)):
            with self.subTest(args=args), self.assertRaises((TypeError, ValueError)):
                audit(*args, (good,))
        for specs in ((), (good, good), (Plan(Q(1, 2), (1,), (1,)),),
                      (Plan(-1, (1,), (1,)), Plan(2, (1,), (1,))),
                      (Plan(1., (1,), (1,)),), (Plan(1, (), ()),),
                      (Plan(1, (5,), (1,)),), (Plan(1, (1,)*5, (Q(1, 5),)*5),),
                      (Plan(1, (0,), (1,)),), (Plan(1, (True,), (1,)),),
                      (Plan(1, (1,), (0,)),), (Plan(1, (1,), (1, 0)),),
                      (Plan(1, (1,), (1.,)),), (Plan(1, (1,), (True,)),)):
            with self.subTest(specs=specs), self.assertRaises((TypeError, ValueError)):
                audit(4, 4, 1, 20, specs)
