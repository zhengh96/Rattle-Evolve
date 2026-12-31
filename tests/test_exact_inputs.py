"""Rational inputs must use Python integers before arithmetic or comparison."""
from fractions import Fraction as F
import unittest

from rattle_evolve import (
    bar, coverage, panels, work_cut,
    avoidance, budget, conditional, contrast, distance, enclosure, group_risk, growth, inspection,
    judge, midpoint, pairing, pooling, prefix, profile_box, refresh, repeat, retention, tilt, window,
)


class Component(int):
    """Trap multiplication, including the cross-products in Fraction comparisons."""

    def __mul__(self, other):
        raise OverflowError("arithmetic on a caller's integer component")

    __rmul__ = __mul__


class Source(int):
    # Fraction reduces both integers with // after combining their ratios.
    @property
    def numerator(self):
        return self

    def __mul__(self, other):
        return Source(int(self) * other)

    def __floordiv__(self, other):
        return Component(int(self) // other)


def supplied(n, d=1):
    return F(Source(n), Source(d))


class ExactInputs(unittest.TestCase):
    def test_partial_works(self):
        expected = bar.prefix_residual([F(1, 3)], [F(-1, 2)], F(1, 7), final=(2, 3))
        actual = bar.prefix_residual([supplied(1, 3)], [supplied(-1, 2)],
                                     supplied(1, 7), final=(2, 3))
        self.assertEqual(actual, expected)

    def test_work_cut(self):
        f, r = [supplied(8), 9], [8, supplied(9)]
        spec = dict(radius=supplied(1, 2), mean=supplied(1, 4), kish=supplied(3, 2))
        self.assertIsNotNone(work_cut.find_cut(f, r, **spec))
        self.assertTrue(work_cut.verify(f, r, supplied(1, 3), **spec))

    def test_panels(self):
        edges = [(0, 1, supplied(1, 3), supplied(1, 3))]
        orders = [(1, (1,))]
        reading = {0: supplied(2, 3)}
        self.assertIsNone(panels.options(2, edges, orders, reading, 1))
        self.assertEqual(panels.reply(2, edges, orders, reading, 1, 0)[1], 1)
        self.assertIsNone(panels.options(2, edges, orders, {**reading, 1: supplied(1)}, 0))

    def test_coverage(self):
        p = [[supplied(1, 3), supplied(2, 3)]] * 2
        result = coverage.bounds(p)
        self.assertEqual(result.upper, F(2, 3))
        self.assertTrue(coverage.verify(p, result))
        self.assertTrue(coverage.verify(p, coverage.Bounds(
            supplied(0), supplied(2, 3), (0,), (),
            ((supplied(1, 3), supplied(1, 3)),) * 2)))

    def test_midpoint_canonicalizes_before_comparing_and_thinning(self):
        right = midpoint.Run(1, ("right",), (1,))
        for ratio in (supplied(1, 8), supplied(8, 1)):
            left = midpoint.Run(1, ("hit",), (ratio,))
            stored, = left.ratios
            self.assertIs(type(stored.numerator), int)
            self.assertIs(type(stored.denominator), int)
            # Choose the left run. The first and last cells of the unit
            # interval lie on opposite sides of 2*sqrt(8)/9.
            for cell, expected in [(0, "hit"), (2**32-1, "fresh")]:
                with self.subTest(ratio=ratio, cell=cell):
                    tape = iter([0, cell])
                    got = midpoint.sample(left, right, 1, lambda k: ["fresh"]*k,
                                          lambda n: next(tape))
                    self.assertEqual(got, (expected,))
                    self.assertEqual(list(tape), [])
        for num in (0, -1):
            with self.assertRaises(ValueError):
                midpoint.Run(1, (0,), (supplied(num, 8),))

    def test_enclosure_weights_and_bounds(self):
        one = supplied(1)
        radius2 = supplied(2**61+1, 2**61+3)
        table = [[0, one], [one, 0]]
        self.assertIsNone(enclosure.obstruction(table, radius2))
        self.assertFalse(enclosure.verify(table, radius2, [one, one]))
        self.assertTrue(enclosure.verify(table, supplied(1, 4), [one, one]))

    def test_saved_coefficients(self):
        q = supplied(1, 2**32)
        exact = F(1, 2**32)
        risk = group_risk.Risk(q, F(0), 4, F(4))
        with self.subTest(method="loss"):
            self.assertEqual(risk.loss(exact), exact**2)
        with self.subTest(method="worst"):
            self.assertEqual(risk.worst, exact)
        with self.subTest(method="restore"):
            plan = pairing.Plan((0,), (F(0),), ((q,),))
            self.assertEqual(plan.restore([exact]), (exact**2,))
        with self.subTest(method="within"):
            self.assertTrue(contrast.Certificate(q, F(0), ()).within(2 * exact))
        with self.subTest(method="draws"):
            m = conditional.Moments((F(0), F(0)), (q, q))
            self.assertEqual(m.draws(exact), (2**32, 2**32))
        with self.subTest(method="worst_risk"):
            report = inspection.Report((), (), (F(0), q))
            self.assertEqual(report.worst_risk, exact)
        with self.subTest(method="expected_cost"):
            e = repeat.Evaluation(F(0), F(0), F(0), F(0), ((q, F(0), F(0)),))
            self.assertEqual(e.expected_cost([(1, exact, exact)]), exact**2 / 3)

    def test_large_square_and_power(self):
        self.assertEqual(distance.enclose([[supplied(2**32)]]), (2**32, 2**32))
        half = supplied(1, 2)
        self.assertEqual(window.from_interval(1, 64, half, half, 1), (F(1, 2**64), 1))

    def test_order_before_arithmetic(self):
        a, b = supplied(2**32-1, 2**32), supplied(2**32, 2**32+1)
        with self.assertRaises(ValueError):
            window.from_interval(1, 1, F(1, 2), b, a)
        with self.assertRaises(ValueError):
            tilt.assess([(b, a)] * 4)
        risk = group_risk.audit(2, 2, 0, 1, (group_risk.Plan(1, (1,), (1,)),))
        with self.assertRaises(ValueError):
            risk.bounds(b, a)
        self.assertEqual(growth.invariant_rate(2, 1, supplied(1, 2), 1, 1), 1)

    def test_same_answers_as_builtin_integers(self):
        plan = retention.plan([(2**32,)], 1)
        cases = {
            "avoidance": lambda q: avoidance.bounds([q], q, 4),
            "budget": lambda q: budget.symmetric_floor(q, q),
            "conditional": lambda q: conditional.moments([[(q, 1), (1, 1)]], degree=4).draws(q),
            "group_risk": lambda q: group_risk.audit(
                2, 2, 0, 2, (group_risk.Plan(1, (1, 1), (q, q)),)).loss(q),
            "inspection": lambda q: inspection.severe_floor(1, 2**64, q),
            "judge": lambda q: judge.audit(
                judge.Run(key, {0: q, 1: 1}, {q: 1}, {1: 1}) for key in ("a", "b")),
            "pairing": lambda q: pairing.capture([[[q, 0], [0, 1]]], [0, 1]),
            "pooling": lambda q: pooling.excess([q, 1], q, q),
            "prefix": lambda q: prefix.bound(10, 1, [1, q, 0]),
            "profile_box": lambda q: profile_box.minimize_fractional([(q, 1), (1, 1)], q),
            "refresh": lambda q: refresh.audit([[q, 0], [0, q]], [[q, 0], [0, q]], q),
            "repeat": lambda q: repeat.evaluate(
                [(q, 1, 0)], [(0, q, 1)], 1).expected_cost([(q, 1, 1)]),
            "estimate": lambda q: plan.estimate({0: q}),
            "bounds": lambda q: plan.bounds({0: q}),
            "tilt": lambda q: tilt.verify_square([(1, 1)] * 4, (q, q)),
            "window": lambda q: window.from_independent_runs(1, 3, q, starts=6, misses=2, alpha=q),
        }
        for name, check in cases.items():
            with self.subTest(name=name):
                self.assertEqual(check(supplied(1, 2)), check(F(1, 2)))
