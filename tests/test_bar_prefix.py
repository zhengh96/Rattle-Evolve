"""Check signs independently of the complete-sample exponential routine."""
from decimal import Decimal, localcontext
from fractions import Fraction as Q
from itertools import product
from unittest import TestCase

from rattle_evolve.bar import prefix_residual, residual


class PrefixTests(TestCase):
    def test_only_a_prefix(self):
        a = prefix_residual([4]*3, [-4]*3, 1, final=(4, 4))
        b = prefix_residual([-4]*3, [4]*3, -1, final=(4, 4))
        self.assertLess(a.upper, 0)
        self.assertGreater(b.lower, 0)
        self.assertEqual(a.scale, 0)
        self.assertEqual(b.lower, -a.upper)

    def test_observed_sign_alone_is_unsafe(self):
        f, r = [10]*2, [11]*2
        scaled = residual(f, r, 0)
        self.assertGreater(scaled.scale, 0)
        self.assertGreater(scaled.lower, 1)
        bound = prefix_residual(f, r, 0, final=(3, 3))
        self.assertLess(bound.lower, 0)
        self.assertGreater(bound.upper, 0)
        self.assertLess(residual(f+[20], r+[-20], 0).upper, 0)

    def test_final_ratio_and_empty_rows(self):
        self.assertEqual(prefix_residual([], [], 0, final=(2, 1)), (-1, 2, 0))
        self.assertEqual(prefix_residual([0], [], 0, final=(2, 1)),
                         (Q(-2, 3), Q(4, 3), 0))
        self.assertEqual(prefix_residual([0], [0], 0, final=(2, 1)),
                         (Q(-1, 3), Q(2, 3), 0))
        self.assertEqual(prefix_residual([0], [0], 0, final=(1, 1)), (0, 0, 0))

    def test_outer_limits(self):
        with localcontext() as ctx:
            ctx.prec = 80
            for nf, nr, missing_f, missing_r in product((2, 3), (2, 3), range(3), range(3)):
                f = [-2, 1, 1][:nf-missing_f]
                r = [3, -4, 0][:nr-missing_r]
                t = Decimal(nf)/nr
                known = sum(1/(1+t*(Decimal(w)-1).exp()) for w in f)
                known -= sum(1/(1+(Decimal(w)+1).exp()/t) for w in r)
                low, high, scale = prefix_residual(iter(f), iter(r), 1, final=(nf, nr))
                self.assertEqual(scale, 0)
                self.assertLessEqual(low, Q(known)-missing_r+Q(1,10**65))
                self.assertGreaterEqual(high, Q(known)+missing_f-Q(1,10**65))
                self.assertLess(high-low-missing_f-missing_r, Q(1,10**22))

    def test_contract(self):
        for final in ((0, 1), (1, False), (1, 1.0), (1,), [1, 1], (1, 1, 1), None):
            with self.assertRaises((TypeError, ValueError)):
                prefix_residual([], [], 0, final=final)
        for f, r in (([0, 0], []), ([], [0, 0]), ({1}, []), ([], {}), ("", []),
                     ([], [0.5]), (b"", []), ([True], [])):
            with self.assertRaises((TypeError, ValueError)):
                prefix_residual(f, r, 0, final=(1, 1))
        with self.assertRaises(ValueError):
            prefix_residual([], [], 0, final=(1, 1), bits=0)
