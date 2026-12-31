"""Check the finite certificate independently on small synthetic work lists."""
from decimal import Decimal, localcontext
from fractions import Fraction as Q
from itertools import product
import unittest

from rattle_evolve import work_cut as wc


class WorkCut(unittest.TestCase):
    def test_kish_changes_decision(self):
        work = [-7, 12, 12, 12, 12]
        spec = dict(radius=1, mean=Q(1, 8), kish=2)
        c = wc.find_cut(work, work, **spec)
        self.assertIsInstance(c, Q)
        self.assertTrue(wc.verify(work, work, c, **spec))
        self.assertFalse(wc.verify(work, work, 50, **spec))
        spec["kish"] = 1
        self.assertIsNone(wc.find_cut(work, work, **spec))
        self.assertFalse(wc.verify(work, work, 0, **spec))

    def test_missing_lower_caps_prevent_a_certificate(self):
        w = [-8, 3, 3, 3]
        args = dict(radius=1, mean=Q(1, 32), kish=2)
        self.assertIsNone(wc.find_cut(w, w, **args))
        for cut in (-10, 0, 10):
            self.assertFalse(wc.verify(w, w, cut, **args))

    def test_sign_and_origin(self):
        args = dict(radius=Q(1, 2), mean=Q(1, 5), kish=1)
        for shift in (0, 10**500):
            f = [shift+7]*3
            r = [-shift-1]*3
            self.assertTrue(wc.verify(f, r, shift+4, **args))
            self.assertIsNotNone(wc.find_cut(f, r, **args))
            self.assertFalse(wc.verify(f, r, shift-4, **args))
        # The second observation uses reverse process work.
        self.assertIsNone(wc.find_cut([6], [-6], **args))
        self.assertIsNotNone(wc.find_cut([6], [6], **args))

    def test_equal_boundary_and_radius(self):
        for n in (1, 5):
            w = [3]*n
            args = dict(radius=3, mean=Q(1, 2), kish=n)
            self.assertIsNone(wc.find_cut(w, w, **args))
            self.assertFalse(wc.verify(w, w, 0, **args))
            args["radius"] = 2
            self.assertTrue(wc.verify(w, w, 0, **args))

    def test_decimal_sigmoid_upper(self):
        with localcontext() as ctx:
            ctx.prec = 100
            for bits in (4, 32, 80):
                for x in (-800, -79, Q(-1, 3), 0, Q(9, 5), 40, 800):
                    cap = wc._cap(Q(x), bits)
                    z = Decimal(x.numerator)/x.denominator
                    actual = 1/(1+(-z).exp())
                    self.assertGreaterEqual(Decimal(cap.numerator)/cap.denominator, actual)
                    self.assertLessEqual(cap, 1)

    def test_no_exclusion_of_discrete_feasible_allocations(self):
        # Enumerate every box on a three-slot grid. A feasible grid point
        # must also be feasible in the relaxation over real allocations.
        for top in product(range(4), repeat=3):
            for xs in product(*(range(i+1) for i in top)):
                if sum(xs) and 2*sum(x*x for x in xs) <= sum(xs)**2:
                    self.assertFalse(wc._fails(list(map(Q, top)), Q(sum(xs)), 2))

    def test_invalid(self):
        args = dict(radius=0, mean=Q(1, 3), kish=2)
        for sample in ([], [1], [1, True], [0, 0.0], {1, 2}, {1: 2}, b"01"):
            with self.assertRaises((ValueError, TypeError)):
                wc.find_cut(sample, [2, 3], **args)
        for key, value in (("mean", 0), ("mean", 2), ("kish", 0), ("kish", 3),
                           ("radius", -1), ("bits", 0), ("steps", False)):
            with self.assertRaises((ValueError, TypeError)):
                wc.find_cut([1, 1], [1, 1], **{**args, key: value})
        with self.assertRaises(TypeError):
            wc.verify([1, 1], [1, 1], 0.1, **args)
