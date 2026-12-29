"""Input and interpretation checks for pairing before observing outcomes."""
from fractions import Fraction as F
import unittest

from rattle_evolve.paired_variance import plan


class PairingTests(unittest.TestCase):
    def test_shifts_do_not_change_variance(self):
        left = [(F(1,3), 1, 2), (F(2,3), 4, 0)]
        right = [(F(2,3), -3, 0), (F(1,3), -6, 1)]
        out = plan(iter(left), iter(right))
        self.assertEqual(out.independent, 5)
        self.assertEqual(out.residual, 1)
        self.assertEqual(out.mismatch, 0)
        self.assertEqual(out.minimum, 1)
        self.assertEqual(out.pairs, ((0,1,F(1,3)), (1,0,F(2,3))))

    def test_constant_label_keeps_its_noise(self):
        a = [(1, 0, 1)]
        b = [(F(1,2), -1, 0), (F(1,2), 1, 0)]
        self.assertEqual(plan(a,b).minimum, 2)
        self.assertEqual(plan(b,b).minimum, 0)
        self.assertEqual(plan(a,a).minimum, 2)
        self.assertEqual(plan([(1,0,0)],[(1,7,0)]).minimum, 0)

    def test_no_silent_normalization(self):
        for invalid in ([], [(2,0,0)], [(0,1,1),(1,1,0)],
                        [(1,1,-1)], [(-1,0,0),(2,1,0)], [(1,0)], [(1,2,3,4)]):
            with self.subTest(case=invalid), self.assertRaises(ValueError):
                plan([(1,0,0)], invalid)

    def test_rational_input(self):
        for bad in (False, True, 1.0, "0", None, float("nan"), float("inf")):
            with self.subTest(value=bad), self.assertRaises(TypeError):
                plan([(1,bad,0)], [(1,0,0)])

    def test_extreme_scale(self):
        rare = F(1,10**60)
        one = [(rare, 1/rare, 0), (1-rare, 0, 0)]
        out = plan(one,one)
        self.assertEqual(out.minimum, 0)
        self.assertEqual(out.independent, 2*(1/rare-1))
