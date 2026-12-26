"""Synthetic checks with exact witnesses and nonattained limiting cases."""
from fractions import Fraction as Q
from itertools import product
import unittest

from rattle_evolve.tilt import assess, verify_square


def given(*values):
    return tuple((v, v) for v in values)


class TiltTests(unittest.TestCase):
    def test_refutation(self):
        interval = ((Q(3, 5), Q(5, 8)), (Q(2, 5), Q(9, 20))) * 2
        claim = assess(interval)
        self.assertEqual(claim.reason, "gram")
        self.assertTrue(verify_square(interval, claim.square))
        self.assertFalse(verify_square(interval, (0, 0)))
        self.assertFalse(verify_square(given(1, 1, 1, 1), claim.square))
        self.assertFalse(verify_square(given(1, 1, 1, 1), (1, 0)))  # zero square
        self.assertFalse(verify_square(interval, claim.square, ratio=(2, 3)))
        with self.assertRaises(ValueError):
            verify_square(interval, None)
        with self.assertRaises(ValueError):
            verify_square(interval, (True, 1))
        with self.assertRaises(ValueError):
            verify_square(interval, (1.0, 2))

    def test_ratio_changes_witness_scope(self):
        ranges = ((Q(3, 5),)*2, (Q(2, 5), Q(4, 5)), (Q(3, 5),)*2, (Q(2, 5),)*2)
        self.assertTrue(assess(ranges).feasible)
        bad = assess(ranges, ratio=(1, 1))
        self.assertEqual(bad.reason, "gram")
        self.assertTrue(verify_square(ranges, bad.square, ratio=(1, 1)))
        self.assertFalse(verify_square(ranges, bad.square))

    def test_near_boundary(self):
        # Symmetric two-atom boundary. Here a² = (b + b²)/2.
        # Use b = 1/7 to make a = 2/7 rational.
        a, b = Q(2, 7), Q(1, 7)
        equal = given(a, b) * 2
        self.assertTrue(assess(equal).feasible)
        tighter = given(a + Q(1, 2**240), b) * 2
        claim = assess(tighter)
        self.assertEqual(claim.reason, "gram")
        self.assertTrue(verify_square(tighter, claim.square))
        self.assertFalse(verify_square(equal, claim.square))
        # The ratio strip can also move the upper extremum past equality.
        ranges = ((a, a), (Q(1, 9), b), (a, a), (Q(1, 9), Q(1, 5)))
        eps = Q(1, 2**256)
        self.assertTrue(assess(ranges, ratio=(1, 2)).feasible)
        self.assertTrue(assess(ranges, ratio=(1-eps, 2)).feasible)
        shifted = assess(ranges, ratio=(1+eps, 2))
        self.assertEqual(shifted.reason, "gram")
        self.assertTrue(verify_square(ranges, shifted.square, ratio=(1+eps, 2)))

    def test_signed_gap_is_insufficient(self):
        bad = given(Q(3, 5), Q(2, 5)) * 2
        self.assertEqual(assess(bad).reason, "gram")
        self.assertFalse(assess(bad).feasible)
        adjusted = ((Q(3, 5), Q(3, 5)), (Q(2, 5), Q(1, 2))) * 2
        self.assertTrue(assess(adjusted, ratio=(1, 1)).feasible)

    def test_positive_support(self):
        # An atom at zero would permit this list on the closed half-line.
        self.assertEqual(assess(given(Q(1, 3), Q(1, 3), 1, 1)).reason, "spread")
        tied = given(Q(4, 9), Q(4, 9)) * 2
        self.assertEqual(assess(tied).reason, "strict_overlap")
        self.assertFalse(assess(tied).feasible)

    def test_constant_and_ratio(self):
        data = given(3, 9, Q(1, 3), Q(1, 9))
        self.assertEqual(assess(data, ratio=(81, 81)).reason, "constant")
        self.assertFalse(assess(data, ratio=(1, 81 - Q(1, 2**240))).feasible)
        self.assertEqual(assess(data, ratio=(82, 83)).reason, "ratio")

    def test_interior(self):
        ranges = ((Q(1, 3), 2), (1, 1)) * 2
        self.assertTrue(assess(ranges).feasible)
        for corner in product(*ranges):
            self.assertFalse(assess(given(*corner)).feasible)

    def test_exact_atoms_and_reversal(self):
        for m, n in product(range(1, 7), repeat=2):
            atoms = [(Q(1, m), n), (Q(7, 2), m + 1)]
            def avg(power):
                return sum(x**power * w for x, w in atoms) / sum(w for x, w in atoms)
            z = avg(4)
            row = given(avg(1), avg(2), avg(3)/z, avg(2)/z)
            self.assertTrue(assess(row, ratio=(z, z)).feasible)
            self.assertTrue(assess(row[2:] + row[:2], ratio=(1/z, 1/z)).feasible)
            self.assertFalse(assess(row, ratio=(z + Q(1, 2**100), z+1)).feasible)

    def test_input(self):
        for invalid in ((1, 0), (False, 1), (3, 2), (1.0, 2), (1,), (2, 3, 4), "12"):
            with self.assertRaises(ValueError):
                assess((invalid,) + given(1, 1, 1))
            with self.assertRaises(ValueError):
                assess(given(1, 1, 1, 1), ratio=invalid)
        for invalid in (given(1), given(1, 1, 1, 1, 1), None):
            with self.assertRaises(ValueError):
                assess(invalid)
