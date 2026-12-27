"""Independently invert the miss curve on small instances."""
from fractions import Fraction as F
from math import comb
import unittest

from rattle_evolve.recheck import minimum_checks


def reference(up, down, error):
    choices = {F(0), F(1)}
    curves = []
    for sign, groups in enumerate((up, down)):
        for ids, k in groups:
            n = len(ids)
            h = [F(comb(n-c, k), comb(n, k)) for c in range(n+1)]
            curves.append((sign, h))
            for value in h:
                if value and value >= error:
                    choices.add(1-error/value if sign else error/value)

    def cost(q, h):
        if q <= error:
            return F(0)
        j = next(i for i, value in enumerate(h) if q*value <= error)
        return (j-1)*q + (q*h[j-1]-error)/(h[j-1]-h[j])

    return min(sum(cost(1-p if sign else p, h) for sign, h in curves) for p in choices)


class Recheck(unittest.TestCase):
    def test_fraction_components_use_unbounded_arithmetic(self):
        class Limited(int):
            @property
            def numerator(self):
                return self

            @property
            def denominator(self):
                return Limited(1)

            def __floordiv__(self, other):
                return Limited(int(self) // int(other))

            def __mul__(self, other):
                value = int(self) * int(other)
                if abs(value) >= 2**63:
                    raise OverflowError("fixed-width multiplication")
                return Limited(value)

            __rmul__ = __mul__

        prob = F(Limited(1), Limited(20))
        groups = [(range(114), 14)]
        self.assertEqual(minimum_checks(groups, groups, error=prob),
                         F(587769372790607, 36075767736100))

    def test_single_record_can_change_the_decision(self):
        groups = [(range(20), 1)]
        self.assertEqual(minimum_checks(groups, groups), 18)
        self.assertEqual(minimum_checks(groups, groups, error=F(1, 3)), F(20, 3))

    def test_all_rows_must_change(self):
        group = [(range(10), 10)]
        self.assertEqual(minimum_checks(group, group), F(9, 10))

    def test_all_small_pairs_and_nonuniform_strata(self):
        for n in range(1, 9):
            for k in range(1, n+1):
                up = [(range(n), k), ([n, n+3], 2)]
                down = [(range(0, n+2), n+1-k)]
                for error in (F(0), F(1, 20), F(1, 7), F(1, 2), F(1)):
                    result = minimum_checks(up, down, error=error)
                    self.assertIsInstance(result, F)
                    self.assertEqual(result, reference(up, down, error))
                    self.assertEqual(result, minimum_checks(down, up, error=error))

    def test_uninformative(self):
        self.assertEqual(minimum_checks([], [(range(20), 1)]), 0)
        self.assertEqual(minimum_checks([], []), 0)

    def test_never_bill_a_shared_row_twice(self):
        for invalid in ([([3, 3], 1)], [([3, 4], 2), ([4], 1)]):
            with self.assertRaises(ValueError):
                minimum_checks(invalid, [])
            with self.assertRaises(ValueError):
                minimum_checks([], invalid)
        self.assertEqual(minimum_checks([([3], 1)], [([3], 1)]), F(9, 10))

    def test_malformed_inputs(self):
        for error in (0.05, False, -1, F(1001, 1000)):
            with self.assertRaises((ValueError, TypeError)):
                minimum_checks([], [], error=error)
        for group in (([0], 0), ([], 1), ([2], 2), ([4], True),
                      ([False], 1), ([-1], 1), ([2.5], 1), ([0], 1.0)):
            with self.assertRaises((ValueError, TypeError)):
                minimum_checks([group], [])
