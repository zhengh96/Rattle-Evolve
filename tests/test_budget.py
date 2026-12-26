"""Exact synthetic populations for simultaneous importance-weight budgets."""
from fractions import Fraction as Q
import unittest

from rattle_evolve.budget import assess, symmetric_floor


def population(*atoms):
    mass = sum(w for x, w in atoms)

    def moment(k):
        return sum(w * Q(x)**k for x, w in atoms) / mass

    z = moment(4)
    row = (moment(1), moment(2), moment(3)/z, moment(2)/z)
    return row, moment(8)/z**2, z * moment(-4)


class BudgetTests(unittest.TestCase):
    def check_pair(self, row, forward, reverse, expected):
        for args in ((row, forward, reverse), (row[2:] + row[:2], reverse, forward)):
            with self.subTest(args=args):
                result = assess(*args)
                self.assertIs(result.feasible, expected)
                self.assertIsInstance(result.reason, str)

    def test_constant_and_incompatible_reports(self):
        row = [3, 9, Q(1, 3), Q(1, 9)]
        self.check_pair(row, 1, 1, True)
        self.check_pair(row, 1 - Q(1, 2**160), 2, False)
        for bad in ((3, 9, 1, 1), (Q(1, 2), Q(1, 2)) * 2,
                    (Q(3, 5), Q(2, 5)) * 2):
            self.check_pair(bad, 10**40, 10**40, False)

    def test_sharp_symmetric_floor(self):
        self.assertEqual(symmetric_floor(9, Q(1, 9)), 1)
        row, f, r = population((Q(1, 2), 16), (2, 1))
        self.assertEqual(f, r)
        self.assertEqual(symmetric_floor(row[1], row[3]), f)
        self.assertEqual(symmetric_floor(1, Q(1, 2**160)), 4 * 2**160 - 3)
        self.check_pair(row, f, r, True)
        self.check_pair(row, f - Q(1, 2**160), 2*r, False)

    def test_three_site_frontier(self):
        # At three nodes the degree-five Hermite interpolants of x^8 and
        # x^-4 lie below their targets (positive sixth derivatives). Their
        # fifth coefficients have opposite signs, so a positive combination
        # cancels degree five and is fixed by the reports through degree four.
        row, f, r = population((Q(2, 3), 2), (1, 3), (Q(5, 2), 7))
        eps = Q(1, 2**160)
        self.check_pair(row, f, r, True)
        self.check_pair(row, f + eps, r, True)
        self.check_pair(row, f - eps, r, False)
        self.check_pair(row, f, r - eps, False)

    def test_individually_possible_but_no_common_pair(self):
        # A fifth finite difference annihilates all reported moments.
        row, f, r = population((1, 1), (3, 10), (5, 5))
        other, g, s = population((2, 5), (4, 10), (6, 1))
        self.assertEqual(row, other)
        self.assertLess(f, g)
        self.assertLess(s, r)
        self.check_pair(row, f, r, True)
        self.check_pair(row, g, s, True)
        self.check_pair(row, f, s, False)
        self.check_pair(row, (f + g)/2, (r + s)/2, True)  # six-site mixture

    def test_unattained_limit(self):
        row, _, _ = population((Q(2, 3), 81), (1, 28), (Q(3, 2), 16))
        # At zero node product the degree-three recurrence loses its last
        # term. This limit is strictly below every attainable forward cost.
        m2, m3 = row[1], row[2]  # Z = 1
        for _ in range(5):
            m2, m3 = m3, Q(1325, 618)*m3 - Q(316, 309)*m2
        self.assertEqual(assess(row, m3, 10**80).reason, "limit")
        self.check_pair(row, m3, 10**80, False)
        self.check_pair(row, m3 + Q(1, 10**8), 10**80, True)

    def test_input(self):
        for bad in (True, 1.0, "1", 0, Q(-1, 2), None):
            for i in range(6):
                values = [1] * 6
                values[i] = bad
                with self.assertRaises(ValueError):
                    assess(values[:4], *values[4:])
            for args in ((1, bad), (bad, 1)):
                with self.assertRaises(ValueError):
                    symmetric_floor(*args)
        for bad in (None, (1,)*3, (1,)*5, ((1, 1),)*4):
            with self.assertRaises(ValueError):
                assess(bad, 1, 1)
        with self.assertRaises(ValueError):
            symmetric_floor(1, 1 + Q(1, 2**160))
