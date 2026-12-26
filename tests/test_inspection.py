"""Check fixed and proposed schedules against all binary orders on small lots."""
from fractions import Fraction as Q
from itertools import product
import unittest

from rattle_evolve.inspection import assess, severe_floor


class Inspection(unittest.TestCase):
    def test_two_looks(self):
        early = (36, 0)
        later = (44, 2)
        last = (53, 53)
        self.assertEqual(assess(55, 2, [early, last]).worst_risk, Q(323, 8745))
        self.assertEqual(assess(55, 2, [later, last]).worst_risk, Q(576, 11713))
        both = assess(55, 2, [early, later, last])
        self.assertEqual(both.risk[5], Q(19442, 386529))
        self.assertGreater(both.worst_risk, Q(1, 20))

    def test_all_orders_and_thresholds(self):
        for n in range(6):
            orders = list(product((0, 1), repeat=n))
            for k in range(n + 1):
                last = n - k
                for cuts in product(*(range(-1, t + 1) for t in range(last))):
                    stops = tuple(enumerate((*cuts, last)))
                    report = assess(n, k, stops)
                    sums = [[0, 0, 0] for _ in range(n + 1)]
                    for order in orders:
                        t = next(t for t, cut in stops if sum(order[:t]) <= cut)
                        row = sums[sum(order)]
                        row[0] += t
                        row[1] += sum(order[t:]) > k
                        row[2] += 1
                    self.assertEqual(report.stops, stops)
                    self.assertEqual(report.checks, tuple(Q(a, c) for a, _, c in sums))
                    self.assertEqual(report.risk, tuple(Q(b, c) for _, b, c in sums))

    def test_synthesis(self):
        for n, k in ((0, 0), (3, 3), (5, 0), (77, 4), (209, 6)):
            report = assess(n, k)
            self.assertEqual(report.stops[-1], (n - k, n - k))
            self.assertEqual(report, assess(n, k, [list(x) for x in report.stops]))
            self.assertLessEqual(report.worst_risk, Q(1, 20))
            self.assertEqual(report.checks[-1], n - k)
        self.assertLess(assess(77, 4).checks[0], 73)

    def test_reject_bad_schedules(self):
        for n, k in [(-1, 0), (3, 4), (513, 1), (1., 0), (1, False)]:
            with self.assertRaises(ValueError):
                assess(n, k)
        for stops in [[], [2], [(1, 0)], [(2, 1)], [(3, 3)], [(2, True)],
                      [(2, 2), (2, 2)], [(1, 2), (2, 2)], [(0, -2), (2, 2)]]:
            with self.assertRaises(ValueError):
                assess(3, 1, stops)

    def test_single_error(self):
        self.assertEqual(severe_floor(7, 51), Q(1109, 20))
        self.assertEqual(severe_floor(0, 21, Q(1, 3)), 14)
        self.assertEqual(severe_floor(3, 0, 0), 3)
        for params in [(True, 0), (0, -1), (0, 1, 1), (0, 1, 0.05), (0, 2, -1)]:
            with self.assertRaises(ValueError):
                severe_floor(*params)
