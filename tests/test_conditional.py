"""Independent real-variable oracles for the random log-root certificate."""
from fractions import Fraction as Q
from itertools import product
from math import prod
from unittest import TestCase

from rattle_evolve.conditional import moments


def exhaustive(rows):
    weight = prod(sum(w for c, w in row) for row in rows)
    mean = second = 0
    for draw in product(*rows):
        costs, weights = zip(*draw)
        probability = Q(prod(weights), weight)
        a, b = Q(min(costs)), Q(max(costs))
        # Inputs in these small tests have 1/3 <= c <= 3.
        for _ in range(90):
            x = (a+b)/2
            if sum((x-c)/(x+c) for c in costs) < 0:
                a = x
            else:
                b = x
        u = (a-1)/(a+1)
        value = 2*sum(u**j/j for j in range(1, 96, 2))
        mean += probability * value
        second += probability * value**2
    # |log derivative| <= 3 on the input range. The root bracket is
    # shorter than 3*2^-90, and the omitted log series is below 2^-95.
    # Both second moment and mean square have error < 10^-24 here.
    return mean, second-mean**2


class Conditional(TestCase):
    def test_direct_enumeration(self):
        rows = [[(Q(2,3), 7), (2, 5)], [(Q(3,5), 11), (Q(4,3), 1)],
                [(1, 1), (Q(5,4), 2), (Q(1,2), 1)]]
        m, v = exhaustive(rows)
        result = moments(rows, degree=23)
        for (lo, hi), reference in ((result.mean, m), (result.variance, v)):
            self.assertLessEqual(lo, reference - Q(1,10**24))
            self.assertGreaterEqual(hi, reference + Q(1,10**24))
            self.assertLess(hi-lo, Q(1, 10**9))

    def test_reciprocal_and_weight_scale(self):
        rows = [[(1,1), (2,2)], [(Q(2,3), 1)]]
        inv = [[(1/Q(c), 7*w) for c,w in row] for row in reversed(rows)]
        a, b = moments(rows, degree=13), moments(inv, degree=13)
        self.assertEqual(a.mean, (-b.mean[1], -b.mean[0]))
        self.assertEqual(a.variance, b.variance)

    def test_one_row_redraw(self):
        # log root is equally likely to be either sign of log 2.
        state = moments([[(Q(1,2),1), (2,1)]], degree=21)
        self.assertLessEqual(state.mean[0], 0)
        self.assertGreaterEqual(state.mean[1], 0)
        self.assertEqual(state.draws(Q(1,10)), (49,49))
        coarse = moments([[(Q(1,100),1), (100,1)]], degree=6)
        lo, hi = coarse.draws(Q(1,10))
        self.assertLess(lo, hi)

    def test_deterministic(self):
        a = moments([[(1,1)], [(1,2)]], degree=2)
        self.assertEqual(a.mean, (0,0))
        self.assertEqual(a.variance, (0,0))
        b = moments([[(3,2), (3,4)], [(1,1)]], degree=4)
        self.assertEqual(b.draws(Q(1,10**30)), (1,1))

    def test_rare_extremes(self):
        # Worst-case radius 49/51 alone is too weak here. Both the
        # realized maximum and the paired maximum must be weighted.
        n = 10**12
        stats = moments([[(1, n-1), (50, 1)]], degree=12)
        self.assertLess(stats.variance[1], Q(1, 10**8))
        # 3 < log(50) < 4. The actual positive variance must be covered.
        self.assertGreaterEqual(stats.variance[1], Q(9*(n-1), n*n))
        self.assertLessEqual(stats.variance[0], Q(16*(n-1), n*n))
        self.assertLess(stats.mean[1]-stats.mean[0], Q(1, 10**8))

    def test_duplicate_outcomes_are_not_duplicate_mass(self):
        rows = [[(Q(4,3), 3), (1, 2)], [(1, 1), (Q(5,4), 4)]]
        split = [[(Q(4,3), 1), (1, 2), (Q(4,3), 2)], rows[1]]
        self.assertEqual(moments(rows, degree=10), moments(split, degree=10))

    def test_equal_odds_example(self):
        # With two rows the log root is the average of their log costs.
        # Giving each row its own draw halves the one-row variance.
        row = [(Q(1,2), 1), (2, 1)]
        self.assertEqual(moments([row,row], degree=20).draws(Q(1,10)), (25,25))

    def test_invalid(self):
        for rows in ([], [[]], [[(1,0)]], [[(-1,2)]], [[(1.0, 1)]],
                     [[(True, 1)]], [[(1, False)]], [[{1, 2}]], [[(1,2,3)]]):
            with self.assertRaises(ValueError):
                moments(rows, degree=6)
        for d in (True, 1, 2.5):
            with self.assertRaises(ValueError):
                moments([[(1,1)]], degree=d)
        for tol in (0, -2, True, 0.2):
            with self.assertRaises(ValueError):
                moments([[(1,1)]], degree=4).draws(tol)
