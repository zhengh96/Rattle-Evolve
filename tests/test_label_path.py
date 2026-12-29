from fractions import Fraction as Q
from itertools import product
import unittest

from rattle_evolve.label_path import _score, finite, stationary, reversible, uncertain_bias


class LabelPath(unittest.TestCase):
    def test_all_short_words(self):
        for n in range(2, 7):
            words = list(product((-1, 1), repeat=n))
            switches = [sum(x != y for x, y in zip(w, w[1:])) for w in words]
            scores = [[sum(x*y for x, y in zip(a, b)) for a in words] for b in words]
            optimum = [Q(sum(max(s - k*c for s, c in zip(row, switches))
                              for row in scores), 2**n) for k in range(1, n+1)]
            for k, v in enumerate(optimum, 1):
                self.assertEqual(_score(n, k), v)
            for j in range(11):
                d = Q(j, 10)
                for e in (0, Q(1, 10), Q(1, 2)):
                    expected = max([Q(0), d - Q(1, 2) - e] + [
                        (n*(d-2*e)-v) / (k*(n-1)) for k, v in enumerate(optimum, 1)])
                    self.assertEqual(finite(d, n, epsilon=e), expected)

    def test_repeated_period_has_iid_windows(self):
        # Phase and a global sign produce all eight triples, while X never changes.
        words = set()
        for s in (-1, 1):
            period = [s, s, s, -s]
            for i in range(4):
                words.add(tuple((period*2)[i:i+3]))
        self.assertEqual(len(words), 8)
        self.assertEqual(finite(Q(1, 2), 3), 0)
        self.assertEqual(stationary(Q(1, 2)), Q(1, 12))
        self.assertEqual(reversible(Q(1, 2)), Q(1, 4))

    def test_frontier(self):
        for k in range(200):
            d = Q(2, k+2)
            self.assertEqual(stationary(d), Q(1, (k+1)*(k+2)))
            self.assertLessEqual(finite(d, 32), stationary(d))
        self.assertEqual(finite(1, 2), Q(1, 2))
        self.assertEqual(finite(0, 750), 0)
        self.assertEqual(stationary(0), 0)
        self.assertEqual(stationary(Q(1, 2), epsilon=Q(1, 4)), 0)
        self.assertGreater(finite(Q(1, 2), 750), Q(2, 25))

    def test_reversible_with_two_lags(self):
        self.assertEqual(reversible(1, lag_two_upper=1), Q(1, 2))
        self.assertEqual(reversible(Q(1, 2), lag_two_upper=Q(1, 3)), 0)
        self.assertEqual(reversible(Q(3, 5), lag_two_upper=Q(1, 16)), Q(1, 5))
        self.assertEqual(reversible(Q(4, 5), lag_two_upper=1), Q(3, 10))
        q = reversible(Q(1, 2), lag_two_upper=Q(1, 5))
        self.assertGreaterEqual((Q(1, 2)-2*q)**2, Q(3, 20))
        self.assertLess((Q(1, 2)-2*q)**2-Q(3, 20), Q(1, 10**12))

    def test_finite_maximum_near_constant_solution(self):
        from math import comb
        for n in (25, 32, 63):
            d = Q(comb(n-1, (n-1)//2), 2**(n-1)) + Q(1, 2**(n+4))
            self.assertEqual(finite(d, n), max((n*d - _score(n, k))/(k*(n-1))
                                               for k in range(1, n+1)))

    def test_thinning(self):
        from math import comb
        for n in range(2, 13):
            for a in (Q(0), Q(1, 5), Q(1, 2)):
                keep = 2*a
                for k in range(1, n+1):
                    exact = sum(comb(n, m) * keep**m * (1-keep)**(n-m) * _score(m, k)
                                for m in range(n+1))
                    self.assertLessEqual(exact, n*keep/(k+1) + Q(k+1, 4))
                for i in range(11):
                    d = Q(i, 10)
                    full = max([Q(0), 2*(1-a)*(a+d-1)] + [
                        (n*keep*(d-Q(1, k+1))-Q(k+1, 4))/(k*(n-1)) for k in range(1, n+1)])
                    self.assertEqual(uncertain_bias(d, n, minimum=a), full)
                    self.assertLessEqual(full, finite(d, n))
        self.assertEqual(uncertain_bias(1, 8, minimum=Q(1, 4)), Q(3, 8))
        self.assertGreater(uncertain_bias(Q(1, 2), 750, minimum=Q(1, 4)), 0)
        self.assertEqual(uncertain_bias(Q(1, 2), 3, minimum=Q(1, 2)), 0)
        with self.assertRaises(ValueError):
            uncertain_bias(1, 5, minimum=Q(3, 5))

    def test_inputs(self):
        for bad in (True, -1, 2, 0.2, "1", Q(11, 10)):
            with self.assertRaises(ValueError):
                stationary(bad)
            with self.assertRaises(ValueError):
                reversible(0, lag_two_upper=bad)
        for n in (True, 1, 2.0):
            with self.assertRaises(ValueError):
                finite(0, n)
        with self.assertRaises(ValueError):
            finite(1, 8, epsilon=Q(3, 5))
        with self.assertRaises(ValueError):
            stationary(0, epsilon=-1)
