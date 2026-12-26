"""Compare the posterior calculation with direct propagation of two initial laws."""

from fractions import Fraction as Q
from itertools import product
from unittest import TestCase

from rattle_evolve.refresh import audit


def normalized(rows):
    return tuple(tuple(Q(x, sum(map(sum, rows))) for x in row) for row in rows)


def swap(rows):
    order = [1, 0, *range(2, len(rows))]
    return [[rows[i][j] for j in order] for i in order]


def difference(a, b, p, lag):
    mu, nu = list(map(sum, a)), list(map(sum, b))
    posterior = [p * v / ((1 - p) * u + p * v) for u, v in zip(mu, nu, strict=True)]
    outcomes = []
    for initial in (mu, nu):
        dist = initial
        for _ in range(lag):
            ones = [mass * q for mass, q in zip(dist, posterior, strict=True)]
            zeros = [mass - one for mass, one in zip(dist, ones, strict=True)]
            dist = [
                sum(
                    zeros[i] * a[i][j] / mu[i] + ones[i] * b[i][j] / nu[i]
                    for i in range(len(a))
                )
                for j in range(len(a))
            ]
        outcomes.append(sum(ones))
    return outcomes[1] - outcomes[0]


class Refresh(TestCase):
    def test_rebound(self):
        a = normalized([[3, 2, 7], [2, 1, 1], [7, 1, 8]])
        b = swap(a)
        result = audit(a, b, Q(1, 4))
        self.assertIsNone(result.two_failure)
        self.assertIsNotNone(result.three_failure)
        self.assertEqual(result.correlations[1], 0)
        self.assertGreater(result.correlations[2], 0)
        self.assertEqual(audit(a, b, Q(1, 2)).correlations[2], 0)
        self.assertGreater(difference(a, b, result.three_failure, 3), 0)

    def test_one_prior_only(self):
        a = normalized([[5, 3], [3, 1]])
        b = swap(a)
        result = audit(a, b, Q(1, 2))
        self.assertEqual(result.correlations[1:], (0, 0))
        self.assertIsNotNone(result.two_failure)
        self.assertNotEqual(difference(a, b, result.two_failure, 2), 0)

    def test_third_lag_reset(self):
        a = normalized([[0, 0, 3], [0, 0, 1], [3, 1, 0]])
        b = swap(a)
        result = audit(a, b, Q(1, 9))
        self.assertGreater(result.correlations[0], 0)
        self.assertEqual((result.two_failure, result.three_failure), (None, None))
        for lag in range(2, 8):
            self.assertEqual(difference(a, b, Q(1, 9), lag), 0)

    def test_equal_ratio_states(self):
        a = normalized([[2, 0, 0], [0, 2, 0], [0, 0, 1]])
        b = normalized([[1, 0, 0], [0, 1, 0], [0, 0, 3]])
        result = audit(a, b, Q(3, 7))
        self.assertTrue(result.two_failure and result.three_failure)
        self.assertEqual(len(set(result.correlations)), 1)
        self.assertEqual(audit(a, a, Q(1, 2)).correlations, (0, 0, 0))
        self.assertIsNone(audit([[1]], [[1]], Q(1, 2)).three_failure)

    def test_complete_small_chains(self):
        flows = [
            normalized([[x, y], [y, z]])
            for x, y, z in product(range(3), repeat=3)
            if x + y and y + z
        ]
        for a, b in product(flows, repeat=2):
            p = Q(2, 7)
            result = audit(a, b, p)
            for lag in (1, 2, 3):
                self.assertEqual(result.correlations[lag - 1], difference(a, b, p, lag))
            for lag, bad in [(2, result.two_failure), (3, result.three_failure)]:
                if bad is not None:
                    self.assertNotEqual(difference(a, b, bad, lag), 0)
                else:
                    for i in range(1, 7):
                        self.assertEqual(difference(a, b, Q(i, 7), lag), 0)

    def test_input(self):
        good = normalized([[3, 1], [1, 3]])
        for bad in [
            [],
            [[1]],
            [[1, 0], [0, 0]],
            [[1, 0], [0, 1]],
            [[1], [1, 0]],
            [[0, 1], [0, 0]],
            [[1, -1], [-1, 2]],
        ]:
            with self.assertRaises(ValueError):
                audit(bad, good, Q(1, 3))
        for bad in [0, 1, -1, Q(3, 2)]:
            with self.assertRaises(ValueError):
                audit(good, good, bad)
        for bad in [False, 0.5, "1/2"]:
            with self.assertRaises(TypeError):
                audit(good, good, bad)
            with self.assertRaises(TypeError):
                audit(good, [[bad]], Q(1, 2))
