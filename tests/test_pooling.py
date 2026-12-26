from fractions import Fraction as F
from itertools import product
import unittest

from rattle_evolve.pooling import excess, paired_excess


def direct_loss_change(raw, pooled):
    """Rebuild the untouched target separately for every held-out prediction."""
    changes = []
    for i, prediction in enumerate(pooled):
        others = raw[:i] + raw[i + 1:]
        target = sum(others, F()) / len(others)
        changes.append((prediction - target)**2 - (raw[i] - target)**2)
    return sum(changes, F()) / len(changes)


class TestPooling(unittest.TestCase):
    def test_correlated_repeats_reverse_the_future_risk_comparison(self):
        # Two fair signs with covariance 3/4. Compare with a fresh fair sign.
        weight = F(3, 4)
        replay = independent = F()
        for x, y in product((-1, 1), repeat=2):
            probability = F(7 if x == y else 1, 16)
            replay += probability * excess([x, y], 0, weight)
            for fresh in (-1, 1):
                shifted = (1 - weight) * x
                independent += probability * ((shifted - fresh)**2 - (x - fresh)**2) / 2
        self.assertEqual((replay, independent), (F(3, 16), F(-15, 16)))
        self.assertEqual(replay - independent, 2 * weight * F(3, 4))

    def test_scalar_against_direct_enumeration(self):
        h = F(2, 7)
        for xs in product((-2, F(-1, 3), 1), repeat=3):
            for a in (0, F(3, 5), 1):
                with self.subTest(xs=xs, a=a):
                    pooled = [(1 - a)*x + a*h for x in xs]
                    actual = excess(iter(xs), h, a)
                    self.assertIs(type(actual), F)
                    self.assertEqual(actual, direct_loss_change(xs, pooled))

    def test_two_observations_below_float_resolution(self):
        delta = F(1, 2**80)
        self.assertEqual(excess([1, 1 + delta], 1, 1), -delta**2 / 2)
        self.assertEqual(excess([1 + delta]*2, 1, 1), delta**2)

    def test_paired_against_direct_enumeration(self):
        rows = [(1, -2), [F(1, 3), 1], (1, -2), [-3, F(4, 5)]]
        h, k = F(1, 7), F(3, 8)
        raw = [x - y for x, y in rows]
        for a, b in product((0, F(1, 3), F(2, 5), 1), repeat=2):
            with self.subTest(a=a, b=b):
                pooled = [((1 - a)*x + a*h) - ((1 - b)*y + b*k) for x, y in rows]
                actual = paired_excess(iter(rows), [h, k], (a, b))
                self.assertIs(type(actual), F)
                self.assertEqual(actual, direct_loss_change(raw, pooled))

    def test_pairing_can_reverse_the_sign_with_identical_marginals(self):
        aligned = [(-1, -1), (1, 1)]
        crossed = [(-1, 1), (1, -1)]
        self.assertEqual(paired_excess(aligned, (1, 0), [1, 1]), 1)
        self.assertEqual(paired_excess(crossed, (1, 0), [1, 1]), -11)

    def test_unequal_weights_cannot_pool_the_contrast_alone(self):
        rows = [(-1, -1), (1, 1)]
        self.assertEqual(paired_excess(rows, (0, 0), (1, 0)), 1)
        self.assertEqual(excess([0, 0], 0, 1), 0)

    def test_minimum_sample_and_pair_lengths(self):
        for n in (0, 1):
            with self.assertRaises(ValueError):
                excess(iter([1]*n), 0, 0)
            with self.assertRaises(ValueError):
                paired_excess(iter([(0, 0)]*n), (0, 0), (0, 0))
        p = (0, 1)
        for bad in ([], (1,), [0, 1, 2]):
            for args in (([p, bad], p, p), ([p, p], bad, p), ([p, p], p, bad)):
                with self.subTest(args=args), self.assertRaises(ValueError):
                    paired_excess(*args)

    def test_weight_domain(self):
        for bad in (-1, 1 + F(1, 2**80)):
            with self.assertRaises(ValueError):
                excess([0, 1], 0, bad)
            for weights in ((bad, 0), (1, bad)):
                with self.assertRaises(ValueError):
                    paired_excess([(0, 1), (1, 0)], (0, 0), weights)

    def test_exact_types_in_all_inputs(self):
        class Integer(int):
            pass

        p = (0, 1)
        for bad in (True, 0.5, "1", Integer(1)):
            for args in (([1, bad], 0, 0), ([1, 2], bad, 0), ([1, 2], 0, bad)):
                with self.subTest(args=args), self.assertRaises(TypeError):
                    excess(*args)
            for q in ((bad, 1), (0, bad)):
                for args in (([p, q], p, p), ([p, p], q, p), ([p, p], p, q)):
                    with self.subTest(args=args), self.assertRaises(TypeError):
                        paired_excess(*args)
        for q in (0, {0, 1}, iter(p)):
            with self.assertRaises(TypeError):
                paired_excess([p, q], p, p)
