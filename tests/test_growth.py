from fractions import Fraction as Q
import unittest

from rattle_evolve.growth import bounds, invariant_rate, periodic_rate


class PowerGrowth(unittest.TestCase):
    def test_asymptotic_boundary(self):
        half = Q(1, 2)
        self.assertEqual(invariant_rate(2, half, half, 1, 1), 1)
        self.assertIsNone(periodic_rate(2, half, 1, (1,)))
        self.assertEqual(bounds(2, half, 100), (Q(99, 100), 1))
        self.assertIsNone(invariant_rate(2, half - Q(1, 2**200), half, 1, 1))
        for n in (2, 3, 53, 200):
            delta = Q(1, 2**n)
            self.assertEqual(invariant_rate(2, half - delta, 1 - delta, 1, n),
                             Q(n - 1, n))

    def test_return_requires_the_whole_interval(self):
        self.assertEqual(invariant_rate(3, Q(1, 2), Q(3, 4), 1, 2), Q(1, 2))
        self.assertIsNone(invariant_rate(3, Q(1, 2), Q(3, 4), 1, 1))
        self.assertIsNone(invariant_rate(3, Q(1, 2), Q(1, 3), 1, 2))
        self.assertEqual(invariant_rate(2, 1, Q(1, 2), 1, 1), 1)
        for low, high, n in [(0, 1, 3), (1, 1, 2), (Q(1, 2), 2, 2),
                             (Q(1, 2), 1, 0), (0.5, 1, 2)]:
            with self.assertRaises(ValueError):
                invariant_rate(2, 1, low, high, n)

    def test_tie_and_neighbours(self):
        self.assertEqual(bounds(2, 1, 12), (1, 1))
        epsilon = Q(1, 2**200)
        self.assertEqual(bounds(2, 1 + epsilon, 1), (1, 2))
        self.assertEqual(bounds(2, 1 - epsilon, 1), (0, 1))

    def test_non_trivial_cycles(self):
        # Independent trajectories close after two or three updates.
        self.assertEqual(periodic_rate(3, Q(1, 2), 1, (1, 0)), Q(1, 2))
        self.assertEqual(periodic_rate(4, Q(1, 3), 1, (1, 0, 0)), Q(1, 3))
        self.assertEqual(periodic_rate(Q(3, 2), 2, Q(16, 19), (3,)), 3)
        self.assertIsNone(periodic_rate(3, Q(1, 2), 1, (1,)))
        self.assertIsNone(periodic_rate(3, Q(1, 2), 1, (0, 1)))
        self.assertIsNone(periodic_rate(2, 1, 1, (10**12,)))

    def test_encloses_independent_exact_cycles(self):
        for b, gain, rate in [(5, Q(1, 4), Q(1, 4)), (3, 8, 2), (2, 3, 2),
                              (Q(3, 2), 2, 3)]:
            for n in (1, 2, 13, 50):
                low, high = bounds(b, gain, n)
                self.assertTrue(low <= rate <= high)
                self.assertLessEqual(high-low, Q(1, n))

    def test_invalid_inputs(self):
        for args in [(1, 2, 2), (2, 0, 4), (2, 1, True), (2, 1., 1), (2, 1, 0)]:
            with self.assertRaises(ValueError):
                bounds(*args)
        for x, word in [(Q(1, 2), (1,)), (2, (1,)), (1, (True,)), (1, (-1,)), (1, ())]:
            with self.assertRaises(ValueError):
                periodic_rate(2, 1, x, word)
