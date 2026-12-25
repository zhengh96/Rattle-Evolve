from fractions import Fraction as Q
import unittest

from rattle_evolve.growth import bounds, periodic_rate


class PowerGrowth(unittest.TestCase):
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
