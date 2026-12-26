"""A saved subset can also be queried after seeing the draw, with wider limits."""
from fractions import Fraction as F
import unittest

from rattle_evolve.retention import plan


class ObservedSubset(unittest.TestCase):
    def test_order_is_required(self):
        for rows in ({(1,), (2,)}, [{1: 2}], [b"input"]):
            with self.assertRaises(ValueError):
                plan(rows, 1)

    def test_signed_envelopes(self):
        design = plan([(2, -3), (-4, 1), (2, 2)], 1)
        self.assertEqual(design.bounds({0: F(1, 2)}), ((-3, 3), (F(-3, 2), F(3, 2))))
        with self.assertRaises(ValueError):
            design.bounds({0: 0, 1: 1})

    def test_after_selection(self):
        design = plan([(1,)] * 4, 2, max_size=2)
        self.assertEqual(design.worst, 2)
        # Choose h to be the membership indicator of the actual sample.
        for first in (0, 1):
            for second in (2, 3):
                observed = {first: 1, second: 1}
                self.assertEqual(design.bounds(observed), ((2, 4),))
                estimate, = design.estimate(observed)
                self.assertEqual((estimate - 2)**2, 4)

    def test_correlated_group_draws(self):
        design = plan([(1,)] * 4, 2, max_size=2)
        # Fixed labels (1,0,1,0), sampling either both evens or both odds.
        for i in (0, 1):
            estimate, = design.estimate({i: 1-i, i+2: 1-i})
            self.assertEqual((estimate - 2)**2, 2 * design.worst)
