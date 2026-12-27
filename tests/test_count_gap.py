"""Compare inverse bounds with independent forward enumeration."""
from itertools import accumulate, product
import unittest

from rattle_evolve.count_gap import Conflict, bounds


class CountGap(unittest.TestCase):
    def test_joint_displays(self):
        sample = [1, 1, None, 0, 0]
        ticks = [1, 1, None, 1, 0]
        self.assertEqual(bounds(sample, ticks, scale=1, rule="floor"), (2, 2))
        self.assertEqual(bounds(sample, ticks, scale=1, rule="one_tick"), (0, 3))
        self.assertEqual(bounds(sample[:-1], ticks[:-1], scale=1, rule="floor"), (2, 5))

    def test_prior_window(self):
        # Ignoring a display must leave its observation in the running sum.
        self.assertEqual(bounds([3, 1, None, 2], [None, 20, None, 15],
                                scale=10, rule="floor"), (0, 0))
        with self.assertRaisesRegex(Conflict, "step 2"):
            bounds([3, 1, None, 2], [None, 19, None, 15], scale=10, rule="floor")

    def test_enumerate(self):
        # At most 4 observations, last tick <= 2, scale >= 1. Even one_tick
        # permits at most 12 for the entire sum.
        for gap, known, shown, scale, rule in product(
            [1, 2], product(range(3), repeat=3), product(range(3), repeat=3),
            (1, 2, 7), ("floor", "one_tick")
        ):
            values, ticks = list(known), list(shown)
            values.insert(gap, None)
            ticks.insert(gap, None)
            possible = []
            for x in range(13):
                seq = values.copy()
                seq[gap] = x
                for t, (s, m) in enumerate(zip(accumulate(seq), ticks), 1):
                    if m is None:
                        continue
                    ok = scale*s//t == m if rule == "floor" else abs(scale*s - t*m) <= t
                    if not ok:
                        break
                else:
                    possible.append(x)
            if possible:
                lo, hi = bounds(values, ticks, scale=scale, rule=rule)
                self.assertEqual(list(range(lo, hi+1)), possible)
            else:
                with self.assertRaises(Conflict):
                    bounds(values, ticks, scale=scale, rule=rule)

    def test_reject_bad_inputs(self):
        for v, t in [
            ([], []), ([1, None, 1], [1, None]), ([1, 1, 1], [1, None, 1]),
            ([1, None, None, 1], [1, None, None, 1]), ([1, None], [1, None]),
            ([None, 0], [None, 0]), ([0, None, 0], [None, None, 0]),
            ([1, None, 1], [1, 1, 1]), ([1, None, 1], [1, None, None]),
            ([1, None, 1, 1], [1, None, None, 1]),
            ([1, None, True], [1, None, 1]), ([0.0, None, 0], [0, None, 0]),
            ([1, None, 1], [1, None, -1]), ([-1, None, 1], [1, None, 1]),
        ]:
            with self.assertRaises(ValueError):
                bounds(v, t, scale=1, rule="floor")
        for scale, rule in [(0, "floor"), (True, "floor"), (1, "round"), (1.0, "floor")]:
            with self.assertRaises(ValueError):
                bounds([0, None, 0], [0, None, 0], scale=scale, rule=rule)

    def test_big_integers(self):
        high = 10**150
        self.assertEqual(bounds([high, None, 1], [3*high, None, high+2],
                                scale=3, rule="floor"), (1, 1))
