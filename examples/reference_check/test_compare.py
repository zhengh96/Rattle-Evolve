"""Synthetic exact comparisons. Run with Python 3.12."""
from fractions import Fraction as F
from itertools import combinations, product
from random import Random
import unittest

from compare import Pair, compare


def brute(rows, fixed):
    # Include all integer references in the small synthetic boxes, even interior points.
    ranges = [[fixed[r.key]] if r.key in fixed else range(r.low, r.high + 1)
              for r in rows]
    values = [
        sum(r.weight * (abs(r.left - x) - abs(r.right - x))
            for r, x in zip(rows, xs, strict=True))
        for xs in product(*ranges)
    ]
    mass = sum(r.weight for r in rows)
    return F(min(values), mass), F(max(values), mass)


class Audit(unittest.TestCase):
    def test_one_shared_value(self):
        # Both individual error ranges overlap. The paired difference is constant.
        r = compare([Pair("a", 1, 2, -50, 1)])
        self.assertEqual((r.low, r.high, r.winner, r.certificate), (-1, -1, "left", ()))

    def test_tie_and_smallest_witness(self):
        rows = [Pair("a", 0, 2, 0, 2), Pair("b", 0, 1, 0, 1),
                Pair("c", 0, 1, 0, 1)]
        partial = compare(rows, {"a": 0})
        self.assertEqual((partial.high, partial.winner, partial.certificate), (0, None, None))
        self.assertEqual(compare(rows, dict(a=0, b=0, c=0)).certificate, ("a", "b"))
        self.assertEqual(compare(rows[::-1], dict(a=2, b=1, c=1)).certificate, ("a", "b"))

    def test_fractional_and_exact_tie(self):
        q = F(1, 10**60)
        r = compare([Pair("one", 0, q, 0, q, F(1, 2))], {"one": q})
        self.assertEqual((r.low, r.high, r.winner), (q, q, "right"))
        self.assertIsNone(compare([Pair("a", 0, 0, -1, 1)]).winner)

    def test_bad_inputs(self):
        row = Pair("a", 1, 2, 0, 2)
        for rows, fixed in [([], {}), ([row, row], {}), ([row], {"b": 1}),
                            ([row], {"a": 3}), ([row], {"a": False}),
                            ([Pair("", 0, 0, 0, 0)], {}), ([Pair("b", 1, 1, 2, 1)], {}),
                            ([Pair("b", 1, 1, 0, 1, 0)], {}), ([row], {"a": 1.0}),
                            ([Pair("b", 1, 1, 0, 1, -1)], {})]:
            with self.assertRaises(ValueError):
                compare(rows, fixed)

    def test_exhaustive_small_boxes(self):
        rng = Random(3951)
        for n in range(1, 6):
            for _ in range(18):
                rows = [Pair(str(i), rng.randrange(-3, 4), rng.randrange(-3, 4),
                             -1, 1, rng.randrange(1, 5)) for i in range(n)]
                fixed = {r.key: rng.randrange(-1, 2) for r in rows if rng.randrange(3)}
                result = compare(rows, fixed)
                self.assertEqual((result.low, result.high), brute(rows, fixed))
                if result.high < 0 or result.low > 0:
                    self.assertEqual(result.winner, "left" if result.high < 0 else "right")
                    def sufficient(keys):
                        lo, hi = brute(rows, {k: fixed[k] for k in keys})
                        return hi < 0 if result.high < 0 else lo > 0
                    self.assertTrue(sufficient(result.certificate))
                    for size in range(len(result.certificate)):
                        self.assertFalse(any(map(sufficient, combinations(fixed, size))))
                else:
                    self.assertIsNone(result.winner)
                    self.assertIsNone(result.certificate)


if __name__ == "__main__":
    unittest.main()
