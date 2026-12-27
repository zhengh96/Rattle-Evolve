from dataclasses import replace
from itertools import combinations_with_replacement, permutations
import unittest

from rattle_evolve.visits import bounds, verify


def visits(frames):
    n = len(frames[0])
    return tuple(tuple(sum(p[r] == i for p in frames) for i in range(n)) for r in range(n))


class Visits(unittest.TestCase):
    def test_exhaustive_small_histories(self):
        group = {0, 2}
        for n, t in ((3, 5), (4, 4)):
            cases = {}
            for path in combinations_with_replacement(permutations(range(n)), t):
                m = visits(path)
                k = sum({p[0], p[2]} == {0, 1} for p in path)
                cases.setdefault(m, set()).add(k)
            for m, answer in cases.items():
                lo, hi = bounds(m, group, 0, 1)
                self.assertEqual(answer, set(range(lo.joint, hi.joint+1)))
                for side in (lo, hi):
                    self.assertEqual(side.opposite, sum(m[r][0]+m[r][1] for r in group)-2*side.joint)
                self.assertTrue(verify(m, group, 0, 1, (lo, hi)))

    def test_unchanged_margins(self):
        m = visits(((0, 1, 2, 3), (1, 2, 3, 0)))
        self.assertEqual([p.joint for p in bounds(m, [0, 2], 0, 1)], [0, 0])
        other = visits(((0, 1, 2, 3), (3, 2, 1, 0)))
        self.assertEqual(other, visits(((0, 2, 1, 3), (3, 1, 2, 0))))
        for c in range(4):
            self.assertEqual(m[0][c]+m[2][c], other[0][c]+other[2][c])
        self.assertEqual([p.joint for p in bounds(other, [0, 2], 0, 1)], [0, 1])

    def test_boundaries_and_corruption(self):
        k = 10**40
        m = [[k]*4 for _ in range(4)]
        for h in ([], range(4), (3,), {1, 2}):
            ends = bounds(m, h, 3, 2)
            self.assertTrue(verify(m, h, 3, 2, ends))
        lo, hi = ends
        self.assertEqual([lo.joint, hi.joint], [0, 2*k])
        for bad in (replace(lo, joint=True), replace(lo, opposite=1),
                    replace(lo, part=m), replace(lo, rows=(4,)),
                    replace(lo, columns=(1, 1)), hi):
            self.assertFalse(verify(m, h, 3, 2, (bad, hi)))
        self.assertFalse(verify(m, h, 3, 2, (lo,)))
        self.assertFalse(verify(m, h, 3, 2, (object(), hi)))
        self.assertEqual(bounds([[0, 0], [0, 0]], [], 0, 1)[1].joint, 0)

    def test_rechecking_cannot_consume_the_group(self):
        m = ((1, 0), (0, 1))
        empty = bounds(m, (), 0, 1)
        h = iter([0])
        with self.assertRaises(ValueError):
            bounds(m, h, 0, 1)
        with self.assertRaises(ValueError):
            verify(m, h, 0, 1, empty)
        self.assertEqual(list(h), [0])
        self.assertFalse(verify(m, (0,), 0, 1, empty))
        with self.assertRaises(ValueError):
            bounds(m, {0: 1}, 0, 1)

    def test_bad_inputs(self):
        m = ((1, 0), (0, 1))
        for table in ((), ((1,),), ((0,), (0,)), ((1, 0), (1, 0)),
                      ((-1, 2), (2, -1)), ((1, 0), (0, True)), set(m),
                      [{0:1, 1:0}, {1:1, 0:0}], ((0.0, 1), (1, 0))):
            with self.assertRaises(ValueError):
                bounds(table, [], 0, 1)
        for h, i, j in [([0, 0], 0, 1), ([2], 0, 1), ([], 0, 0),
                        ([False], 0, 1), ([], -1, 1), ([], 0, True), ([], 0, 2)]:
            with self.assertRaises(ValueError):
                bounds(m, h, i, j)
