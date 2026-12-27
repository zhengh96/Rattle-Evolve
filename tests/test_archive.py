from fractions import Fraction as F
from itertools import product
import unittest

from rattle_evolve.archive import audit, ticks


class ArchiveTests(unittest.TestCase):
    def test_circle_optimum(self):
        # Once the first tick is zero a span below one forces each remaining
        # integer to be either the floor or ceiling of its relative value.
        for pair in product(range(-6, 7), repeat=2):
            x = [F(0), *(F(a, 5) for a in pair)]
            def spread(q):
                e = [y-z for y,z in zip(q, x, strict=True)]
                return max(e)-min(e)
            alternatives = [(0, *u) for u in product(*[(int(v//1), int(v//1)+1) for v in x[1:]])]
            got = ticks([v*7-23 for v in x], 7)
            self.assertEqual(got[0], 0)
            self.assertTrue(all(type(q) is int for q in got))
            self.assertEqual(spread(got), min(map(spread, alternatives)))
            self.assertLessEqual(spread(got), F(2, 3))

    def test_archive_bound(self):
        x = [[2**90]*3, [0, F(2,5), F(11,20)]]
        y = [ticks(row,1) for row in x]
        self.assertEqual(y, [(0,0,0), (0,0,0)])
        report = audit(iter(x), iter(y))
        self.assertEqual(report.rows, 2)
        self.assertEqual(report.states, 3)
        self.assertEqual(report.spread, F(11,20))
        self.assertEqual(report.radius, F(11,10))
        self.assertGreater(audit(x,[y[0], (0,0,1)]).radius, report.radius)

    def test_gauge_and_common_edits(self):
        self.assertEqual(audit([[8,2]], [[3,-3]]).radius, 0)
        a = 2**250
        self.assertEqual(audit([(a,-a)], [(a+F(1,2),-a-F(1,4))]).radius, F(3,4))
        self.assertEqual(ticks([a,a+F(1,9),a-1],F(1,9)), (0,1,-9))

    def test_reused_row_buffer(self):
        buffer = [0, 0]

        def stream(last):
            buffer[1] = last
            yield buffer

        self.assertEqual(audit(stream(1), stream(2)).radius, 1)

    def test_refuse(self):
        for a,b in [([],[]), ([(1,)],[(1,)]), ([(1,2)],[]),
                    ([],[(1,2)]), ([(1,2)],[(1,2,3)]),
                    ([(1,2),(1,2,3)],[(1,2),(1,2,3)])]:
            with self.assertRaises(ValueError):
                audit(a,b)
        same = iter([(1,2),(1,2)])
        with self.assertRaises(ValueError):
            audit(same,same)
        for a in ({(1,2)}, {1:2}, [(True,1)], [(1.,2)], [set([1,2])]):
            with self.assertRaises(TypeError):
                audit(a, [(1,2)])
        for step in (0,-1):
            with self.assertRaises(ValueError):
                ticks((1,2),step)
        with self.assertRaises(TypeError):
            ticks([1,2],1.0)
        with self.assertRaises(ValueError):
            ticks([1],1)
