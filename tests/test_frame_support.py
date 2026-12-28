from fractions import Fraction as Q
from itertools import permutations
from math import factorial
import unittest

from rattle_evolve.frame_support import obstruction


class FrameSupport(unittest.TestCase):
    def test_competitor_can_change(self):
        rows = [[0, -1, 3], [0, 3, -1]]
        for order in permutations(range(3)):
            v = obstruction([0]*3, ([row[k] for k in order] for row in rows), max_rt=1)
            self.assertEqual(order[v.state], 0)
            self.assertEqual(v.frame, 0)
            self.assertEqual(v.gap, 1)
            # Independently check the returned finite rational certificate.
            self.assertEqual(v.terms, 2)
            self.assertGreater(sum(v.gap**k / factorial(k) for k in range(v.terms+1)), 2)
        self.assertIsNone(obstruction([0]*3, rows, max_rt=1, error=Q(1,5)))
        self.assertIsNone(obstruction([0]*3, rows + [[-2, 0, 0]], max_rt=1))

    def test_equal_weight_permutation_ensembles(self):
        for m in range(2,8):
            z = [k*k for k in range(m)]
            # Residual rows are cyclic permutations after absorbing row offsets.
            e = [[z[j] - Q((j+t)%m,3) + 10**40*t for j in range(m)] for t in range(m)]
            self.assertIsNone(obstruction(z,e,max_rt=Q(1,100)))

    def test_boundary_and_large_offsets(self):
        big = 10**45
        args = ([big,big], [[-big, 1-big]])
        self.assertIsNone(obstruction(*args,max_rt=1,error=Q(1,2)))
        result = obstruction(*args,max_rt=big,error=Q(1,2)-Q(1,big))
        self.assertEqual((result.state,result.gap,result.terms), (1,1,1))
        # Very near log(2), stay inconclusive if the finite series falls short.
        rows = [[0,-693147,1],[0,1,-693147]]
        self.assertIsNone(obstruction([0]*3,rows,max_rt=10**6))

    def test_input_rejection_including_late_bad_row(self):
        for x in (True, False, 1., float('nan'), '1', None):
            with self.subTest(value=x):
                with self.assertRaises((TypeError,ValueError)):
                    obstruction([0,0],[[0,1],[0,x]],max_rt=1)
        for target,rows,t,e in [([],[[1]],1,0),([0],[[0]],1,0),([0,1],[],1,0),
                                ([0,1],[[1,2],[0]],1,0),([0,1],[[0,1]],0,0),
                                ([0,1],[[0,1]],1,-1)]:
            with self.assertRaises(ValueError):
                obstruction(target,rows,max_rt=t,error=e)
