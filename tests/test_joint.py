import unittest
from fractions import Fraction as Q
from itertools import product

from rattle_evolve.joint import excludes, moments


class Joint(unittest.TestCase):
    def test_covariance_depends_on_pairing(self):
        x = (-1, -1, 1, 1)
        a = moments(zip(x, x))
        b = moments(zip(x, (-1, 1, -1, 1)))
        self.assertEqual(a[0], b[0])
        self.assertEqual(a[1], ((1, 1), (1, 1)))
        self.assertEqual(b[1], ((1, 0), (0, 1)))
        self.assertTrue(excludes([(1, (1, 1), a[1])], threshold=1))
        self.assertFalse(excludes([(1, (1, 1), b[1])], threshold=1))

    def test_joint_obstruction_at_equality(self):
        eye = [[1, 0], [0, 1]]
        terms = [(2, [1, 0], eye), (2, [0, 1], eye)]
        self.assertTrue(excludes(terms, threshold=Q(1, 2)))
        for term in terms:
            self.assertFalse(excludes([term], threshold=Q(1, 2)))
        self.assertFalse(excludes(terms, threshold=Q(1, 2)-Q(1, 10**80)))

    def test_psd_criterion_including_zero_pivots(self):
        for a, b, c in product(range(4), range(-3, 4), range(4)):
            cov = [[a, b], [b, c]]
            if a*c < b*b:
                with self.assertRaises(ValueError):
                    excludes([(1, [1, 0], cov)], threshold=1)
            else:
                ok = (a-1)*c >= b*b and a >= 1
                self.assertEqual(excludes([(1, [1, 0], cov)], threshold=1), ok)
        self.assertTrue(excludes([(1, [0, 1], [[0, 0], [0, 1]])], threshold=1))

    def test_computes_population_moments(self):
        huge = 10**80
        self.assertEqual(moments([(huge,), (huge+1,)]), ((huge+Q(1,2),), ((Q(1,4),),)))
        self.assertEqual(moments([(Q(1, 3),)]), ((Q(1, 3),), ((0,),)))

    def test_bad_data(self):
        for rows in [[], [()], [[1], [2, 3]]]:
            with self.assertRaises(ValueError):
                moments(rows)
        for x in [True, 1.0, "1", float("nan")]:
            with self.assertRaises(TypeError):
                moments([[x]])
            with self.assertRaises(TypeError):
                excludes([(1, [1], [[x]])], threshold=1)
        t = (1, [1], [[1]])
        for terms in [[], [(0, [1], [[1]])], [(-1, [1], [[1]])],
                      [(1, [], [])], [(1, [1], [[1, 1]])],
                      [(1, [1, 0], [[1, 1], [0, 1]])],
                      [t, (1, [1, 0], [[1, 0], [0, 1]])]]:
            with self.assertRaises(ValueError):
                excludes(terms, threshold=1)
        with self.assertRaises(ValueError):
            excludes([t], threshold=-1)
