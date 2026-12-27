from fractions import Fraction as F
from itertools import combinations, permutations
import unittest

from rattle_evolve.enclosure import obstruction, verify


def regular(n, side2):
    return [[0 if i == j else side2 for i in range(n)] for j in range(n)]


class EnclosureTest(unittest.TestCase):
    def test_fraction_components_are_widened_before_use(self):
        class Narrow(int):
            @property
            def numerator(self):
                return self

            def __mul__(self, other):
                raise ArithmeticError("fixed-width arithmetic")

            __rmul__ = __mul__

        one = F(Narrow(1))
        table = regular(2, one)
        self.assertIsNone(obstruction(table, one))
        self.assertFalse(verify(table, one, [one, one]))
        self.assertTrue(verify(table, F(1, 4), [one, one]))

    def test_joint_failure(self):
        # Every face fits strictly. All four vertices touch the boundary.
        for n in (1, 2, 3):
            self.assertIsNone(obstruction(regular(n, 8), 3))
        result = obstruction(regular(4, 8), 3)
        self.assertEqual(result, (F(1, 4),)*4)
        self.assertTrue(verify(regular(4, 8), 3, result))
        self.assertIsNone(obstruction(regular(4, 8), 3 + F(1, 10**100)))

    def test_tangency_and_unknown_edges(self):
        table = [[0, 0, 4], [0, 0, 0], [4, 0, 0]]
        self.assertEqual(obstruction(table, 1), (F(1, 2), 0, F(1, 2)))
        self.assertFalse(verify(table, 1, [1, 1, 1]))
        self.assertTrue(verify(table, 1, [2**90, 0, 2**90]))
        self.assertIsNone(obstruction(regular(4, 0), F(1, 10)))

    def test_unequal_weights(self):
        # (0,0), (4,0), (1,3). Circumcenter (2,1), squared radius 5.
        table = [[0,16,10],[16,0,18],[10,18,0]]
        for order in permutations(range(3)):
            d = [[table[i][j] for j in order] for i in order]
            result = obstruction(d, 5)
            self.assertTrue(verify(d, 5, result))
            self.assertFalse(verify(d, 5, [1,1,1]))
            self.assertIsNone(obstruction(d, F(501,100)))

    def test_small_grids(self):
        # Any supplied set inside a known open ball must survive every weakening.
        points = [(2,0), (1,1), (-2,0), (0,0), (0,-1)]
        for subset in combinations(points, 4):
            table = [[(x-a)**2+(y-b)**2 for a,b in subset] for x,y in subset]
            self.assertIsNone(obstruction(table, F(401,100)))
            table[0][1] = table[1][0] = 0
            self.assertIsNone(obstruction(table, F(401,100)))

    def test_bad_input(self):
        for table in ([], [[0,1]], [[1]], [[0,1],[2,0]], [[0,-1],[-1,0]],
                      [[False]], [[0.0]], regular(5, 1)):
            with self.assertRaises(ValueError):
                obstruction(table, 1)
        for r in (0, -1, True, 1.0, float("nan")):
            with self.assertRaises(ValueError):
                obstruction([[0]], r)
        for weights in ([1], [0,0], [1,-1], [True,1], [0.1,1]):
            with self.assertRaises(ValueError):
                verify(regular(2, 4), 1, weights)
