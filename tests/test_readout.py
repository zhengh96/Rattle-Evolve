import unittest
from fractions import Fraction as F
from itertools import combinations

from rattle_evolve.readout import compare


FINE = [[1, 1, 1], [1, 1, 2], [1, 2, 1]]
COARSE = [[2, 2, 3], [1, 2, 1]]
STATE = [[1, 0, 0], [0, 1, 0], [0, 0, 1]]


def quadratic(matrix, c):
    return sum(x*y*m for x, row in zip(c, matrix) for y, m in zip(c, row))


class TestReadout(unittest.TestCase):
    def test_combination(self):
        first = compare(FINE, COARSE, STATE, steps=1)
        self.assertIsNone(first.worse)
        out = compare(FINE, COARSE, STATE)
        self.assertEqual(out.baseline[0][0], F(145, 103818))
        self.assertEqual(out.candidate[0][0], F(353, 1080772))
        for i, j in combinations(range(3), 2):
            pair = [x-y for x,y in zip(STATE[i], STATE[j])]
            for c in [STATE[i], STATE[j], pair]:
                self.assertLess(quadratic(out.candidate, c), quadratic(out.baseline, c))
        self.assertIsNotNone(out.worse)
        self.assertGreater(quadratic(out.candidate, out.worse), quadratic(out.baseline, out.worse))

    def test_center_and_scale(self):
        table = [[F(2,3), F(1,3)], [F(1,3), F(2,3)]]
        shifts = [[F(7,5), F(12,5)], [2,2]]
        for n in [1, 2, 5, None]:
            out = compare(table, [[2,1],[1,2]], shifts, steps=n)
            self.assertIsNone(out.worse)
            self.assertEqual(out.baseline, out.candidate)
            self.assertEqual(out.candidate[1], (0,0))
            # Correlation of the conditional reports at lag j is (1/9)^j.
            factor = F(5,4) if n is None else F(1)+2*sum(F(n-j,n)*F(1,9)**j for j in range(1,n))
            self.assertEqual(out.baseline[0][0], factor/36)

    def test_degenerate(self):
        out = compare([[1,1]], [[2,1],[1,2]], [[0,0],[0,1]])
        self.assertIsNotNone(out.worse)
        self.assertEqual(quadratic(out.baseline, out.worse), 0)
        self.assertGreater(quadratic(out.candidate, out.worse), 0)

    def test_invalid(self):
        for t in ([], [[0,0]], [[1,0]], [[1,0],[0,1]], [[1,-1]], [[1,1],[1]],
                  [[True,1]], [[0.5,1]], [{0:1,1:1}], [[1,1,1]], [[2,1]]):
            with self.subTest(t=t), self.assertRaises(ValueError):
                compare([[1,1]], t, [[0,1]])
        for r in ([], [[1]], [[0,1],[1]], [[0,1.0]], [[True,0]]):
            self.assertRaises(ValueError, compare, [[1,1]], [[1,1]], r)
        for n in (0,-1,True,F(1,1),2.0):
            self.assertRaises(ValueError, compare, FINE, COARSE, STATE, steps=n)
