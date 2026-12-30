import unittest
from fractions import Fraction as F
from itertools import combinations, product

from rattle_evolve.readout import compare


FINE = [[1, 1, 1], [1, 1, 2], [1, 2, 1]]
COARSE = [[2, 2, 3], [1, 2, 1]]
STATE = [[1, 0, 0], [0, 1, 0], [0, 0, 1]]


def quadratic(matrix, c):
    return sum(x*y*m for x, row in zip(c, matrix) for y, m in zip(c, row))


class TestReadout(unittest.TestCase):
    def test_three_steps_by_pool_sequence(self):
        # Use pool labels as the Markov states and enumerate three successive reports.
        a = [[0,2,4], [3,1,0], [1,0,1]]
        mass = list(map(sum, a))
        marginal = list(map(sum, zip(*a)))
        reading = [F(2,3), -1, F(3,2)]
        size = sum(mass)
        mean = sum(m*x for m,x in zip(marginal, reading))/size
        report = [sum(w*x for w,x in zip(row, reading))/s for row,s in zip(a, mass)]

        def jump(i, j):
            return sum(F(x*y, mass[i]*m) for x,y,m in zip(a[i], a[j], marginal))

        direct = F(0)
        for i,j,k in product(range(3), repeat=3):
            probability = F(mass[i], size)*jump(i,j)*jump(j,k)
            direct += probability*(report[i]+report[j]+report[k]-3*mean)**2/3
        out = compare(a, [marginal], [reading], steps=3)
        self.assertEqual(out.baseline[0][0], direct)
        self.assertEqual(out.candidate[0][0], 0)
        self.assertIsNone(out.worse)

    def test_equal_variance_and_cross_term(self):
        # Two projections preserve different features. The first linear combination ties.
        a = [[1,1,0,0], [0,0,1,1], [1,1,1,1]]
        b = [[1,0,1,0], [0,1,0,1], [1,1,1,1]]
        out = compare(a,b,[[2,0,0,-2],[1,1,-1,-1]])
        self.assertEqual(out.baseline[0][0], out.candidate[0][0])
        self.assertGreater(quadratic(out.candidate, out.worse), quadratic(out.baseline, out.worse))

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
