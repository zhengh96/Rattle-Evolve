import unittest
from fractions import Fraction as F
from math import comb

from rattle_evolve.pool import certify, optimize


class PoolTests(unittest.TestCase):
    def test_multilevel_tie_after_dropping_a_cut(self):
        rows = [[0, 0, 4, 1, 0], [1, 0, 0, 1, 2], [1, 0, 0, 0, 0],
                [0, 1, 0, 0, 2], [2, 1, 0, 0, 0], [9, 0, 0, 2, 0]]
        out = optimize(rows)
        self.assertEqual(out.potential, tuple(F(x, 189) for x in (0, 260, 702, 338, 338)))
        self.assertEqual(out.ratio, F(4709, 1323))
        self.assertEqual(out.flows[1][0, 3], F(2, 13))
        self.assertEqual(out.flows[1][0, 4], F(11, 13))

    def test_equal_cost_decision_reverses(self):
        for p, q, ratio in ((F(1, 2), F(1, 2), F(9, 5)),
                            (F(3, 100), F(1, 100), F(90897, 148505))):
            pmf = [comb(3, j) * q**j * (1-q)**(3-j) for j in range(4)]
            rows = [[(1-p)*a, p*b] for a, b in zip(pmf+[0], [0]+pmf)]
            self.assertEqual(3 * optimize(rows).ratio / (2*p/q - 1), ratio)

    def test_single_pool_requires_mixing(self):
        out = optimize([[2, 1, 3]])
        self.assertEqual(out.ratio, F(1, 3))
        self.assertEqual(out.potential[1], out.potential[2])
        self.assertEqual(out.flows, ({(0, 1): F(1, 2), (0, 2): F(3, 2), (1, 2): F(1, 2)},))
        # Tied states can also keep all their surplus without changing the objective.
        alt = ({(0, 1): F(1, 2), (0, 2): F(3, 2)},)
        self.assertEqual(certify([[2, 1, 3]], out.potential, alt), out.ratio)

    def test_path_and_scale(self):
        rows = [[2, 1, 0], [0, 1, 1]]
        out = optimize(rows)
        self.assertEqual(out.potential, (0, F(6, 5), F(8, 5)))
        self.assertEqual(out.ratio, F(5, 3))
        self.assertEqual(certify(rows, (0, 6, 8), out.flows), out.ratio)
        c = F(1, 2**533 + 1)
        small = optimize([[x*c for x in row] for row in rows])
        self.assertEqual(small.ratio, out.ratio)
        self.assertEqual(small.flows, ({(0, 1): c}, {(1, 2): c}))

    def test_periodic_and_self(self):
        self.assertEqual(optimize([[1, 1]]).ratio, 0)
        self.assertEqual(optimize([[1, 1], [1, 0], [0, 1]]).ratio, 1)

    def test_reject_inputs(self):
        for rows in ([], [[1]], [[1]*9], [[1, 0]], [[1, 0], [0, 1]],
                     [[1, 1], [1]], [[1, 1], [0, 0]], [[1, -1]], [[True, 1]], [[1.0, 1]]):
            with self.subTest(rows=rows), self.assertRaises(ValueError):
                optimize(rows)

    def test_reject_claims(self):
        rows = [[2, 1, 3]]
        good = optimize(rows)
        for h in ((0, 1), (0, 0, 0), (1, 2, 2), (0, 1, 2), (0, 1, True)):
            with self.subTest(h=h), self.assertRaises(ValueError):
                certify(rows, h, good.flows)
        for flows in ((), ({},), ({(1, 0): 1},), ({(0, 2): 3},),
                      ({(0, 1): 1, (0, 2): 1},),
                      ({(0, 1): F(1, 4), (0, 2): F(3, 4)},),
                      ({(0, 0): 1},), ({(0, 3): 1},), ({(0, 1): -1},),
                      ({(0, 1): .5, (0, 2): F(3, 2)},)):
            with self.subTest(flows=flows), self.assertRaises(ValueError):
                certify(rows, good.potential, flows)
