from fractions import Fraction as F
from itertools import combinations, product
from statistics import mean, variance
import unittest

from split import estimate, risks


def adaptive(i, j, a, b):
    return [(a - b)**2 * (u - i) + b*u for u in range(7)]


class TestSplit(unittest.TestCase):
    def test_unbiased_risk(self):
        y = [-2, 4, 3, F(2, 3), 7, 0, -4]
        curve = risks(y, adaptive)
        self.assertEqual(list(curve), list(range(3, 8)))
        for n, mse in curve.items():
            vals = [estimate(7, {i:y[i] for i in row}, adaptive)
                    for row in combinations(range(7), n)]
            self.assertEqual(mean(vals), mean(y))
            self.assertEqual(mse, mean((a-mean(y))**2 for a in vals))

    def test_binary_tables(self):
        for N in (3, 4, 5):
            for y in product(range(2), repeat=N):
                def fit(i, j, a, b):
                    return [a*b*(k-i)**2 + a*k for k in range(N)]
                for n, mse in risks(y, fit).items():
                    vals = [estimate(N, {i:y[i] for i in row}, fit)
                            for row in combinations(range(N), n)]
                    target = F(sum(y), N)
                    self.assertEqual(mean(vals), target)
                    self.assertEqual(mse, mean((a-target)**2 for a in vals))

    def test_fixed_and_large_constant(self):
        y = (1, 5, -4, 10, 0, F(1, 9))
        g = (2, 7, -2, 0, -1, F(1, 9))
        def fit(i, j, a, b):
            return [v + 10**100*(a+b) for v in g]
        v = variance([F(a)-b for a,b in zip(y,g)])
        for n, mse in risks(y, fit).items():
            self.assertEqual(mse, (F(1,n)-F(1,6))*v)
        self.assertEqual(estimate(6,dict(enumerate(y)),fit),mean(y))

    def test_calls(self):
        seen = []
        def trace(i, j, a, b):
            seen.append((i,j,a,b))
            return [0]*9
        self.assertEqual(estimate(9, {7:4, 2:3, 1:0}, trace), F(7,3))
        self.assertEqual(seen, [(1,2,0,3),(1,7,0,4),(2,7,3,4)])
        seen.clear()
        self.assertEqual(risks([0]*9,trace)[3],0)
        self.assertEqual(len(seen),36)

    def test_inputs(self):
        for bad in (3.0, True, "3"):
            with self.assertRaises(TypeError):
                estimate(bad,{0:1,1:2,2:3},adaptive)
        for bad in ({0:1,1:0}, {0:1,1:1,7:0}, {-1:1,0:1,1:1}, {False:0,1:0,2:0}):
            with self.assertRaises(ValueError):
                estimate(7,bad,adaptive)
        for bad in ([0,1,2.0],[0,1,True],{0:0,1:1,2:2},{1,2,3},b"abc"):
            with self.assertRaises(TypeError):
                risks(bad,adaptive)
        with self.assertRaises(ValueError):
            risks((1,2),adaptive)
        with self.assertRaises(ValueError):
            risks([1,2,3],adaptive)
        with self.assertRaises(TypeError):
            risks([1,2,3],lambda *args: {1:2,2:3,3:4})


if __name__ == "__main__":
    unittest.main()
