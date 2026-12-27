from fractions import Fraction as F
from itertools import combinations, product
import unittest

from rattle_evolve.flow import witness


class TestFlowOracle(unittest.TestCase):
    def check(self, masses, q, move, redraw, strict):
        h = witness(masses, q, move, redraw)
        if strict:
            self.assertIsNone(h)
            return
        self.assertIsInstance(h, tuple)
        self.assertEqual(len(h), len(masses))
        self.assertTrue(all(isinstance(x, F) for x in h))
        self.assertGreater(len(set(h)), 1)
        p = [F(m) / sum(masses) for m in masses]
        mean = sum(a * x for a, x in zip(p, h))
        variance = sum(a * (x - mean)**2 for a, x in zip(p, h))
        flow = sum(min(p[i] * q[i][j], p[j] * q[j][i]) * (h[i] - h[j])**2
                   for i, j in combinations(range(len(h)), 2))
        self.assertLessEqual(flow * redraw, variance * move)

    def test_all_three_state_half_grid_proposals(self):
        rows = [r for r in product((0, F(1, 2), 1), repeat=3) if sum(r) == 1]
        masses = (F(1, 3), 1, F(2, 3))
        p = (F(1, 6), F(1, 2), F(1, 3))
        for q in product(rows, repeat=3):
            # For h=(u,v,0), 4D-G = x(u-v)^2 + yu^2 + zv^2.
            # Translation removes constants. Check the two leading minors.
            x, y, z = (4 * min(p[i] * q[i][j], p[j] * q[j][i]) - p[i] * p[j]
                       for i, j in combinations(range(3), 2))
            with self.subTest(q=q):
                self.check(masses, q, 1, 4, x + y > 0 and x*y + x*z + y*z > 0)

    def test_exact_thresholds(self):
        half = F(1, 2)
        e = F(1, 2**80)
        for delta in (-e, 0, e):
            # The reverse proposal limits the flow to 3/16, equal to p0*p1.
            self.check((1, 3), ((0, 1), (F(1, 4), F(3, 4))), 1 + delta, 1, delta < 0)
            # At the threshold every nontrivial cut passes strictly, but
            # h=(1,0,-1) ties: 2D-G = (h0-2h1+h2)^2 / 9.
            path = ((half, half, 0), (half, 0, half), (0, half, half))
            self.check((1, 1, 1), path, 1 + delta, 2, delta < 0)
            # Flip one of two bits with probabilities e and 1-e. The three
            # nonconstant modes have D/G = 2e, 2(1-e), 2.
            square = ((0, 1-e, e, 0), (1-e, 0, 0, e),
                      (e, 0, 0, 1-e), (0, e, 1-e, 0))
            self.check((1,)*4, square, 1 + delta, 1 / (2*e), delta < 0)
