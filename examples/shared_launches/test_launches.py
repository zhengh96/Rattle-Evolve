from fractions import Fraction as F
from itertools import product
import unittest

from launches import allocation, budget, pair_risk, risk


class TestPlan(unittest.TestCase):
    def test_example(self):
        self.assertEqual(budget(5, F(2, 3), F(1, 20)), 38)
        self.assertEqual(budget(5, F(2, 3), F(1, 20), conditional=True), 40)

    def test_conditional_matters(self):
        self.assertEqual(risk(1, 3, F(3, 4)), F(27, 64))
        self.assertEqual(risk(1, 3, F(3, 4), conditional=True), F(1, 2))
        self.assertEqual(budget(1, F(3, 4), F(9, 20)), 3)
        self.assertEqual(budget(1, F(3, 4), F(9, 20), conditional=True), 4)

    def test_selected_last_member(self):
        for i, j in product(range(21), repeat=2):
            if i+j > 30:
                continue
            x, y = F(i,20), F(j,20)
            left = F(1,2) + (x-y)/3
            conditional = F(1,2)*x*x*y / left
            self.assertLessEqual(conditional, F(27,64))
        # A fixed seed chooses the same last member whenever both pass.
        self.assertEqual(pair_risk(2, 1, F(3,4)), F(1,2))

    def test_schedules(self):
        for d in range(1, 6):
            for total in range(9*d):
                assignments = [allocation(d, total, seed) for seed in range(2*d)]
                for left, right in assignments:
                    self.assertEqual(sum(left)+sum(right), total)
                    self.assertGreaterEqual(min(*left, *right), 0)
                for i, j in product(range(d), repeat=2):
                    counts = [(a[i], b[j]) for a, b in assignments]
                    self.assertEqual(sorted(counts), sorted((y, x) for x, y in counts))
                    for ratio in (F(2, 5), F(4, 5)):
                        actual = sum(ratio**(x+y) for x, y in counts)/(2*d)
                        self.assertEqual(actual, risk(d, total, ratio))
                        for p in (max(0, 2*ratio-1), ratio/2, ratio):
                            q = min(1, 2*ratio-p)
                            observed = sum(p**x*q**y for x, y in counts)/(2*d)
                            self.assertLessEqual(observed, actual)

    def test_fixed_allocations_exhaustive(self):
        for ratio in (F(1, 4), F(3, 4), F(9, 10)):
            for total in range(9):
                candidates = []
                for x, y, z in product(range(total+1), repeat=3):
                    w = total-x-y-z
                    if w >= 0:
                        candidates.append(max(pair_risk(a,b,ratio)
                                              for a in (x,y) for b in (z,w)))
                self.assertEqual(min(candidates), risk(2,total,ratio,conditional=True))

    def test_boundary(self):
        for r in (F(1, 5), F(9, 10)):
            for cond in (False, True):
                for alpha in (F(1, 3), F(1, 32), F(27, 64)):
                    n = budget(3, r, alpha, conditional=cond)
                    self.assertLessEqual(risk(3,n,r,conditional=cond), alpha)
                    self.assertGreater(risk(3,n-1,r,conditional=cond), alpha)
        self.assertEqual(budget(1,F(1,2),F(1,8)),3)

    def test_invalid(self):
        for x in (True, 1.1, 0, -1):
            with self.assertRaises(ValueError):
                budget(x, F(2, 3), F(1, 20))
        for x in (True, 1, 0, F(-1, 3), 0.7):
            with self.assertRaises(ValueError):
                budget(1, x, F(1, 20))
            with self.assertRaises(ValueError):
                budget(1, F(2, 3), x)
        for args in [(2, 0, 4), (1, 1, -1), (1, -1, 0), (1, 3, False)]:
            with self.assertRaises(ValueError):
                allocation(*args)
        with self.assertRaises(ValueError):
            risk(2, 3, F(1,2), conditional=1)


if __name__ == "__main__":
    unittest.main()
