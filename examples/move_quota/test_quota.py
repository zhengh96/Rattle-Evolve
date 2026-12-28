from fractions import Fraction as F
import unittest

from quota import envelope


class TestQuota(unittest.TestCase):
    def bounds(self, *args):
        lo, hi = envelope(*args)
        for value in (lo, hi):
            self.assertIsInstance(value, (int, F))
            self.assertNotIsInstance(value, bool)
        self.assertLessEqual(lo, hi)
        self.assertLessEqual(hi - lo, F(1, 10**10))
        return lo, hi

    def encloses(self, expected, *args):
        lo, hi = self.bounds(*args)
        self.assertLessEqual(lo, expected)
        self.assertGreaterEqual(hi, expected)

    def test_only_global_can_match(self):
        # Equal weighted masses maximize the product until forward mass runs out.
        for cap, expected in [(0, 0), (F(1, 4), F(1, 3)), (F(1, 2), F(2, 3)),
                              (F(3, 4), F(8, 9)), (1, 1)]:
            self.encloses(expected, 1, 0, F(1, 4), cap)

    def test_local_and_sufficient_budget(self):
        p, q, a = F(3, 4), F(1, 3), F(2, 5)
        m = a*p + (1-a)*q
        self.encloses(p*q/m + (1-p)*(1-q)/(1-m), p, q, a, 0)
        self.encloses(1, q, p, a, 0)
        for cap in (p-q, F(1, 2), 1):
            self.encloses(1, p, q, a, cap)

    def test_partial_asymmetric_budget(self):
        # Weighted masses (a*f, (1-a)*r) in units of 1/160 on two local
        # edges and the missing edge supplied globally.
        edges = [(48, 16), (32, 32), (19, 13)]
        primal = sum(F(x*y, x+y) for x, y in edges)
        # For xy/(x+y) <= u*x + v*y it suffices that sqrt(u)+sqrt(v) >= 1.
        # Local prices are (1/16,1/4) and (9/16,1/4). Global edges add
        # 105/1024 to both prices, giving roots 13/32 and 19/32 at minimum.
        dual = F(67, 16) + F(32, 4) + F(16*9, 16) + F(45, 4) + F(32*105, 1024)
        self.assertEqual(primal, dual)
        self.encloses(primal*160/(99*61), F(67, 99), F(16, 61), F(99, 160), F(1, 5))

    def test_reversal(self):
        p, q, a = F(7, 8), F(1, 5), F(1, 3)
        for cap in (F(1, 100), F(1, 4), F(2, 3)):
            lo, hi = self.bounds(p, q, a, cap)
            rev_lo, rev_hi = self.bounds(1-q, 1-p, 1-a, cap)
            self.assertLessEqual(max(lo, rev_lo), min(hi, rev_hi))

    def test_invalid(self):
        for i in range(4):
            for bad in [True, False, 0.5, F(-1, 9), F(10, 9)] + ([0, 1] if i == 2 else []):
                args = [F(1, 2)] * 4
                args[i] = bad
                with self.subTest(i=i, bad=bad), self.assertRaises((ValueError, TypeError)):
                    envelope(*args)


if __name__ == "__main__":
    unittest.main()
