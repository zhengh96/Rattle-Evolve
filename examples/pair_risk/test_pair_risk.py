"""Independent enumeration and finite-design failure controls."""
from fractions import Fraction as Q
from itertools import combinations, product
import unittest

from pair_risk import audit


def mse(weights, r):
    n = len(r)
    pairs = list(combinations(range(n), 2))
    pi = [sum(w for w,e in zip(weights,pairs) if i in e) for i in range(n)]
    value = Q(0)
    for (i,j),w in zip(pairs,weights):
        estimate = sum(weights)*(Q(r[i],pi[i])+Q(r[j],pi[j]))
        value += w*(estimate-sum(r))**2
    return value/(sum(weights)*n*n)


class TestRisk(unittest.TestCase):
    def test_paired_failures(self):
        weights = [1,0,0,0,0,1]
        report = audit(4,weights,Q(5,4),100)
        self.assertEqual(report.safe_share,Q(12,100))
        self.assertEqual(report.rejected_share,Q(13,100))
        z = report.residual
        self.assertEqual(sum(x!=0 for x in z),2)
        worst = [1,1,0,0]
        self.assertEqual(mse(weights,worst),3*mse([1]*6,worst))
        self.assertGreater(13*mse(weights,z)+87*mse([1]*6,z),125*mse([1]*6,z))
        self.assertEqual(audit(4,weights,Q(5,4),8).safe_share,Q(1,8))

    def test_single(self):
        weights = [1,1,1,7,7,7]
        bad = audit(4,weights,Q(1),4)
        self.assertEqual(bad.safe_share,0)
        self.assertGreater(mse(weights,bad.residual),mse([1]*6,bad.residual))

    def test_uniform(self):
        for n in range(3,8):
            result = audit(n,[2]*(n*(n-1)//2),1,7)
            self.assertEqual(result.safe_share,1)
            self.assertIsNone(result.rejected_share)
            self.assertIsNone(result.residual)

    def test_enumerate(self):
        for w in ([1,2,3],[13,1,2,3,7,1],[0,1,0,0,1,0],[1,1,1,0,0,0,0,0,0,1]):
            n = {3:3,6:4,10:5}[len(w)]
            for cap in (1,Q(3,2),3):
                result = audit(n,w,cap,9)
                for i,j in combinations(range(n),2):
                    for x,y in product(range(-2,3),repeat=2):
                        r = [0]*n
                        r[i],r[j] = x,y
                        base = mse([1]*len(w),r)
                        t = result.safe_share
                        self.assertLessEqual(t*mse(w,r)+(1-t)*base,cap*base)
                if result.rejected_share is not None:
                    t,z = result.rejected_share,result.residual
                    self.assertEqual(t-result.safe_share,Q(1,9))
                    self.assertLessEqual(sum(x!=0 for x in z),2)
                    base = mse([1]*len(w),z)
                    self.assertGreater(t*mse(w,z)+(1-t)*base,cap*base)

    def test_invalid(self):
        for w in ([1], [1,0,0], [0,0,0], [1,1,-1], [1,True,1], [1,1,0.1]):
            with self.assertRaises(ValueError):
                audit(3,w,1,8)
        for n,cap,steps in ((2,1,8),(3,0,8),(3,1.,8),(3,1,True),(3,1,0),(3,1,2.5)):
            with self.assertRaises(ValueError):
                audit(n,[1,1,1],cap,steps)


if __name__ == "__main__":
    unittest.main()
