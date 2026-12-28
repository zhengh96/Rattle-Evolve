from fractions import Fraction as F
from itertools import combinations, product
import unittest

from completion import audit


def variance(x):
    return sum((v-w)**2 for v,w in combinations(x, 2))/F(len(x))


class CompletionTests(unittest.TestCase):
    def test_three_decisions(self):
        g = [0, 1]*4 + [F(1,2)]*4
        fixed = dict(enumerate(g[:8]))
        self.assertEqual(audit(g, fixed, 3, 6, domain="unit").decision, "pass")
        self.assertEqual(audit(g, fixed, 3, 6, domain="real").decision, "open")
        self.assertEqual(audit(g, {}, 3, 6, domain="unit").decision, "open")
        self.assertEqual(audit(g, {0:1,1:0}, 3, 6, domain="unit").decision, "reject")

    def test_all_small_boxes(self):
        for g in product((F(-1,2), F(1,2), F(1)), repeat=4):
            for a,b in ((1,2), (2,3)):
                k = F(a*(4-b), b*(4-a))
                seen = {0:F(1,4), 2:F(1)}
                r = audit(g, seen, a, b, domain="unit")

                def loss(y):
                    return variance([v-w for v,w in zip(y,g)])-k*variance(y)

                grid = [loss([seen[0], u, seen[2], v])
                        for u,v in product((F(0),F(1,2),F(1)), repeat=2)]
                self.assertEqual(loss(r.adverse),max(grid))
                self.assertLessEqual(loss(r.best),min(grid))
                for witness in (r.best, r.adverse):
                    self.assertTrue(all(0<=x<=1 for x in witness))
                    self.assertTrue(all(witness[i]==v for i,v in seen.items()))
                # Necessary and sufficient optimality condition for a convex box.
                z = [(1-k)*y-p for y,p in zip(r.best,g)]
                for i in (1,3):
                    for endpoint in (0,1):
                        self.assertGreaterEqual((4*z[i]-sum(z))*(endpoint-r.best[i]),0)
                self.assertEqual(r.decision, "pass" if max(grid)<=0 else
                                 "reject" if loss(r.best)>0 else "open")

    def test_real_witnesses(self):
        for g in ([1,2,3,4],[0]*4,[10**50,0,1,-3]):
            for seen in ({},{0:1},{1:-3,3:4}):
                r = audit(g, seen, 1, 2, domain="real")
                z = [F(2,3)*v-g[i] for i,v in seen.items()]
                opt = variance(z) if z else 0
                self.assertEqual(variance([F(2,3)*v-p for v,p in zip(r.best,g)]),opt)
                self.assertGreater(3*variance([v-p for v,p in zip(r.adverse,g)]),
                                   variance(r.adverse))
                self.assertTrue(all(r.adverse[i]==r.best[i]==v for i,v in seen.items()))
                self.assertEqual(r.decision, "reject" if 3*opt>variance(g) else "open")

    def test_repeated_knots(self):
        # Multiple coincident fixed endpoints on each side of an interior root.
        g = [0,0,0,0,0,0]
        y = {0:0,1:0,2:1,3:1}
        r = audit(g, y, 2, 3, domain="unit")
        self.assertEqual(r.best, (0,0,1,1,F(1,2),F(1,2)))
        self.assertEqual(r.decision, "reject")

    def test_equality_and_nonconstant_prediction(self):
        for domain in ("unit","real"):
            self.assertEqual(audit([9]*4, {i:0 for i in range(4)}, 1, 2,
                                   domain=domain).decision, "pass")
            self.assertEqual(audit([1,0,0], {0:0,1:0,2:0}, 1, 2,
                                   domain=domain).decision, "reject")

    def test_reject_bad_input(self):
        for old,seen,a,b,d in (([1,2,3],{},2,2,"real"),([1,2,3],{},1,3,"real"),
                               ([1,2,3],{},0,1,"unit"),([0]*3,{0:-1},1,2,"unit"),
                               ([0]*3,{True:1},1,2,"real"),([0]*3,{3:0},1,2,"unit"),
                               ([0]*3,{},1,2,"bounded"),([0]*3,{},True,2,"unit"),
                               ([0]*3,{},1,2.0,"unit"),([0.0]*3,{},1,2,"real"),
                               ({0,1,2},{},1,2,"unit"),([0]*3,{0:False},1,2,"unit"),
                               ([0]*3,[(0,0)],1,2,"unit")):
            with self.assertRaises((TypeError,ValueError)):
                audit(old,seen,a,b,domain=d)


if __name__ == "__main__":
    unittest.main()
