from fractions import Fraction as Q
from itertools import product
import unittest

from rattle_evolve.shared_blocks import certify


class SharedBlocks(unittest.TestCase):
    def test_information_loss(self):
        args = (3, Q(1, 2), 1, 1, Q(-1, 3))
        self.assertIsNone(certify(*args))
        self.assertIsNone(certify(*args, first=(Q(2,3), Q(2,3), Q(-2,3))))
        self.assertEqual(certify(*args, first=(Q(1,3),)*3), 3)
        # The sharp worst case ties the full policy exactly here.
        self.assertEqual(certify(3, Q(3,5), *args[2:]), 3)
        self.assertIsNone(certify(3, Q(3,5) - Q(1,10**80), *args[2:]))

    def test_affine_endpoints_and_ties(self):
        self.assertIsNone(certify(2, 1, 1, 1, 1))
        self.assertEqual(certify(5, 0, 1, 1, 1, first=(1,1,1)), 0)
        self.assertEqual(certify(5, 1, 1, 1, 1, first=(1,1,1)), 5)
        self.assertEqual(certify(2, 0, 0, 2, 0), 2)
        self.assertEqual(certify(2, 1000, 1, 1, -1), 2)
        self.assertEqual(certify(5, 0, 1, 1, 1), 0)
        self.assertEqual(certify(10**20, 1, 0, 0, 0), 10**20)

    def test_irrational_geometric_mean(self):
        # For n=2 and c=0 the worst partial variance is 3 - sqrt(2)/2.
        self.assertIsNone(certify(2, Q(61,100), 1, 2, 0))
        self.assertEqual(certify(2, Q(62,100), 1, 2, 0), 2)

    def test_small_panels(self):
        # Symmetric functions on fair binary inputs, indexed by the number of ones.
        for n in (2, 3, 4):
            points = list(product((0,1), repeat=n))
            mean = lambda values: sum(values,Q(0))/len(values)
            for u,v in ((0,1),(1,-2),(2,1),(1,1)):
                f = lambda p: (sum(p)-u)**2
                g = lambda p: v*(-1)**sum(p)+sum(p)
                x,y = [[fn(p) for p in points] for fn in (f,g)]
                a,b = [mean([z*z for z in w])-mean(w)**2 for w in (x,y)]
                c = mean([s*t for s,t in zip(x,y)])-mean(x)*mean(y)
                hx,hy = [mean(w[:len(w)//2])-mean(w) for w in (x,y)]
                first = n*hx*hx,n*hy*hy,n*hx*hy
                actual = []
                for k in range(n+1):
                    outcomes = [f(p[:n])+g(p[:k]+p[n:])
                                for p in product((0,1), repeat=2*n-k)]
                    actual.append(mean([v*v for v in outcomes])-mean(outcomes)**2)
                for r in (0, Q(1,3), 1, 5):
                    costs = [var*(1+r*Q(n-k,n)) for k,var in enumerate(actual)]
                    for info in (None, first):
                        answer = certify(n,r,a,b,c,first=info)
                        if answer is not None:
                            self.assertEqual(costs[answer], min(costs))

    def test_bad_inputs(self):
        for args in ((1,0,1,1,0),(2,-1,1,1,0),(2,0,-1,1,0),(2,0,1,1,2)):
            with self.assertRaises(ValueError):
                certify(*args)
        for first in ((1,2), (1,2,0), (1,0,1), (1,1,-1)):
            with self.assertRaises(ValueError):
                certify(3,0,1,1,0,first=first)
        for z in (True, 1., '1'):
            with self.assertRaises(TypeError):
                certify(3,z,1,1,0)
            with self.assertRaises(TypeError):
                certify(3,1,1,1,0,first=(1,1,z))
