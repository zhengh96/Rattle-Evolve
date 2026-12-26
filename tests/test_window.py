from fractions import Fraction as Q
from math import comb
import unittest
from rattle_evolve.window import from_interval, from_independent_runs


class Window(unittest.TestCase):
    def test_realizations(self):
        for k,h in ((1,18), (2,7), (3,19), (6,21)):
            for p in (Q(0), Q(1,19), Q(1,2), Q(9,11), Q(1)):
                c = Q(3,5)
                z = c+(1-c)*p
                # An independent lower witness and a sticky upper witness.
                a,_ = from_interval(k,h,c,p**k,p**k)
                _,b = from_interval(k,h,c,p*z**(k-1),p*z**(k-1))
                self.assertTrue(0<=p**h-a<=Q(1,2**32))
                self.assertTrue(0<=b-p*z**(h-1)<=Q(1,2**32))

    def test_endpoints_and_common_duration(self):
        p,c = Q(3,7),Q(4,9)
        self.assertEqual(from_interval(5,5,c,p,p),(p,p))
        self.assertEqual(from_interval(2,6,c,0,1),(0,1))
        self.assertEqual(from_interval(1,5,c,p,p),(p**5,p*(c+(1-c)*p)**4))
        a,b = from_independent_runs(3,3,c,starts=1,misses=0,alpha=Q(1,8))
        self.assertEqual(a,0)
        self.assertTrue(0<=b-Q(15,16)<=Q(1,2**32))

    def test_tail_direction(self):
        # Verify both tail equations by independently summing the pmf.
        def cdf(x,n,p):
            return sum(comb(n,i)*p**i*(1-p)**(n-i) for i in range(x+1))
        for x in range(10):
            a,b = from_independent_runs(2,2,Q(1,2),starts=9,misses=x,alpha=Q(1,10))
            tick = Q(1,2**32)
            if x:
                self.assertTrue(1-cdf(x-1,9,a)<=Q(1,20)<=1-cdf(x-1,9,a+tick))
            else:
                self.assertEqual(a,0)
            if x<9:
                self.assertTrue(cdf(x,9,b)<=Q(1,20)<=cdf(x,9,b-tick))
            else:
                self.assertEqual(b,1)

    def test_guardrails(self):
        for args in [(0,5,Q(1,3),0,1), (5,4,Q(1,3),0,1), (1,2,0,0,1),
                     (1,2,Q(1,3),0.2,1), (1,2,Q(1,3),1,0)]:
            with self.assertRaises(ValueError):
                from_interval(*args)
        for n,x,alpha in [(0,0,Q(1,4)), (3,True,Q(1,4)), (1,2,Q(1,4)),
                          (1,1,0.05), (1,1,0)]:
            with self.assertRaises(ValueError):
                from_independent_runs(1,2,Q(1,2),starts=n,misses=x,alpha=alpha)
