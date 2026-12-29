import unittest
from fractions import Fraction as Q
from math import comb

from rattle_evolve.bar import pilot_overlap, _tail_upper


class Pilot(unittest.TestCase):
    def test_disjoint_samples_paired_or_random(self):
        for paired in (True,False):
            f=[(8,5)]*1000 if paired else [5]*1000
            a=pilot_overlap(f,[2]*1000,labels=2,paired=paired,risk=Q(1,20))
            self.assertEqual((a.forward_tail,a.reverse_tail),(0,0))
            self.assertEqual(a.cut,5)
            self.assertEqual(a.upper,(2 if paired else 3)*Q(49,10000))

    def test_ties_reverse_sign_and_atomic_counts(self):
        r=[-6]*999+[-7]
        a=pilot_overlap(iter([(7,8)]*1000),iter(r),labels=2,paired=True,risk=Q(1,20))
        self.assertEqual((a.forward_tail,a.reverse_tail,a.cut),(0,1,7))
        self.assertLess(a.upper,Q(1,50))
        b=pilot_overlap([7]*1000,[-7]*1000,labels=2,paired=False,risk=Q(1,20))
        self.assertEqual(b.upper,1)
        c=pilot_overlap([7]*1000,[7]*1000,labels=2,paired=False,risk=Q(1,20))
        self.assertLess(c.upper,1)

    def test_unbalanced_sweep(self):
        f=[Q(-5,2),1,7,7,18]
        r=[3,3,1,0]
        a=pilot_overlap(f,r,labels=3,paired=False,risk=Q(1,100))
        cost=lambda x: 3*len(r)*sum(w<x for w in f)+len(f)*sum(-w>=x for w in r)
        self.assertEqual(cost(a.cut),min(map(cost,f+[-w for w in r])))

    def test_exact_binomial_tail_at_each_rank(self):
        for n in (40,100,191):
            for j in range(n+1):
                p=_tail_upper(n,j,Q(1,20))
                if p<1:
                    actual=sum(comb(n,i)*p**i*(1-p)**(n-i) for i in range(j+1))
                    self.assertLessEqual(actual,Q(1,40*(j+1)*(j+2)))
                else:
                    self.assertEqual(p,1)

    def test_bad_inputs(self):
        for f,r,k,paired,alpha in [
            ([],[1],2,True,Q(1,20)),([1],[],2,False,Q(1,20)),
            ([(1,2),(2,)],[1],2,True,Q(1,20)),([[1,2]],[1],2,False,Q(1,20)),
            ([{1,2}],[1],2,True,Q(1,20)),({1:5},[1],1,False,Q(1,20)),
            (b"AB",[1],2,False,Q(1,20)),([1],memoryview(b"B"),2,False,Q(1,20)),
            ([1],[1],True,False,Q(1,20)),([1],[1],0,False,Q(1,20)),
            ([1],[1],2,1,Q(1,20)),([1],[1],2,False,0),([1],[1],2,False,1),
            ([1],[1],2,False,.01),([1],[1.],2,False,Q(1,20)),
        ]:
            with self.assertRaises((TypeError,ValueError)):
                pilot_overlap(f,r,labels=k,paired=paired,risk=alpha)
