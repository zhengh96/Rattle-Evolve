"""Exact checks for a change of observable. Run with Python 3.12."""
from fractions import Fraction as F
import itertools
import unittest

from witness import two_laws


class TestMomentWitness(unittest.TestCase):
    def test_arbitrarily_small_excess(self):
        for n in (2, 7, 10**35):
            q = [F(1,n), 1-F(1,n)]
            p = [q[0]/2, 1-q[0]/2]
            out = two_laws(p,q,[1+n,1],[True,False])
            self.assertEqual(out.other[0],3*q[0]/2)
            self.assertEqual(out.moment,1+F(1,4*(n-1)))
            self.assertEqual((out.before,out.after),(F(3,2),F(5,2)))
            self.assertEqual(out.ratio,F(5,3))

    def test_multi_atom_and_complement(self):
        p = [F(1,6), F(1,6), F(2,3)]
        q = [F(1,4), F(1,4), F(1,2)]
        out = two_laws(p,q,[1,3,8],[True,True,False])
        other = two_laws(p,q,[1,3,8],[False,False,True])
        self.assertEqual(other.other,out.other)
        self.assertEqual(other.multiplier*out.multiplier,1)
        self.assertEqual(out.other,(F(1,3),)*3)
        self.assertEqual(out.ratio,F(3,2))
        self.assertLess(out.after,out.before)

    def test_no_separation_in_this_family(self):
        a,b = F(1,2),F(1,3)
        for p,q,f in [([a,a],[a,a],[3,1]), ([b,2*b],[a,a],[1,1]),
                      ([3*b/2,3*b/2],[F(1,4),F(3,4)],[3,1])]:
            self.assertIsNone(two_laws(p,q,f,[True,False]))

    def test_refuse_bad_inputs(self):
        half = F(1,2)
        args = [[half,half],[half,half],[1,2],[True,False]]
        for i,bad in [(0,[0,1]),(0,[.5,.5]),(1,[1,1]),(1,[half]),
                      (1,[True,False]),(2,[1,0]),(2,[1,-2]),(2,[2.,1]),
                      (3,[1,0]),(3,[True]),(3,[False,False]),(3,[True,True])]:
            with self.subTest(index=i,bad=bad), self.assertRaises(ValueError):
                two_laws(*args[:i],bad,*args[i+1:])
        with self.assertRaises(ValueError):
            two_laws([],[],[],[])

    def test_other_law_directly(self):
        count = 0
        for a,b in itertools.product(range(1,8),repeat=2):
            p = [F(a,8),1-F(a,8)]
            q = [F(b,8),1-F(b,8)]
            out = two_laws(p,q,[7,1],[True,False])
            # Two Bernoulli masses must reflect about q[0].
            x = 2*q[0]-p[0]
            if a==b or not 0<x<1:
                self.assertIsNone(out)
                continue
            count += 1
            self.assertEqual(out.other,(x,1-x))
            self.assertEqual(out.moment,x**2/q[0]+(1-x)**2/q[1])
            self.assertEqual(out.after,6*x+1)
            self.assertGreater(out.ratio,1)
        self.assertGreater(count,10)


if __name__ == "__main__":
    unittest.main()
