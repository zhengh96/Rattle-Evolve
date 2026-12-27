from fractions import Fraction as F
from itertools import product
import unittest

from rattle_evolve.retarget import guarantees


class Retarget(unittest.TestCase):
    def test_constant_tilt_and_matching_law(self):
        for c in (1, F(11,10), 2, 400):
            self.assertTrue(guarantees(c, 1, limit=c))
            self.assertFalse(guarantees(c, 1, limit=c-F(1,10**20)))
        for b in (1, 2, F(3,2), 10**41):
            h = F((b+1)**2,4*b)
            self.assertTrue(guarantees(1,b,limit=h))
            self.assertFalse(guarantees(1,b,limit=h-F(1,10**100)))

    def test_peak_and_unattained_branch(self):
        # B=4, sqrt(C-1)=1/4. Extremizer x=2/9.
        q = F(4,85)
        r = q + F(1,4)*F(18,85)
        p = 4*r/(1+3*r)
        value = p*p/q + (1-p)**2/(1-q)
        self.assertEqual(value,F(425,169))
        for c, bound in [(F(17,16),value),(F(5,4),5),(2,17)]:
            self.assertTrue(guarantees(c,4,limit=bound))
            self.assertFalse(guarantees(c,4,limit=bound-F(1,10**50)))

    def test_independent_multiplication_fails(self):
        self.assertFalse(guarantees(F(5,4),2,limit=F(45,32)))
        self.assertFalse(guarantees(F(5,4),2,limit=F(365,196)))
        self.assertTrue(guarantees(F(5,4),2,limit=F(21,10)))

    def test_discrete_witnesses(self):
        for i,j,b in product(range(1,8),range(1,8),[F(4,3),2,7]):
            r,q = F(i,8), F(j,8)
            c = 1+(r-q)**2/(q*(1-q))
            p = b*r/(b*r+1-r)
            actual = 1+(p-q)**2/(q*(1-q))
            self.assertFalse(guarantees(c,b,limit=actual-F(1,10**9)))
            self.assertTrue(guarantees(c,b,limit=c*b*b))

    def test_invalid(self):
        for x in (0,F(1,2),-2):
            with self.assertRaises(ValueError):
                guarantees(x,2,limit=1)
            with self.assertRaises(ValueError):
                guarantees(1,x,limit=1)
        self.assertFalse(guarantees(1,1,limit=0))
        for x in (1., True, "1", None):
            for a,b,h in [(x,1,1),(1,x,1),(1,1,x)]:
                with self.assertRaises(TypeError):
                    guarantees(a,b,limit=h)
