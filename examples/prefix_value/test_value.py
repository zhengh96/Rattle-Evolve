"""Synthetic controls. Run with Python 3.12."""
from fractions import Fraction as F
from itertools import product
import unittest

from value import screen

# Full response A - r B = (1-r) x + (1+r) y.
ROWS = [(x+y, x-y, x, y, 2*x, 1) for x,y in product((-1,1),repeat=2)]


class TestScreen(unittest.TestCase):
    def test_foreign_fraction_components(self):
        class Fixed(int):
            @property
            def numerator(self):
                return self

            def __mul__(self, other):
                value = int(self)*int(other)
                if abs(value) >= 2**63:
                    raise OverflowError("fixed width product")
                return Fixed(value)

            __rmul__ = __mul__

            def __floordiv__(self, other):
                return Fixed(int(self)//other)

        price = F(Fixed(2),Fixed(1))
        result, = screen([(2**32,0,1),(-2**32,0,-1)],[(1,[0])],price)
        self.assertEqual(result.gap,(-2**64,0,0))
        self.assertEqual(result.helps_at,0)

    def test_same_margins_different_links(self):
        useful, useless = screen([(x,0,x,y) for x,y in product((-1,1),repeat=2)],
                                 [(1,[0]),(1,[1])],2)
        self.assertEqual(useful.helps_at,0)
        self.assertIsNone(useless.helps_at)
        self.assertEqual(useless.gap,(1,0,0))

    def test_interior(self):
        # Project onto y. Both endpoints tie at price 4/5, middle helps.
        result, = screen(ROWS,[(4,[1])],5,low=F(1,3),high=3)
        self.assertEqual(result.gap,(3,-10,3))
        self.assertLess(result.at(result.helps_at),0)
        self.assertEqual(result.at(F(1,3)),result.at(3))
        self.assertIsNone(screen(ROWS,[(4,[1])],5,low=3)[0].helps_at)

    def test_singular_and_joint(self):
        a,b,c = screen(ROWS,[(1,[0,2,3]),(1,[0,1]),(1,[3])],2)
        self.assertEqual(a.gap,(0,4,0))
        self.assertIsNone(a.helps_at)
        self.assertEqual(b.helps_at,0)
        self.assertIsNone(c.helps_at)
        self.assertEqual(screen([(1,2,3)]*2,[(1,[0])],2)[0].gap,(0,0,0))

    def test_unbounded(self):
        for rows in ([(y,x,x) for x,y in product((-1,1),repeat=2)],
                     [(x+y,x-y,y) for x,y in product((-1,1),repeat=2)]):
            g,=screen(rows,[(1,[0])],2)
            self.assertGreaterEqual(g.at(0),0)
            self.assertLess(g.at(g.helps_at),0)

    def test_ties(self):
        self.assertIsNone(screen(ROWS,[(1,[0])],2,high=0)[0].helps_at)
        self.assertIsNone(screen(ROWS,[(2,[0,1])],2)[0].helps_at)

    def test_invalid(self):
        for bad in ([],ROWS[:1],[(0,1)]*2,[*ROWS,(1,2,3)],[(1,1.0,0)]*2,[(True,0,1)]*2):
            with self.assertRaises(ValueError):
                screen(bad,[(1,[0])],2)
        for groups in ([],[(1,[])],[(True,[1])],[(1,[4])],[(1,[-1])],
                       [(1,[False])],[(0,[0])],[(1,[0,0])]):
            with self.assertRaises(ValueError):
                screen(ROWS,groups,2)
        for kw in (dict(low=2,high=1),dict(low=0.0),dict(low=-1)):
            with self.assertRaises(ValueError):
                screen(ROWS,[(1,[0])],2,**kw)
        with self.assertRaises(ValueError):
            screen(ROWS,[(1,[0])],0)


if __name__=="__main__":
    unittest.main()
