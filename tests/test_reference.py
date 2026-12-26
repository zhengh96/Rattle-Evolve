from fractions import Fraction as F
from math import isqrt
from unittest import TestCase

from rattle_evolve.reference import contains_root


class RootTest(TestCase):
    def test_rounding_can_hide_an_invalid_singleton(self):
        # The exact value sqrt(2 + sqrt(2)) is just above q.
        q = F(4160783518353059, 2251799813685248)
        self.assertEqual(float(q), float(q + F(1, 2**60)))
        self.assertFalse(contains_root(q, q, a=2, b=1, d=2))
        self.assertTrue(contains_root(q, q + F(1, 2**52), a=2, b=1, d=2))
        self.assertTrue(contains_root(q + F(1, 2**60), q + F(1, 2**52), a=2, b=1, d=2))

    def test_both_signs_and_endpoints(self):
        for b in range(-3, 4):
            for s in range(4):
                for k in range(5):
                    a = F(k*k, 9) - F(b*s, 7)
                    x = F(k, 3)
                    params = dict(a=a, b=b, d=F(s*s, 49))
                    self.assertTrue(contains_root(x, x, **params))
                    self.assertFalse(contains_root(x+1, x+2, **params))
                    self.assertFalse(contains_root(-2, -1, **params))
                    self.assertTrue(contains_root(-2, x, **params))

    def test_irrational_cancellation(self):
        # sqrt(m^2+1)-m lies strictly between 1/(2m+1) and 1/(2m).
        m = 10**60
        params = dict(a=2*m*m+1, b=-2*m, d=m*m+1)
        self.assertFalse(contains_root(0, 0, **params))
        self.assertTrue(contains_root(F(1,2*m+1), F(1,2*m), **params))

    def test_independent_inner_enclosures(self):
        scale = 1 << 60
        for d in (2, 3, 7, 10):
            lower = F(isqrt(d*scale*scale), scale)
            for b in (-2, 1, 4):
                x, y = sorted((8+b*lower, 8+b*(lower+F(1, scale))))
                lo = F(isqrt(int(x*scale*scale)), scale)
                hi = F(isqrt(int(y*scale*scale))+1, scale)
                self.assertTrue(contains_root(lo, hi, a=8, b=b, d=d))
                self.assertFalse(contains_root(hi, hi+1, a=8, b=b, d=d))

    def test_invalid(self):
        for params in [(0, 1, 1, 0, -1), (0, 1, 1, -1, 2), (3, 2, 1, 1, 0)]:
            lo, hi, a, b, d = params
            with self.assertRaises(ValueError):
                contains_root(lo, hi, a=a, b=b, d=d)
        for x in (1.0, True, "3"):
            with self.assertRaises(TypeError):
                contains_root(0, 1, a=x, b=0, d=1)
