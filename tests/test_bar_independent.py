"""Cross-check finite-sample decisions without the tail decomposition."""
import random
import unittest
from decimal import Decimal, localcontext
from fractions import Fraction as Q

from rattle_evolve.bar import bracket, residual, verify


def decimal(x):
    return Decimal(x.numerator) / Decimal(x.denominator)


def independent(forward, reverse, delta):
    d = decimal(delta)
    nf, nr = Decimal(len(forward)), Decimal(len(reverse))
    # Add the original occupancies, with the count factors kept explicit.
    f = sum(nr / (nr + nf * (decimal(w) - d).exp()) for w in forward)
    r = sum(nf / (nf + nr * (decimal(w) + d).exp()) for w in reverse)
    return f - r


class Independent(unittest.TestCase):
    def test_decisions(self):
        rng = random.Random(75319)
        with localcontext() as ctx:
            ctx.prec = 115
            for _ in range(32):
                f, r = [[Q(rng.randrange(-60, 61), rng.randrange(1, 6))
                         for _ in range(rng.randrange(1, 6))] for _ in range(2)]
                lo, hi = bracket(f, r)
                self.assertTrue(verify(f, r, (lo, hi)))
                # Decimal reference error is negligible at this test scale.
                tol = Decimal("1e-80")
                self.assertLessEqual(independent(f, r, lo), tol)
                self.assertGreaterEqual(independent(f, r, hi), -tol)
                for x in (lo, hi, Q(0)):
                    out = residual(f, r, x)
                    ref = independent(f, r, x) * decimal(out.scale).exp()
                    self.assertLessEqual(decimal(out.lower), ref + tol)
                    self.assertLessEqual(ref, decimal(out.upper) + tol)

    def test_cap_and_underresolution(self):
        self.assertIsNone(bracket([1, 1], [1], bits=1))
        # A small change in input must survive rational normalization.
        eps = Q(1, 2**140)
        self.assertEqual(bracket([1+eps], [-1-eps]), (1+eps, 1+eps))
        self.assertFalse(verify([1+eps], [-1-eps], (1, 1), bits=192))
        self.assertFalse(verify([1+eps], [-1-eps], (1, 1), bits=16))

    def test_analytic_extreme_with_unequal_counts(self):
        # Tiny individual occupancies are representable in Decimal.
        # Evaluate the original equation at both endpoints.
        w = 10000
        lo, hi = bracket([w, w], [w])
        with localcontext() as ctx:
            ctx.prec = 80
            self.assertLess(independent([w, w], [w], lo), 0)
            self.assertGreater(independent([w, w], [w], hi), 0)
