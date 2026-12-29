"""Check extreme residuals against exhaustive independent assignments."""
from collections import Counter
from decimal import Decimal, localcontext
from fractions import Fraction as Q
from itertools import combinations, product
import unittest

from rattle_evolve.bar import residual, return_residuals


def feasible(rows, total):
    known = [w for w, x in rows if x is True]
    possible = [w for w, x in rows if x is None]
    for extra in combinations(possible, total - len(known)):
        yield known + list(extra)


def decimal(q):
    return Decimal(q.numerator) / Decimal(q.denominator)


def score(f, r, ratio, d):
    a = sum(1 / (1 + ratio * (decimal(w)-d).exp()) for w in f)
    b = sum(1 / (1 + (decimal(w)+d).exp() / ratio) for w in r)
    return a-b


class Returns(unittest.TestCase):
    def test_associations(self):
        a = [(2, True), (Q(-1, 2), None), (3, None), (4, None), (0, False)]
        b = [(-4, None), (0, None), (0, None), (3, None)]
        with localcontext() as ctx:
            ctx.prec = 100
            for nf, nr in product(range(1, 5), range(1, 5)):
                vals = [score(f, r, Decimal(5)/4, Decimal('0.25'))
                        for f, r in product(feasible(a, nf), feasible(b, nr))]
                bounds = return_residuals(a, b, Q(1, 4), forward_hits=nf, reverse_hits=nr)
                for actual, cert in zip((min(vals), max(vals)), bounds, strict=True):
                    scaled = actual * decimal(cert.scale).exp()
                    self.assertLessEqual(decimal(cert.lower), scaled)
                    self.assertLessEqual(scaled, decimal(cert.upper))
                    self.assertLess(decimal(cert.upper-cert.lower), Decimal('1e-24'))

    def test_disagreement_and_recovery(self):
        question = dict(forward_hits=2, reverse_hits=1)
        f = [(0, True), (0, True)]
        r = [(-4, None), (4, None)]
        low, high = return_residuals(f, r, -1, **question)
        self.assertLess(low.upper, 0)
        self.assertGreater(high.lower, 0)
        low, high = return_residuals(f, [(-4, False), (4, None)], -1, **question)
        self.assertGreater(low.lower, 0)
        self.assertEqual(low, high)

    def test_preserve_attempts(self):
        # One accepted work per side. The second forward attempt still counts.
        a = [(0, True), (1, False)]
        b = [(0, True)]
        low, high = return_residuals(a, b, 0, forward_hits=1, reverse_hits=1)
        self.assertEqual(low, high)
        self.assertEqual(low.lower, Q(-1, 3))
        self.assertEqual(low.upper, Q(-1, 3))
        self.assertEqual(residual([0], [0], 0).upper, 0)

    def test_all_hits_matches_existing_solver(self):
        a = [(-10000, True), (4, None)]
        b = [(2, True)]
        expected = residual([-10000, 4], [2], Q(3, 2))
        self.assertEqual(return_residuals(iter(a), iter(b), Q(3, 2), forward_hits=2,
                                          reverse_hits=1), (expected, expected))

    def test_reject_inconsistent_receipts(self):
        for row in ({0: False, True: False}, {0, True}, frozenset((0, True))):
            for f, r in (([row], [(0, True)]), ([(0, True)], [row])):
                with self.assertRaises(TypeError):
                    return_residuals(f, r, 0, forward_hits=1, reverse_hits=1)
        for rows, count in (([], 0), ([(0, True)], 0), ([(0, False)], 1),
                            ([(1, True)], True), ([(1, True)], 1.0), ([(1., None)], 1),
                            ([(1, 1)], 1), ([(1, True), (1, True)], 1),
                            ([(1, None)], 2), ({(1, True)}, 1), (Counter({(1, True): 3}), 1)):
            with self.assertRaises((TypeError, ValueError)):
                return_residuals(rows, [(0, True)], 0, forward_hits=count, reverse_hits=1)
