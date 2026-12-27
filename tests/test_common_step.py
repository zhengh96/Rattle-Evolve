from fractions import Fraction as Q
from itertools import product
import unittest

from rattle_evolve.common_step import decide, Exclusion, Improvement


class CommonStepTests(unittest.TestCase):
    def test_pair_required(self):
        y = [[1, 0], [0, 1]]
        directions = [[2, -1], [-1, 2]]
        for v in directions:
            self.assertIsInstance(decide([[0, 0]], [v], y), Exclusion)
        self.assertEqual(decide([[0, 0]], directions, y), Improvement(0, (Q(1, 2), Q(1, 2))))
        # Both active bounds change before the intersection becomes empty.
        more = [[-3, 1], [1, -3], [-1, 2], [2, -1]]
        self.assertEqual(decide([[0, 0]], more, y),
                         Improvement(0, (0, 0, Q(1, 2), Q(1, 2))))

    def test_separate_witnesses_at_different_bases(self):
        result = decide([[-1], [1]], [[1], [-1]], [[-1], [1]])
        self.assertEqual(result, Exclusion((Q(1), Q(0))))

    def test_equality_is_not_a_strict_gain(self):
        out = decide([[0, 0]], [[1, -1], [-1, 1], [0, 0]], [[1, 0], [0, 1]])
        self.assertEqual(out, Exclusion((Q(1, 2),)))

    def test_later_base_and_small_fraction(self):
        small = Q(1, 10**100)
        out = decide(((v,) for v in [2, 0]), [[0], [1]], [[small], [1]])
        self.assertEqual(out, Improvement(1, (0, small)))

    def test_bad_inputs_rejected_even_after_successful_row(self):
        for bases, directions, targets in [
                ([], [[1]], [[1], [1]]), ([[0]], [], [[1], [1]]),
                ([[0]], [[1]], [[1]]), ([[0]], [[1]], [[1], [1], [1]]),
                ([[]], [[]], [[], []]), ([[0]], [[1], [1, 1]], [[1], [1]]),
                ([[0], []], [[1]], [[1], [1]]), ([[0]], [[1]], [[1], [1, 2]])]:
            with self.assertRaises(ValueError):
                decide(bases, directions, targets)
        for bad in (True, 0.0, "2", None, float("nan")):
            with self.assertRaises(TypeError):
                decide([[0]], [[1], [bad]], [[1], [2]])

    def test_every_small_certificate_by_direct_substitution(self):
        def dot(x, v):
            return sum(u*w for u, w in zip(x, v, strict=True))

        def error(x, y):
            return sum((a-b)**2 for a,b in zip(x, y, strict=True))

        pairs = list(product(range(-1, 2), repeat=2))
        bases = [[0, 0], [0, 1]]
        for a,b,d,e in product(pairs, repeat=4):
            out = decide(bases, [d,e], [a,b])
            if isinstance(out, Improvement):
                x = bases[out.base]
                self.assertGreaterEqual(min(out.coefficients), 0)
                z = [u+dot(out.coefficients,v) for u,v in zip(x,zip(d,e))]
                for y in (a,b):
                    self.assertLess(error(z,y), error(x,y))
            else:
                for x,t in zip(bases, out.weights, strict=True):
                    self.assertTrue(0 <= t <= 1)
                    residual = [t*i+(1-t)*j-k for i,j,k in zip(a,b,x)]
                    for ray in (d,e):
                        self.assertLessEqual(dot(residual,ray),0)
