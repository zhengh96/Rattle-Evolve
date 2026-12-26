"""Check the observable means directly on the vertices of the pairing polytope."""

from fractions import Fraction as F
from itertools import permutations
import unittest

from rattle_evolve.pairing import plan


def dot(x, y):
    return sum(a * b for a, b in zip(x, y, strict=True))


def independent_profiles(profiles):
    # Exact Gram-Schmidt on the full table of outcomes, modulo constant shifts.
    basis = []
    keep = []
    for index, profile in enumerate(profiles):
        residual = [x - profile[0] for x in profile]
        for direction in basis:
            factor = dot(residual, direction) / dot(direction, direction)
            residual = [x - factor * d for x, d in zip(residual, direction)]
        if any(residual):
            keep.append(index)
            basis.append(residual)
    return tuple(keep)


class TestPairingIndependent(unittest.TestCase):
    def check_outcomes(self, matrices):
        n = len(matrices[0])
        outcomes = [
            tuple(sum(F(m[i][j]) for i, j in enumerate(p)) / n for m in matrices)
            for p in permutations(range(n))
        ]
        profiles = list(zip(*outcomes))
        expected = independent_profiles(profiles)
        result = plan(matrices)
        self.assertEqual(result.keep, expected)

        # A nonuniform convex combination of permutations is doubly stochastic.
        weights = range(1, len(outcomes) + 1)
        mixture = tuple(dot(weights, profile) / sum(weights) for profile in profiles)
        for target in [*outcomes, mixture]:
            recovered = result.restore([target[i] for i in expected])
            self.assertEqual(recovered, target)
            self.assertTrue(all(isinstance(x, F) for x in recovered))
        return expected

    def test_only_fixed_means(self):
        for n in range(1, 5):
            with self.subTest(n=n):
                additive = [[F(i * i, 3) - 7 * j for j in range(n)] for i in range(n)]
                self.assertEqual(self.check_outcomes([additive, [[-5] * n] * n]), ())

    def test_interleaved_dependencies_and_small_exact_residual(self):
        a = [[-3, 1, 7], [0, 4, 0], [5, -2, 0]]
        b = [row.copy() for row in a]
        b[1][2] += F(1, 2**90)
        offset = [[F(i - 3 * j, 7) for j in range(3)] for i in range(3)]

        def combine(u, v):
            return [
                [u * a[i][j] + v * b[i][j] + offset[i][j] for j in range(3)]
                for i in range(3)
            ]

        matrices = [offset, a, combine(-3, 0), b, combine(F(2, 3), -2), a]
        self.assertEqual(self.check_outcomes(matrices), (1, 3))

    def test_complete_cell_basis_in_two_orders(self):
        for n in (2, 3, 4):
            cells = []
            for k in range(n * n):
                matrix = [[0] * n for _ in range(n)]
                matrix[k // n][k % n] = (-1) ** k
                cells.append(matrix)
            for order in (cells, cells[::2] + cells[1::2]):
                with self.subTest(n=n, first_row=order[1][0]):
                    self.assertEqual(len(self.check_outcomes(order)), (n - 1) ** 2)
