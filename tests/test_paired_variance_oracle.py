from fractions import Fraction as F
from itertools import combinations, permutations, product
import unittest

from rattle_evolve.paired_variance import plan


def atom_lists(labels, size):
    """Give every label at least one of the equally weighted atoms."""
    for cuts in combinations(range(1, size), labels - 1):
        bounds = (0, *cuts, size)
        yield tuple(i for i in range(labels)
                    for _ in range(bounds[i], bounds[i + 1]))


def moments(laws, atoms):
    return tuple((F(atoms.count(i), len(atoms)), (a + b) * F(1, 2),
                  (a - b) ** 2 * F(1, 4))
                 for i, (a, b) in enumerate(laws))


class TestPairedVarianceOracle(unittest.TestCase):
    def check(self, left, right, xs, ys):
        # Each conditional law is a fair coin. Enumerate both coins, even
        # when their two possible values coincide.
        x, y = moments(left, xs), moments(right, ys)
        result = plan(iter(x), iter(y))
        size = len(xs)
        shift = (sum(sum(left[i]) for i in xs) -
                 sum(sum(right[j]) for j in ys)) * F(1, 2 * size)
        loss = {(i, j): sum((a - b - shift) ** 2
                            for a, b in product(left[i], right[j])) / 4
                for i in range(len(x)) for j in range(len(y))}

        # Any coupling of the labels can be split over equal-mass atoms.
        # A linear objective on the resulting doubly stochastic matrices
        # has a permutation optimum.
        optimum = min(sum(loss[i, j] for i, j in zip(xs, order)) / size
                      for order in permutations(ys))
        independent = sum(loss[i, j] for i, j in product(xs, ys)) / size**2
        self.assertEqual(result.minimum, optimum)
        self.assertEqual(result.independent, independent)

        rows, cols = [0] * len(x), [0] * len(y)
        actual = mismatch = 0
        self.assertIsInstance(result.pairs, tuple)
        for i, j, mass in result.pairs:
            self.assertIn((i, j), loss)
            self.assertGreater(mass, 0)
            rows[i] += mass
            cols[j] += mass
            actual += mass * loss[i, j]
            mismatch += mass * (x[i][1] - y[j][1] - shift) ** 2
        self.assertEqual(rows, [p for p, _, _ in x])
        self.assertEqual(cols, [p for p, _, _ in y])
        self.assertEqual(actual, optimum)
        self.assertEqual(result.mismatch, mismatch)
        self.assertEqual(result.residual, actual - mismatch)

    def test_all_positive_fifths_for_two_and_three_labels(self):
        left = ((4, 7), (-3, -3))
        right = ((0, 1), (3, 5), (-7, F(-3, 2)))
        for xs, ys in product(atom_lists(2, 5), atom_lists(3, 5)):
            with self.subTest(xs=xs, ys=ys):
                self.check(left, right, xs, ys)
                self.check(right, left, ys, xs)

    def test_tied_means_with_distinct_conditional_noise(self):
        self.check(((0, 6), (3, 3), (-1, 1)), ((10, 10), (11, 15)),
                   (0, 1, 1, 2), (0, 1, 1, 1))
