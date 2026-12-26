"""Synthetic examples for preserving paired mean scores."""
from fractions import Fraction as Q
from unittest import TestCase

from rattle_evolve.pairing import plan


class Pairing(TestCase):
    def test_one_link_map_per_capture(self):
        from itertools import permutations
        from rattle_evolve.pairing import capture

        sensors = [[0, 1, 2], [1, 2, 3], [0, 2, 4], [0, 1, 4], [0, -1, 0]]
        matrices = [[[(x-y)**2 for y in (0, 1, 3)] for x in series] for series in sensors]
        for links in permutations(range(3)):
            decoder, saved = capture(matrices, links)
            self.assertEqual(decoder.keep, (0, 3))
            expected = tuple(Q(sum(m[i][j] for i, j in enumerate(links)), 3) for m in matrices)
            self.assertEqual(decoder.restore(saved), expected)
        # Both entries occur separately but these values come from different links.
        self.assertEqual(decoder.restore([3, Q(1, 3)])[-1], -1)
        for links in ([0, 1], [0, 1, 1], [0, 1, 3], [0, True, 2], [-1, 1, 2]):
            with self.assertRaises(ValueError):
                capture(matrices, links)
        with self.assertRaises(ValueError):
            capture([], [])

    def test_no_linkage_needed(self):
        self.assertEqual(plan([[[5]]]).restore([]), (Q(5),))
        audit = plan([[[2, 3], [7, 8]], [[0, 0], [0, 0]]])
        self.assertEqual(audit.keep, ())
        self.assertEqual(audit.restore([]), (Q(5), Q(0)))

    def test_dependent_scores_with_different_offsets(self):
        a = [[1, 0], [0, 1]]
        b = [[-1, 2], [5, 4]]  # -2*a plus a row and a column effect
        audit = plan([a, b])
        self.assertEqual(audit.keep, (0,))
        self.assertEqual(audit.restore([1]), (Q(1), Q(3, 2)))
        self.assertEqual(audit.restore([0]), (Q(0), Q(7, 2)))
        self.assertEqual(audit.restore([Q(1, 3)]), (Q(1, 3), Q(17, 6)))

    def test_small_exact_residual_is_kept(self):
        x = Q(1, 2**1100)
        a = [[1, 2, 0], [4, 3, 0], [0, 0, 0]]
        b = [[1, 2, 0], [4, 3+x, 0], [0, 0, 0]]
        audit = plan([a, a, b])
        self.assertEqual(audit.keep, (0, 2))
        self.assertEqual(audit.restore([Q(4, 3), (4+x)/3]), (Q(4, 3), Q(4, 3), (4+x)/3))

    def test_invalid_shapes_and_values(self):
        for inputs in ([], [[]], [[[1, 2]]], [[[1]], [[1, 2], [3, 4]]], [[[1], []]]):
            with self.assertRaises(ValueError):
                plan(inputs)
        audit = plan([[[1, 0], [0, 1]]])
        for bad in (True, 0.5, "1"):
            with self.assertRaises(TypeError):
                plan([[[bad]]])
            with self.assertRaises(TypeError):
                audit.restore([bad])
        for readings in ([], [0, 1]):
            with self.assertRaises(ValueError):
                audit.restore(readings)
