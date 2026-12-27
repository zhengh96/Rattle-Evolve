from fractions import Fraction as F
from itertools import product
import unittest

from rattle_evolve.proposal import moment_bounds


class ProposalTests(unittest.TestCase):
    def test_certificate_against_enumeration(self):
        # The second edge lists its larger endpoint first.
        edges = [(0, 2, [3, 1, 5, 2]), (2, 1, [1, 9, 3, 2])]
        rows = [([], [1, 3]), ([0], [1, 2, 4, 1]), ([1, 0], [2, 1, 5, 2, 7, 9, 4, 5])]
        z = numerator = 0
        for i, j, k in product(range(2), repeat=3):
            w = edges[0][2][2*i+k] * edges[1][2][2*k+j]
            z += w
            q = F([1, 3][i], 4)
            q *= [[F(1, 3), F(2, 3)], [F(4, 5), F(1, 5)]][i][j]
            p = [[F(2, 3), F(5, 7)], [F(7, 16), F(4, 9)]][j][i]
            q *= p if k == 0 else 1 - p
            numerator += w*w/q
        exact = numerator / z**2
        prev = (0, exact*8)
        for bits in (1, 2, 16, 64):
            lo, hi = moment_bounds(2, edges, rows, bits=bits)
            self.assertLessEqual(prev[0], lo)
            self.assertLessEqual(lo, exact)
            self.assertLessEqual(exact, hi)
            self.assertLessEqual(hi, prev[1])
            self.assertLessEqual(hi, exact * F(2**bits + 1, 2**bits)**3)
            prev = lo, hi

    def test_matching_sampler(self):
        # Q equals P despite unequal row totals.
        weights = [1, 2, 1, 1, 1, 2, 4, 2, 2]
        rows = [([], [4, 4, 8]), ([0], weights)]
        self.assertEqual(moment_bounds(3, [(0, 1, weights)], rows), (1, 1))

    def test_disconnected(self):
        rows = [([], [2**971, 2**971])]*5
        edges = [(0, 1, [3, 1, 1, 3]), (2, 3, [3, 1, 1, 3])]
        self.assertEqual(moment_bounds(2, edges, rows), (F(25, 16),)*2)

    def test_refusal(self):
        u = ([], [1, 1])
        for rows in ([], [([0], [1]*4)], [([1], [1]*4), u], [u, ([0, 0], [1]*8)],
                     [([], [1, 0])], [([], [True, 1])], [([], [1., 3])], [([], [2])],
                     [u, ([False], [1]*4)]):
            with self.assertRaises(ValueError):
                moment_bounds(2, [], rows)
        for edge in [(0, 0, [1]*4), (2, 1, [1]*4), (-1, 1, [1]*4),
                     (0, 1, [3, 2, 1]), (1, 0, [1, 1, -1, 1])]:
            with self.assertRaises(ValueError):
                moment_bounds(2, [edge], [u, u])
        for args in ({"bits": 0}, {"bits": True}, {"max_cells": 1}):
            with self.assertRaises(ValueError):
                moment_bounds(2, [], [u], **args)
        with self.assertRaises(ValueError):
            moment_bounds(1, [], [u])
        with self.assertRaisesRegex(ValueError, "budget"):
            moment_bounds(2, [(0, 2, [1]*4), (1, 2, [1]*4)], [u]*3, max_cells=4)
