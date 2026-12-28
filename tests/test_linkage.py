"""Brute force over both the experiment and the assignment of external labels."""

from fractions import Fraction as Q
from itertools import permutations, product
from unittest import TestCase

from rattle_evolve.linkage import compare

X = [(1, 1, 7), (2, 2, 2)]
A = [(0, 0, 3), (2, 2, 2)]
B = [(0, 0, 0), (1, 1, 1)]


def brute(values, scores, count, labels):
    trials = list(permutations(range(3)))
    losses = []
    for roles in product(trials, repeat=len(values)):
        chosen = sorted(range(len(values)), key=lambda i: -scores[i][roles[i][0]])[:count]
        loss = Q()
        for i, (j, k, _) in enumerate(roles):
            prediction = Q(values[i][j])
            if i in chosen:
                prediction = (prediction + Q(values[i][k])) / 2
            loss += (prediction - labels[i]) ** 2
        losses.append(loss / len(values))
    return sum(losses) / len(losses)


class TestLinkage(TestCase):
    def test_zero_slope_still_consumes_a_record(self):
        c = compare(X, A, B, 1)
        self.assertEqual(c.weights, (1, 0))
        self.assertEqual(c.intercept, Q(-11, 2))
        self.assertEqual(c.bounds([1, 10], {}), (Q(-9, 2), Q(9, 2)))
        self.assertEqual(c.bounds([1, 10], {1: 1}), (Q(9, 2),) * 2)
        self.assertEqual(c.bounds([1, 1, 10], {1: 1}), (Q(-9, 2), Q(9, 2)))

    def test_full_replay_with_extra_records_and_ties(self):
        values = [(-4, 2, 1), (Q(2, 3), 5, -1), (0.1, 2, 8)]
        first = [(1, 3, 1), (2, 3, 0), (1, 1, 3)]
        second = [(1, 3, 0), (0, 0, 1), (1, 3, 1)]
        records = [Q(-5, 3), 0, 0, 7]
        for count in range(4):
            c = compare(values, first, second, count)
            possible = {}
            for labels in set(permutations(records, 3)):
                delta = (brute(values, first, count, labels)
                         - brute(values, second, count, labels))
                self.assertEqual(c.value(labels), delta)
                possible[labels] = delta
            for known in ({}, {2: 0}, {0: 7, 1: 0}, {1: 0, 2: 0}):
                feasible = [v for y, v in possible.items()
                            if all(y[i] == z for i, z in known.items())]
                self.assertEqual(c.bounds(records, known), (min(feasible), max(feasible)))

    def test_bad_records_and_wrong_tables(self):
        c = compare(X, A, B, 1)
        for known in ({-1: 1}, {True: 1}, {2: 1}, {1.0: 1}, {0: 1, 1: 1},
                      {0: 11}, {1: False}, {1: float("inf")}, [(0, 1)]):
            with self.assertRaises(ValueError):
                c.bounds([1, 10], known)
        for records in ([1], [1, float("nan")], [1, True], "12"):
            with self.assertRaises(ValueError):
                c.bounds(records, {})
        for labels in ([1], [1, 2, 3], [False, 2]):
            with self.assertRaises(ValueError):
                c.value(labels)
        for args in ((X, A, B, True), (X, A, B[:1], 1), (X, A, B, 3), ([], [], [], 0)):
            with self.assertRaises(ValueError):
                compare(*args)
