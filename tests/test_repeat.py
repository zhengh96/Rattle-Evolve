"""Exact checks on small synthetic panels with three trials per item."""

import unittest
from fractions import Fraction as Q
from itertools import permutations, product

from rattle_evolve.repeat import evaluate


def enumerate_panel(values, priorities, budget):
    """Play every assignment of trials to roles, including a shuffled control."""
    n = len(values)
    rows = range(n)
    trials = range(3)
    counts = [[0] * 3 for _ in rows]
    purchases = [[0] * 3 for _ in rows]

    def buy(labels):
        order = sorted(rows, key=lambda i: (-Q(priorities[i][labels[i]]), i))
        return set(order[:budget])

    # After independent within-row shuffles, each pilot receives one of three
    # equally likely priority labels, even when some scores coincide.
    controls = [buy(labels) for labels in product(trials, repeat=n)]
    baseline = loss = shuffled = Q(0)
    games = 0
    for roles in product(permutations(trials), repeat=n):
        games += 1
        chosen = buy([pilot for pilot, _, _ in roles])
        errors = []
        for i, (pilot, repeat, target) in enumerate(roles):
            counts[i][pilot] += 1
            purchases[i][pilot] += int(i in chosen)
            x, y, z = (Q(values[i][j]) for j in (pilot, repeat, target))
            errors.append(((x - z) ** 2, ((x + y) / 2 - z) ** 2))

        def score(selection):
            return sum(errors[i][i in selection] for i in rows) / n

        baseline += score(set())
        loss += score(chosen)
        shuffled += sum(map(score, controls)) / len(controls)

    probabilities = tuple(
        tuple(Q(purchases[i][j], counts[i][j]) for j in trials) for i in rows
    )
    return (
        baseline / games,
        loss / games,
        (baseline - shuffled) / games,
        (shuffled - loss) / games,
        probabilities,
    )


class RepeatTests(unittest.TestCase):
    def check_panel(self, values, priorities, budget):
        result = evaluate(values, priorities, budget)
        actual = (result.baseline, result.loss, result.between, result.within)
        for number in actual:
            self.assertIsInstance(number, Q)
        self.assertIsInstance(result.probabilities, tuple)
        for row in result.probabilities:
            self.assertIsInstance(row, tuple)
            for number in row:
                self.assertIsInstance(number, Q)
        self.assertEqual(
            (*actual, result.probabilities),
            enumerate_panel(values, priorities, budget),
        )
        return result

    def test_partial_ties_at_both_cutoffs(self):
        values = [[-3, 2, 7], [Q(1, 5), -2, 0], [5, 5, -1]]
        priorities = [[1, 0, 2], [1, 2, 2], [0, 1, 3]]
        for budget in (1, 2):
            with self.subTest(budget=budget):
                self.check_panel(values, priorities, budget)

    def test_purchasing_only_at_the_middle_trial_reverses_gain(self):
        values = ((-1, 0, 1), (4, 4, 4))
        priorities = ((0, 2, 0), (1, 1, 1))
        result = self.check_panel(values, priorities, 1)
        # At pilot zero the two other trials have opposite signs. Buying
        # raises the first item's squared error from 1 to 9/4 in either order.
        self.assertEqual(result.baseline, 1)
        self.assertEqual(result.loss, Q(29, 24))
        self.assertEqual(result.between, Q(1, 12))
        self.assertEqual(result.within, -Q(7, 24))
        self.assertEqual(result.probabilities, ((0, 1, 0), (Q(2, 3),) * 3))

    def test_constant_priorities_prefer_first_row(self):
        result = self.check_panel(((8, 8, 8), (3, 1, 6)), ((-4,) * 3,) * 2, 1)
        self.assertEqual(result.probabilities, ((1,) * 3, (0,) * 3))
        self.assertEqual(result.loss, result.baseline)
        self.assertEqual(result.within, 0)

    def test_exact_float_values_and_priority_order(self):
        # Binary64 0.1 is strictly larger than the rational 1/10.
        result = self.check_panel(
            ((0, 0, 0), (0.1, Q(1, 10), 0.1)),
            ((Q(1, 10),) * 3, (0.1,) * 3),
            1,
        )
        self.assertGreater(result.baseline, 0)
        self.assertEqual(result.probabilities[1], (1, 1, 1))

    def test_single_row_budgets(self):
        for budget in (0, 1):
            with self.subTest(budget=budget):
                result = self.check_panel(((2, -1, 7),), ((0, 4, -1),), budget)
                self.assertEqual(result.within, 0)
                self.assertEqual(result.probabilities, ((budget,) * 3,))

    def test_invalid_panels(self):
        valid = [(1, 2, 3)]
        with self.assertRaises(ValueError):
            evaluate([], [], 0)
        for invalid in (None, [], valid * 2, [None], [(1, 2)], [(1, 2, 3, 4)]):
            with self.subTest(invalid=invalid):
                with self.assertRaises(ValueError):
                    evaluate(invalid, valid, 0)
                with self.assertRaises(ValueError):
                    evaluate(valid, invalid, 0)

    def test_invalid_numbers(self):
        valid = [(1, 2, 3)]
        for number in (True, False, "1", None, float("nan"), float("inf"), -float("inf")):
            with self.subTest(number=number):
                invalid = [(1, 2, number)]
                with self.assertRaises(ValueError):
                    evaluate(invalid, valid, 1)
                with self.assertRaises(ValueError):
                    evaluate(valid, invalid, 1)
        for budget in (-1, 2, True, False, 1.0, Q(1), "1", None):
            with self.subTest(budget=budget):
                with self.assertRaises(ValueError):
                    evaluate(valid, valid, budget)


if __name__ == "__main__":
    unittest.main()
