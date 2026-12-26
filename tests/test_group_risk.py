"""Compare risk predictions with all possible samples of small finite arrays."""

from fractions import Fraction
from itertools import combinations, permutations, product
from statistics import mean
import unittest

from rattle_evolve.group_risk import Plan, audit


def enumerate_design(rows, plans, setup):
    """Average actual estimation errors, without using variance components."""
    target = mean(
        Fraction(value) for row in rows for value in row
    )
    errors = Fraction(0)
    costs = Fraction(0)
    peak = 0
    for plan in plans:
        squared_errors = []
        sample_costs = []
        for ordered in permutations(rows, len(plan.counts)):
            choices = [
                tuple(combinations(row, count))
                for row, count in zip(ordered, plan.counts, strict=True)
            ]
            for sample in product(*choices):
                estimate = sum(
                    weight * Fraction(sum(values), len(values))
                    for values, weight in zip(sample, plan.weights, strict=True)
                )
                squared_errors.append((estimate - target) ** 2)
                sample_costs.append(sum(setup + len(values) for values in sample))
        # Equiprobability holds within a plan, not across plans.
        errors += plan.chance * mean(squared_errors)
        costs += plan.chance * Fraction(sum(sample_costs), len(sample_costs))
        if plan.chance:
            peak = max(peak, max(sample_costs))
    return errors, costs, peak


class ExhaustiveGroupRiskTests(unittest.TestCase):
    def check_design(self, rows, setup, budget, plans):
        result = audit(len(rows), len(rows[0]), setup, budget, plans)
        mse, expected, maximum = enumerate_design(rows, plans, setup)
        self.assertEqual(result.expected_cost, expected)
        self.assertEqual(result.maximum_cost, maximum)
        self.assertLessEqual(maximum, budget)

        centers = [Fraction(sum(row), len(row)) for row in rows]
        center = mean(centers)
        variance = mean((x - center) ** 2 for row in rows for x in row)
        between = mean((c - center) ** 2 for c in centers)
        if variance:
            share = between / variance
            self.assertEqual(result.loss(share), mse / variance)
            self.assertLessEqual(mse / variance, result.worst)
        else:
            self.assertEqual(mse, 0)
        self.assertEqual(result.loss(0), result.within)
        self.assertEqual(result.loss(1), result.between)
        self.assertEqual(result.worst, max(result.between, result.within))
        return result

    def test_randomized_unequal_allocation(self):
        plans = (
            Plan(Fraction(2, 7), (2, 1), (Fraction(4, 3), Fraction(-1, 3))),
            Plan(Fraction(5, 7), (2, 3, 1), (Fraction(1, 6), Fraction(1, 3), Fraction(1, 2))),
        )
        for rows in (
            ((2, 5, -4, 9), (7, -2, 3, 1), (-1, 6, 7, 12)),
            ((-4,) * 4, (3,) * 4, (5,) * 4),
            ((-2, 0, 1, 1), (4, -4, 7, -7), (1, 2, 3, -6)),
            ((-3,) * 4,) * 3,
        ):
            with self.subTest(rows=rows):
                self.check_design(rows, 2, 12, plans)

    def test_census_in_one_group(self):
        plans = (Plan(1, (2, 1, 1), (Fraction(1, 2), Fraction(1, 4), Fraction(1, 4))),)
        self.check_design(((6, -1), (0, 8), (2, 2), (-8, -2)), 3, 14, plans)

    def test_full_census_has_zero_risk(self):
        plans = (Plan(1, (2,) * 4, (Fraction(1, 4),) * 4),)
        result = self.check_design(((0, 3), (1, -5), (4, 9), (-6, 2)), 1, 12, plans)
        self.assertEqual(result.worst, 0)

    def test_zero_probability_plan_is_checked_but_never_paid(self):
        plans = (Plan(1, (1,), (1,)), Plan(0, (3, 3), (1, 0)))
        rows = ((2, 1, 5), (0, 4, 8), (3, 1, 0))
        result = self.check_design(rows, 2, 10, plans)
        self.assertEqual(result.maximum_cost, 3)
        with self.assertRaises(ValueError):
            audit(3, 3, 2, 9, plans)
