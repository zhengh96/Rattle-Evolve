"""Full observation oracle and partial observation identities."""
from fractions import Fraction as Q
from itertools import combinations, permutations, product
from statistics import mean
import unittest

from rattle_evolve.continuation import Run, compare


def direct(triple, target, choose):
    decisions = choose(tuple(run.pilot for run in triple))
    totals = [sum(r.final if r is chosen else r.pilot for r in triple) for chosen in triple]
    costs = [(Q(value, 3) - target) ** 2 for value in totals]
    return sum(p * c for p, c in zip(decisions, costs, strict=True)) - mean(costs)


def extremes(xs):
    distances = [abs(x - mean(map(Q, xs))) for x in xs]
    high = max(distances)
    return [Q(d == high, distances.count(high)) for d in distances]


def biased_order(xs):
    return (Q(1, 2), Q(1, 2), 0) if xs[0] > xs[1] else (0, 0, 1)


class Continuation(unittest.TestCase):
    def test_masks_against_direct_loss(self):
        for pilots in [(0, 1, 2, 4), (0, 0, 0, 0), (Q(1, 3), 1, 1, 5)]:
            runs = [Run(str(i), x, y) for i, (x, y) in
                    enumerate(zip(pilots, (3, -2, 0, 1), strict=True))]
            for rule in (extremes, biased_order):
                expected = mean(direct(t, ref.final, rule) for *t, ref in permutations(runs))
                for count in (2, 3, 4):
                    results = []
                    for done in combinations(range(4), count):
                        subset = [r if i in done else Run(r.origin, r.pilot)
                                  for i, r in enumerate(runs)]
                        score = compare(iter(subset), rule)
                        self.assertIs(type(score), Q)
                        self.assertEqual(compare(reversed(subset), rule), score)
                        if rule == extremes:
                            self.assertEqual(compare(subset), score)
                        results.append(score)
                    self.assertEqual(mean(results), expected)

    def test_same_batch_can_reverse_sign(self):
        fresh, reused = [], []
        for x in product((0, 1), repeat=4):
            a, b, c, d = (Run(str(i), v, 2 * v) for i, v in enumerate(x))
            fresh.append(compare([a, Run("b", b.pilot), Run("c", c.pilot), d]))
            reused.append(direct([a, b, c], Q(a.final + b.final + c.final, 3), extremes))
        self.assertEqual(mean(fresh), -Q(1, 18))
        self.assertEqual(mean(reused), Q(1, 18))

    def test_adding_a_pilot_selected_final_changes_the_expectation(self):
        frozen, extra = [], []
        for x in product((0, 1), repeat=4):
            a, b, c, d = (Run(str(i), v, 2 * v) for i, v in enumerate(x))
            last = Run(d.origin, d.pilot)
            hidden = Run(c.origin, c.pilot)
            frozen.append(compare([a, b, hidden, last]))
            extra.append(compare([a, b, c if c.pilot else hidden, last]))
        self.assertEqual(mean(frozen), -Q(1, 18))
        self.assertEqual(mean(extra), -Q(5, 54))

    def test_oversized_policy_stops_at_fourth_probability(self):
        def too_many(_):
            yield from (1, 0, 0, 0)
            raise AssertionError("consumed a fifth probability")

        with self.assertRaises(ValueError):
            compare([Run(str(i), i, i) for i in range(4)], too_many)

    def test_malformed_input(self):
        runs = [Run("a", 1, -1), Run("b", 1, 0), Run("c", 3), Run("d", 4)]
        for bad in (runs[:3], runs + [Run("e", 0)], runs[1:] + [Run("e", 4)],
                    runs[:3] + [Run("a", 2)], runs[:3] + [Run(" ", 1)]):
            with self.assertRaises(ValueError):
                compare(bad)
        for bad in (Run("z", True), Run("z", 0.125), Run("z", 0, False), 17):
            with self.assertRaises(TypeError):
                compare(runs[:3] + [bad])
        for invalid in ((1, 0), (0, 1, 0, 0), (-1, 1, 1), (0, 0, 0)):
            with self.assertRaises(ValueError):
                compare(runs, lambda _: invalid)
        with self.assertRaises(TypeError):
            compare(runs, lambda _: (0.5, 0.5, 0))
