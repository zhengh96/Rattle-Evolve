from itertools import combinations, product
from random import Random
import unittest

from rattle_evolve.cut_queries import plan


def histories(slots, counts, last):
    for pair in product(*(combinations(range(slots), m) for m in counts)):
        yield tuple(tuple(sum(i >= k for i in ids) for ids in pair)
                    for k in range(last+1))


def replies(path, questions):
    return tuple(path[k][axis] >= rank for k, axis, rank in questions)


class Queries(unittest.TestCase):
    def check_table(self, slots, counts, last, blocked):
        rule = plan(slots, counts, last, blocked)
        bits = [(cut, axis, r) for cut in range(1, last+1)
                for axis, m in enumerate(counts) for r in range(1, m+1)]
        rows = {}
        for path in histories(slots, counts, last):
            truth = any((k, *pair) in blocked for k, pair in enumerate(path))
            self.assertIs(rule.decide(replies(path, rule.questions)), truth)
            rows[replies(path, bits)] = truth
        # If a single bit flips the answer with all others fixed it is indispensable.
        expected = set()
        for values, truth in rows.items():
            for i, q in enumerate(bits):
                other = values[:i] + (not values[i],) + values[i+1:]
                if other in rows and rows[other] != truth:
                    expected.add(q)
        self.assertEqual(rule.questions, tuple(sorted(expected)))
        if len(rule.questions) <= 7:
            possible = {replies(p, rule.questions) for p in histories(slots, counts, last)}
            for ans in product((False, True), repeat=len(rule.questions)):
                if ans not in possible:
                    with self.assertRaises(ValueError):
                        rule.decide(ans)

    def test_exhaustive_two_slots(self):
        for counts in product(range(3), repeat=2):
            valid = sorted({(k, *p) for path in histories(2, counts, 2)
                            for k, p in enumerate(path)})
            for mask in range(1 << len(valid)):
                blocked = {q for i, q in enumerate(valid) if mask & (1 << i)}
                self.check_table(2, counts, 2, blocked)

    def test_joint_constraints_and_truncated_horizons(self):
        rng = Random(124)
        for _ in range(80):
            counts = rng.randrange(6), rng.randrange(6)
            last = rng.randrange(6)
            valid = sorted({(k, *p) for path in histories(5, counts, last)
                            for k, p in enumerate(path)})
            self.check_table(5, counts, last, {q for q in valid if rng.random() < .25})

    def test_end_cut_and_forced_hit(self):
        rule = plan(4, (3, 4), 2, [(2, 1, 2)])
        self.assertEqual(rule.questions, ((2, 0, 2),))
        self.assertTrue(rule.decide([False]))
        self.assertFalse(rule.decide([True]))
        forced = plan(4, (3, 4), 2, [(2, 1, 2), (2, 2, 2)])
        self.assertEqual(forced.questions, ())
        self.assertTrue(forced.decide([]))

    def test_invalid_inputs(self):
        for args in [(True, (1, 1), 1, []), (2, (-1, 0), 1, []), (3, (4, 0), 1, []),
                     (3, (1, 1), 4, []), (2, (1, 0), -1, []), (2, (0,), 1, []),
                     (3, (1, 2), 2, [(0, 1, 1)]), (3, (2, 1), 1, [(2, 1, 1)]),
                     (3, (1, 1), 2, [(1, True, 0)])]:
            with self.assertRaises((ValueError, TypeError)):
                plan(*args)
        rule = plan(4, (3, 4), 2, [(2, 1, 2)])
        for answers in ([1], [], [False, False], {False}):
            with self.assertRaises((ValueError, TypeError)):
                rule.decide(answers)
