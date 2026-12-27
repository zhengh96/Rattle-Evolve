import unittest
from fractions import Fraction as F
from itertools import combinations, product
from math import comb, prod

from rattle_evolve.grouped import Policy, verify


def contest(m):
    def choose(xs):
        p = [F(0)] * len(xs)
        for group in combinations(range(len(xs)), m):
            top = max(xs[i] for i in group)
            winners = [i for i in group if xs[i] == top]
            for i in winners:
                p[i] += F(1, comb(len(xs), m) * len(winners))
        return tuple(p)

    return choose


def predict(rule, world):
    # Only one joint observation and the required number of other pilots.
    mean = sum(w * p * y for w, law in world for (x, y), p in law.items())
    result = F(0)
    for w, law in world:
        pilots = {
            x: sum(p for (i, _), p in law.items() if x == i) for x in rule.alphabet
        }
        for rest in product(rule.alphabet, repeat=rule.width - 1):
            mass = w * prod(pilots[t] for t in rest)
            for (x, y), p in law.items():
                result += mass * p * rule.value(x, y, rest, mean)
    return result


class TestLaws(unittest.TestCase):
    def test_coordinate_aliases(self):
        law = {(0, -1): F(1, 4), (0, 1): F(1, 4), (1, 0): F(1, 2)}
        a = ((1, {range(0, -2, -1): F(1, 2), **law}),)
        b = ((1, {range(2): F(1, 2), **law}),)
        for first, second in [(a, b), (b, a)]:
            with self.assertRaisesRegex(ValueError, "duplicate"):
                verify(2, contest(2), first, second, 2)

    def test_changing_arity(self):
        for k in range(2, 7):
            for m in range(2, k + 1):
                rule = Policy((-1, 2), k, contest(m))
                self.assertEqual((rule.degree, rule.width), (m - 1, min(k, m + 1)))
                a, b = rule.witness()
                results = verify(k, contest(m), a, b, rule.width)
                self.assertEqual(results, (predict(rule, a), predict(rule, b)))
                self.assertEqual(sum(results), 0)
                with self.assertRaisesRegex(ValueError, "different joint"):
                    verify(k, rule.probabilities, a, b, rule.width + 1)

    def test_minimal_example(self):
        def far(xs):
            z = [abs(len(xs) * x - sum(xs)) for x in xs]
            return tuple(F(int(x == max(z)), z.count(max(z))) for x in z)

        def mix(active):
            return tuple(
                (F(freq, 7), {(0, 0): 1 - p, (1, F(7 * b, 3)): p})
                for freq, p, b in zip([3, 3, 1], [F(1, 4), F(1, 2), F(3, 4)], active)
            )

        a, b = mix([1, 0, 1]), mix([0, 1, 0])
        self.assertEqual(verify(3, far, a, b, 3), (F(1, 378), -F(1, 504)))
        with self.assertRaises(ValueError):
            verify(3, far, a, a, 3)
        with self.assertRaises(ValueError):
            verify(3, far, a, b[:-1], 3)
        with self.assertRaises(ValueError):
            verify(3, far, a, ((1, {(0, 0): 1}),), 3)
        with self.assertRaises(ValueError):
            verify(3, lambda _: (1, 0, 0), a, b, 3)
