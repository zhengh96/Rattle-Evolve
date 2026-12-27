import itertools
import unittest
from fractions import Fraction as Q

from rattle_evolve.headroom import audit


class EarlyDecision(unittest.TestCase):
    def test_late_result(self):
        bits = (1, 1, 1, 0, 0, 1)
        arrivals = (1, 3, 2, 5, 4, 6)
        old = audit(bits, arrivals, (), required=5, risk=Q(1, 4))
        self.assertEqual(old, (Q(7, 64), False, 5, 3))
        new = audit(bits, arrivals, ((3, 3),), required=5, risk=Q(1, 4))
        self.assertEqual(new, (Q(11, 64), True, 3, 3))
        with self.assertRaises(ValueError):
            audit(bits, arrivals, ((2, 2),), required=5, risk=Q(1, 4))

    def test_invalid(self):
        for bits, arrivals, rule, need in [
            ((1, 0), (1, 1), (), 1), ((0,), (0,), (), 1),
            ((1, 0), (1,), (), 1), ((True,), (1,), (), 1),
            ((1,), (True,), (), 1), ((1,), (1,), ((2, 1),), 1),
            ((0,), (1,), ((1, 0),), 1), ((0,), (1,), (), True),
            ((1,), (1,), (), 0), ((), (), (), 1),
        ]:
            with self.assertRaises((TypeError, ValueError)):
                audit(bits, arrivals, rule, required=need, risk=Q(4, 5))
        for p, risk in [(0, 1), (Q(3, 4), Q(1, 2)), (.5, Q(3, 4)), (1, 0)]:
            with self.assertRaises((TypeError, ValueError)):
                audit((1,), (1,), (), required=1, null=p, risk=risk)

    def test_combining_individual_witnesses_is_unsafe(self):
        args = (1,) * 7, tuple(range(1, 8))
        looks = ((3, 3), (5, 4), (7, 5))
        for look in looks:
            self.assertLessEqual(audit(*args, (look,), required=6, risk=Q(1, 4)).risk, Q(1, 4))
        self.assertEqual(audit(*args, looks, required=6, risk=Q(1, 2)).risk, Q(37, 128))
        with self.assertRaises(ValueError):
            audit(*args, looks, required=6, risk=Q(1, 4))

    def test_exhaustive(self):
        # Enumerate every allowed union at n=4. Force decisions by tabulating
        # every completion, independently of the boundary calculation.
        n, required, p, level = 4, 3, Q(1, 3), Q(1, 3)
        bits = list(itertools.product((0, 1), repeat=n))
        rules = set()
        for cuts in itertools.product(*(range(1, k+2) for k in range(1, n+1))):
            extra = tuple((k, b) for k, b in enumerate(cuts, 1) if b <= k)
            yes = tuple(sum(x) >= required or any(sum(x[:k]) >= b for k, b in extra)
                        for x in bits)
            mass = sum(p**sum(x) * (1-p)**(n-sum(x)) for x, on in zip(bits, yes) if on)
            if mass <= level:
                rules.add((extra, yes, mass))
        self.assertGreater(len({item[1] for item in rules}), 1)
        for order in itertools.permutations(range(1, n+1)):
            for j, x in enumerate(bits):
                possible = [list(range(len(bits)))]
                for i in order:
                    possible.append([a for a in possible[-1] if x[i-1] == bits[a][i-1]])
                bounds = set()
                first = n
                for extra, yes, mass in rules:
                    t = next(t for t, ids in enumerate(possible) if len({yes[a] for a in ids}) == 1)
                    first = min(first, t)
                    result = audit(x, order, extra, required=required, null=p, risk=level)
                    self.assertEqual(result[:3], (mass, yes[j], t))
                    bounds.add(result.earliest)
                self.assertEqual(bounds, {first})
