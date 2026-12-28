"""Enumerate mark probabilities, including zero mass, instead of testing frequencies."""

import unittest
from fractions import Fraction as F
from itertools import product

from reuse import Result, bounded, retry, select, take


class ExactLaw(unittest.TestCase):
    def test_response_depends_on_other_state(self):
        from random import Random

        for method in [bounded, take]:
            total = 0
            for bank in product(range(2), repeat=2):
                rng = Random(8)
                ratio = lambda x: F(2 * x)
                if method is bounded:
                    out = bounded(bank, lambda: 1, ratio, rng, F(2))
                else:
                    out = take(
                        bank, lambda rng=rng: rng.randrange(2), lambda: 1, ratio, rng
                    )
                self.assertEqual(out.key, 1)
                total += F(1, 2) if out.index is None else bank[1 - out.index]
            self.assertEqual(total / 4, F(3, 8))

    def test_bounded(self):
        from random import Random

        rng = Random(7)
        ratio = lambda x: F(2 * x)
        self.assertEqual(bounded([0, 1], lambda: 1, ratio, rng, F(2)), Result(1, 1, 0))
        self.assertEqual(
            bounded([0, 0], lambda: 1, ratio, rng, F(2)), Result(1, None, 1)
        )
        for bound in [0.75, F(1, 2), F(1)]:
            with self.assertRaises(
                TypeError if isinstance(bound, float) else ValueError
            ):
                bounded([1], lambda: 1, ratio, rng, bound)

    def test_full(self):
        # Joint measures of the two branches. Model-free, finite alphabets.
        for p, q in [
            ((1, 2, 3), (2, 1, 3)),
            ((1, 1, 0), (0, 1, 3)),
            ((2, 1), (0, 3)),
            ((1, 0), (0, 1)),
            ((2, 1), (2, 1)),
        ]:
            p = [F(x, sum(p)) for x in p]
            q = [F(x, sum(q)) for x in q]

            def w(i, p=p, q=q):
                return q[i] / p[i] if p[i] else None

            def tuples(m, p=p):
                for xs in product([i for i, x in enumerate(p) if x], repeat=m):
                    mass = F(1)
                    for x in xs:
                        mass *= p[x]
                    yield xs, mass

            for m in (1, 2, 3, 4):
                old = [F(0)] * len(q)
                for bank, mass in tuples(m):
                    a = select(tuple(map(w, bank)))
                    self.assertLessEqual(sum(a), 1)
                    self.assertTrue(all(x >= 0 for x in a))
                    for i, y in enumerate(bank):
                        old[y] += mass * a[i]
                fresh = [F(0)] * len(q)
                for y, b in enumerate(q):
                    if b:
                        for xs, mass in tuples(m - 1):
                            fresh[y] += mass * b * retry(w(y), tuple(map(w, xs)))
                self.assertEqual([a + b for a, b in zip(old, fresh)], q)
                if m == 1:
                    self.assertEqual(old, list(map(min, p, q)))

    def test_first_valid_is_biased(self):
        # Four sites. Only one pair conflicts. Q starts uniformly.
        valid = [
            (x, y)
            for x, y in product(range(4), repeat=2)
            if x != y and {x, y} != {0, 1}
        ]
        p = F(sum(x == 0 for x, y in valid), len(valid))
        self.assertEqual(p, F(1, 5))
        self.assertNotEqual(p, F(1, 4))

    def test_joint_only(self):
        # Even P=Q fails the conditional contract on a known single observation.
        from random import Random

        y = take((0,), lambda: 0, lambda: 1, lambda x: F(1), Random(3))
        self.assertEqual(y, Result(0, 0, 0))
        self.assertEqual(
            take((0,), lambda: 0, lambda: 1, lambda i: None if i else F(0), Random(1)),
            Result(1, None, 1),
        )
        with self.assertRaises(ValueError):
            take((), lambda: 0, lambda: 1, lambda i: F(1), Random(1))
        for bad in [(F(-1),), (None,), (1.0,)]:
            with self.assertRaises(ValueError if isinstance(bad[0], F) else TypeError):
                select(bad)
        with self.assertRaises(ValueError):
            retry(F(0), (F(1),))

    def test_retry_path(self):
        # P(0)=1/4, Q(0)=1/2. From a zero-likelihood bank a fallback must reject
        # a low-ratio candidate before a high-ratio one can succeed.
        from random import Random

        candidates = iter((1, 0))

        def weight(x):
            return [F(2), F(1), F(0)][x]

        self.assertEqual(
            take([2], lambda: 2, lambda: next(candidates), weight, Random(1)),
            Result(0, None, 2),
        )


if __name__ == "__main__":
    unittest.main()
