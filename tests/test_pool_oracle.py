from fractions import Fraction as F
from itertools import combinations, combinations_with_replacement, permutations, product
import unittest

from rattle_evolve.pool import optimize


def max_energy(row, h):
    # A binary row restricts to a doubly stochastic matrix on its support.
    # Enumerate permutations. Averaging with the transpose preserves energy
    # and makes each candidate reversible.
    support = [i for i, m in enumerate(row) if m]
    return max(sum((h[i] - h[j]) ** 2 for i, j in zip(support, order)) * F(1, 2)
               for order in permutations(support))


class TestPoolOracle(unittest.TestCase):
    def test_binary_closed_form(self):
        tiny = F(1, 2**80)
        for rows in ([(1, 1)], [(3, 5)], [(1, 0), (0, 4), (2, 1), (1, 3)],
                     [(1, tiny), (tiny, 1)], [(F(1, 7), F(3, 8)), (0, 2)]):
            with self.subTest(rows=rows):
                result = optimize(rows)
                a, b = map(sum, zip(*rows))
                # Maximize each off-diagonal flow. The nonconstant mode
                # then has eigenvalue 1 - sum(flow) * (1/a + 1/b).
                caps = [min(row) for row in rows]
                gap = sum(caps) * (F(1) / a + F(1) / b)
                self.assertEqual(result.ratio, 2 / gap - 1)
                self.assertEqual(result.potential, (0, 1 / gap))
                self.assertEqual([flow.get((0, 1), 0) for flow in result.flows], caps)

    def test_connected_binary_rows_on_three_states(self):
        # Labelled rows already cover each choice of singleton as state 0.
        choices = [r for r in product((0, 1), repeat=3) if any(r)]
        for size in (1, 2, 3):
            for rows in combinations_with_replacement(choices, size):
                edges = {(i, j) for r in rows for i, j in combinations(range(3), 2)
                         if r[i] and r[j]}
                if len(edges) >= 2:
                    with self.subTest(rows=rows):
                        self.check_three(list(rows))

    def check_three(self, rows):
        result = optimize(rows)
        self.assertIsInstance(result.ratio, F)
        self.assertEqual(len(result.flows), len(rows))
        total = {(0, 1): F(0), (0, 2): F(0), (1, 2): F(0)}
        for row, flow in zip(rows, result.flows):
            slack = list(row)
            for (i, j), mass in flow.items():
                self.assertIn((i, j), total)
                self.assertGreaterEqual(mass, 0)
                total[i, j] += mass
                slack[i] -= mass
                slack[j] -= mass
            self.assertGreaterEqual(min(slack), 0)

        # Upper bound from the returned feasible chain, solving its grounded
        # two-by-two Poisson equation independently in original mass units.
        a, b, c = map(sum, zip(*rows))
        p0 = F(a, a + b + c)
        u, v = b * p0, c * p0
        x, y, z = total[0, 1], total[0, 2], total[1, 2]
        det = x*y + x*z + y*z
        self.assertGreater(det, 0)
        h1 = ((y + z)*u + z*v) / det
        h2 = ((x + z)*v + z*u) / det
        upper = u*h1 + v*h2
        self.assertEqual(result.potential, (0, h1, h2))

        # At this potential every feasible selector has inverse energy
        # at least 2 <rhs,h> - max_flow <h,L_flow h>.
        lower = 2 * upper - sum(max_energy(r, (0, h1, h2)) for r in rows)
        self.assertEqual(lower, upper)
        self.assertEqual(result.ratio, 2 * upper / (u + v) - 1)
