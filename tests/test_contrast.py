from fractions import Fraction as F
import itertools
import unittest

from rattle_evolve.contrast import bound, lower_row, _exp_lower, _SCALE, _SLACK, _links, _tree


class ContrastTests(unittest.TestCase):
    def test_public_row(self):
        flat = lower_row([1, 3], [0, 0], [1, 1])
        self.assertEqual(flat.missing, 0)
        self.assertEqual(flat.lower, (flat.scale//4, 3*flat.scale//4))
        out = lower_row([1, 3], [1, -2], [0, -2])
        self.assertEqual(out.scale, flat.scale)
        self.assertEqual(out.missing, out.scale - sum(out.lower))
        # First probability is e/(e+3). Enclose it independently.
        term = total = F(1)
        for j in range(1, 51):
            term /= j
            total += term
        high = total + term/50
        self.assertLessEqual(F(out.lower[0], out.scale), total/(total+3))
        self.assertGreaterEqual(F(out.lower[0]+out.missing, out.scale), high/(high+3))
        self.assertLess(F(out.missing, out.scale), F(1,10**25))
        for bad in [([1, 0], [0, 0], [0, 0]), ([1, 1], [0], [0, 0]),
                    ([1, 1], [0, 0], [0, 0.0])]:
            with self.assertRaises((TypeError, ValueError)):
                lower_row(*bad)

    def test_exact_unequal_counts_and_gauges(self):
        out = bound([1, 3], [0, 0], [[0, 0]]*4)
        self.assertEqual((out.deficit, out.radius), (0, 0))
        self.assertEqual(out.edges, ((0, 1, F(3, 4)),))
        rows = [[v, v] for v in (0, F(-2, 3), 1000, -10**20)]
        self.assertEqual(bound([1, 3], [7, 7], rows), out)

    def test_independent_series(self):
        for x in map(F, ["0", "1e-60", "1/3", "12", "127.999", "128", "129"]):
            term = total = F(1)
            for i in range(1, 551):
                term *= x/i
                total += term
            tail = term*x/551/(1-x/552)
            low = _exp_lower(x)
            self.assertLessEqual(low, _SCALE / (total + tail))
            self.assertGreaterEqual(low + _SLACK, _SCALE / total)

    def test_all_column_orders(self):
        pairs = [(0, 2), (2, 1), (1, 3), (3, 0)]
        values = set()
        for order in itertools.permutations(range(4)):
            rows = [[0 if j in pair else 500 for j in order] for pair in pairs]
            out = bound([1]*4, [0]*4, iter(rows))
            self.assertTrue(out.within(F(1, 10**20)))
            self.assertEqual(len(out.edges), 3)
            values.add(out.radius)
        self.assertEqual(len(values), 1)

    def test_parallel_paths(self):
        # No single edge exceeds 3, but every separating cut has weight 6.
        weights = [[0,3,3], [3,0,3], [3,3,0]]
        self.assertEqual(sorted(w for i,j,w in _tree(_links(weights))), [6,6])

    def test_unresolved(self):
        out = bound([1,1], [0,1], [[0,500], [500,0]])
        self.assertIsNone(out.radius)
        self.assertFalse(out.within(10))

    def test_strict(self):
        out = bound([1,1], [0,0], [[0,0],[0,0]], error=F(1,8))
        self.assertFalse(out.within(F(1,4)))
        self.assertFalse(out.within(out.radius))
        self.assertTrue(out.within(F(1,3)))
        with self.assertRaises(TypeError):
            out.within(0.3)

    def test_shapes_and_exact_types(self):
        n, f, rows = [1,1], [0,0], [[0,0],[0,0]]
        for args in [([1], [0], [[0]]), ([1,True], f, rows), ([0,2], f, rows),
                     (n, "00", rows), (n, [0.0,0], rows), (n, f, rows[:1]),
                     (n, f, rows+rows), (n, f, [f,[1]]), (n, f, [f,[False,1]]),
                     (n, {0,1}, rows), (n, f, [f,{0:1,1:0}]), (n, f, rows, -1)]:
            with self.subTest(args=args), self.assertRaises((TypeError, ValueError)):
                bound(*args)
