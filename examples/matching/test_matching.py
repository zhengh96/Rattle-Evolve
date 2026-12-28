from fractions import Fraction as F
from itertools import permutations, product
import unittest

from matching import Audit, audit


def enumerate_losses(y, table):
    n = len(y)
    pairs = list(permutations(range(n), 2))

    def loss(i, j, k):
        return (table[i][k] - y[j]) ** 2

    own = sum(loss(i, j, i) for i, j in pairs) / F(len(pairs))
    target = sum(loss(i, j, j) for i, j in pairs) / F(len(pairs))
    distinct = sum(loss(*t) for t in permutations(range(n), 3)) / F(n*(n-1)*(n-2))
    shuffled = [sum(loss(i, j, p[i]) for i, j in pairs) for p in permutations(range(n))]
    return Audit(own, target, distinct, sum(shuffled) / F(len(shuffled)*len(pairs)))


class Matching(unittest.TestCase):
    def test_reversal(self):
        y = (0, 0, 1)
        rows = [(2, 2, 0), (2, 2, 0), (2, 2, 1)]
        self.assertEqual(audit(y, rows), Audit(2, 3, F(5, 3), F(20, 9)))

    def test_random_records(self):
        totals = [F(0)] * 4
        for y in product(range(2), repeat=3):
            mass = F(2**y.count(0), 27)
            table = [[yi if yk else 2 for yk in y] for yi in y]
            for k, v in enumerate(audit(y, table)):
                totals[k] += mass*v
        self.assertEqual(totals, [F(20,9), F(26,9), F(58,27), F(196,81)])

    def test_ambiguous_inputs(self):
        row = [2, 1, 0]
        for obj in (dict(enumerate(row)), set(row), bytes(row), bytearray(row)):
            with self.assertRaises(TypeError):
                audit(obj, [row]*3)
            with self.assertRaises(TypeError):
                audit(row, [row, obj, row])
        with self.assertRaises(TypeError):
            audit(row, dict(enumerate([row]*3)))

    def test_every_binary_three_run_table(self):
        for entries in product((0, 1), repeat=12):
            y = entries[:3]
            p = [entries[i:i+3] for i in (3, 6, 9)]
            self.assertEqual(audit(iter(y), map(iter, p)), enumerate_losses(y, p))

    def test_asymmetric_and_large(self):
        for n in (4, 5):
            y = [F(i-2, 3) for i in range(n)]
            x = [[F(4*i - j**2, 1+i+j) for j in range(n)] for i in range(n)]
            a = enumerate_losses(y, x)
            self.assertEqual(audit(y, x), a)
            off = 2**1024
            self.assertEqual(audit([v+off for v in y], [[z+off for z in r] for r in x]), a)
            self.assertEqual(audit(y[::-1], [r[::-1] for r in x[::-1]]), a)

    def test_incomplete(self):
        y = [1, 2, 3]
        for n, table in [(2, [[1,2]]*2), (3, [y]*2), (3, [y]*4),
                         (3, [y, y, [0]]), (3, [y, y, y+[1]])]:
            with self.assertRaises(ValueError):
                audit(y[:n], table)
        for bad in (True, 1.0, float('nan'), '2', None):
            with self.assertRaises(TypeError):
                audit([bad, 2, 3], [y]*3)
            with self.assertRaises(TypeError):
                audit(y, [y, y, [1, 2, bad]])


if __name__ == '__main__':
    unittest.main()
