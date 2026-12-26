"""Enumerate the missing tails independently of the count formula."""
from fractions import Fraction
from itertools import product
import unittest

from rattle_evolve.roster import first_window


class RosterTests(unittest.TestCase):
    def test_readme(self):
        counts = first_window(3, [("a", 4, 4), ("b", 1, 1), ("c", 2, None)])
        self.assertEqual((counts.missed, counts.hit, counts.unresolved), (1, 1, 1))
        self.assertEqual(counts.fractions, (Fraction(1, 3), Fraction(2, 3)))

    def test_all_completions(self):
        prefixes = [p for n in range(4) for p in product((0, 1), repeat=n)]
        for a, b in product(prefixes, repeat=2):
            for k in range(1, 4):
                observations = [(key, len(p), p.index(1)+1 if any(p) else None)
                                for key, p in (("x", a), ("y", b))]
                counts = first_window(k, iter(observations))
                possible = {int(not any((a+x)[:k])) + int(not any((b+y)[:k]))
                            for x in product((0, 1), repeat=max(k-len(a), 0))
                            for y in product((0, 1), repeat=max(k-len(b), 0))}
                self.assertEqual(possible, set(range(counts.missed, 3-counts.hit)))
                self.assertEqual(counts.fractions,
                                 (Fraction(min(possible), 2), Fraction(max(possible), 2)))

    def test_no_origins_or_duplicate_origin(self):
        for rows in ([], [("a", 1, None), ("a", 4, 2)]):
            with self.assertRaises(ValueError):
                first_window(2, rows)

    def test_invalid_observations(self):
        for row in [("", 1, None), ("  ", 3, 2), (1, 1, None), ("x", -2, None),
                    ("x", True, 1), ("x", 1, True), ("x", 2, 3), ("x", 0, 0)]:
            with self.assertRaises(ValueError):
                first_window(1, [row])
        for k in [0, -1, True, 2.0]:
            with self.assertRaises(ValueError):
                first_window(k, [("x", 1, 1)])
