from fractions import Fraction as Q
from statistics import mean, pvariance
import unittest

from rattle_evolve.judge import Run, audit


def crps(x, y):
    """Independent calculation using the expected distance identity."""
    def distance(a, b):
        return sum(Q(w)*v*abs(i-j) for i,w in a.items() for j,v in b.items()) / (
            sum(a.values())*sum(b.values()))
    return distance(x, y) - distance(x, x)/2


def matchings(runs):
    if not runs:
        yield Q(0)
        return
    a = runs[0]
    for j,b in enumerate(runs[1:], 1):
        for rest in matchings(runs[1:j]+runs[j+1:]):
            yield (rest + crps(a.before,b.pilot) - crps(a.after,b.pilot)
                   + crps(b.before,a.pilot) - crps(b.after,a.pilot))


class JudgeTest(unittest.TestCase):
    def test_self_comparison_reverses(self):
        runs = [Run(str(i), {0:1, 1:1}, {z:1}, {z:1}) for i,z in enumerate([0,0,1,1])]
        self.assertEqual(crps(runs[0].before, runs[0].pilot), Q(1,4))
        result = audit(iter(runs))
        self.assertEqual(result.mean, Q(-5,12))
        self.assertEqual(result.by_run, (Q(-5,12),)*4)
        self.assertEqual(result.pairing_variance, Q(2,9))

    def test_distances_and_reciprocal_assignments(self):
        for n in range(2,9):
            runs = [Run(str(i), {-2:1, i:2}, {Q(1,2):i+1, 5:3},
                        {-i:Q(1,3), 9:i}) for i in range(n)]
            result = audit(runs)
            actual = tuple(mean(crps(a.before,b.pilot)-crps(a.after,b.pilot)
                                for b in runs if b != a) for a in runs)
            self.assertEqual(result.by_run, actual)
            self.assertEqual(result.mean, mean(actual))
            if n%2:
                self.assertIsNone(result.pairing_variance)
            else:
                values = [x/n for x in matchings(runs)]
                self.assertEqual(result.mean, mean(values))
                self.assertEqual(result.pairing_variance, pvariance(values))

    def test_balanced_by_origin_and_excludes_own_pilot(self):
        a = Run("a", {1:1}, {0:1}, {0:3})
        b = Run("b", {0:1}, {0:1}, {0:1000})
        c = Run("c", {0:1}, {0:1}, {1:1})
        self.assertEqual(audit([a,b,c]).by_run, (0,0,0))
        self.assertEqual(audit([a,b]).by_run, (1,0))

    def test_invalid(self):
        a = Run("a", {0:1}, {0:1}, {0:1})
        for rows in ([], [a], [a,a], [a,Run(" ",{1:1},{1:1},{1:1})]):
            with self.assertRaises(ValueError):
                audit(rows)
        for bad in ({0:0},{},{0:2,1:-1},{0:False},{0:1.0},{.1:1},{0:float("nan")}):
            with self.assertRaises((TypeError,ValueError)):
                audit([a,Run("b", {1:1}, bad, {1:1})])
