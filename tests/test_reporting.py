"""Small exact checks by enumerating full decisions and coarse allocation policies."""
from fractions import Fraction as Q
from itertools import product
from random import Random
import unittest

from rattle_evolve.reporting import audit


def value(counts, labels, gains, budget):
    # Hull of deterministic policies, without sorting by conditional value.
    choices = list(dict.fromkeys(labels))
    points = set()
    for bits in product((0, 1), repeat=len(choices)):
        action = dict(zip(choices,bits))
        weights = [Q(n,sum(counts))*action[g] for g,n in zip(labels,counts)]
        points.add((sum(weights),sum(w*p for w,p in zip(weights,gains))))
    values = [v for u,v in points if u<=budget]
    for (a,x),(b,y) in product(points,repeat=2):
        if a<budget<b:
            values.append(x+(budget-a)*(y-x)/(b-a))
    return max(values)


class Reports(unittest.TestCase):
    def test_example(self):
        x = audit([3, 1, 4], ["small", "small", "large"])
        self.assertEqual(x.loss, Q(3,32))
        self.assertEqual(audit([3,1,4], ["a","b","c"]).loss,0)

    def test_all_deterministic_outcomes(self):
        rng = Random(49017)
        for _ in range(25):
            n = rng.randint(2,5)
            counts = [rng.randint(1,6) for _ in range(n)]
            labels = [str(rng.randrange(3)) for _ in counts]
            cert = audit(counts, labels)
            errors = []
            for outcome in product((0,1),repeat=n):
                b = Q(sum(x*y for x,y in zip(outcome,counts)),sum(counts))
                errors.append(b-value(counts, labels, outcome, b))
            self.assertEqual(max(errors),cert.loss)
            self.assertLessEqual(cert.loss,Q(1,4))
            hits = [int(i in cert.successes) for i in range(n)]
            self.assertEqual(cert.budget,Q(sum(counts[i] for i in cert.successes),sum(counts)))
            self.assertEqual(cert.loss,cert.budget-value(counts, labels,hits,cert.budget))
            self.assertEqual(audit([x*13 for x in counts],labels).loss,cert.loss)

    def test_fractional_outcomes(self):
        counts,labels = [1,3,2], ["a","a","b"]
        limit = audit(counts,labels).loss
        for outcomes in product((0,Q(1,2),1),repeat=3):
            for k in range(7):
                b = Q(k,6)
                gap = value(counts,range(3),outcomes,b)-value(counts,labels,outcomes,b)
                self.assertTrue(0<=gap<=limit)

    def test_groups_must_share_one_price(self):
        cert = audit([2,2,1,5],["a","a","b","b"])
        self.assertEqual(cert.loss, Q(3,20))
        self.assertLess(cert.loss,Q(11,60))
        with self.assertRaises(OverflowError):
            audit([1,1,1,2],["a","a","b","b"],max_states=6)
        self.assertEqual(audit([1,1,1,2],["a","a","b","b"],max_states=7),
                         audit([1,1,1,2],["a","a","b","b"]))

    def test_invalid_and_budget(self):
        for weights,labels in [([],[]),([2],[]),([True],["x"]),([1.0],["x"]),
                               ([-1],["x"]),([0],["x"]),([1],[""])]:
            with self.assertRaises(ValueError):
                audit(weights,labels)
        with self.assertRaises(ValueError):
            audit([1],["a"],max_states=0)
        with self.assertRaises(OverflowError):
            audit([1,2,4],["a"]*3,max_states=7)
        self.assertEqual(audit([1,2,4],["a"]*3,max_states=8).loss,Q(12,49))
