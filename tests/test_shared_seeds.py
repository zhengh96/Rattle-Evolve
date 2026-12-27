import unittest
from fractions import Fraction as F
from itertools import product

from rattle_evolve.shared_seeds import plan


def recurrence(probs, k):
    # Direct convolution of independent seed indicators.
    v = [F(1)] + [F(0)] * k
    for q in probs:
        v = [v[0]*q] + [v[j]*q + v[j-1]*(1-q) for j in range(1, k+1)]
    return sum(v)


def enumeration(cap, k, costs, risk):
    # s=1/4, t=1/2. Evaluate the three attainable laws separately.
    feasible = []
    for f, r, h in product(range(cap+1), repeat=3):
        n = f+r+h
        if n > cap:
            continue
        chance = max(recurrence([a]*f + [b]*r + [min(a,b)]*h, k)
                     for a,b in ((F(2,3), F(2,3)), (F(1), F(4,7)), (F(4,7), F(1))))
        if chance <= risk:
            feasible.append((sum(c*m for c,m in zip(costs,(f,r,h))), n, f, r, h))
    return min(feasible, default=None)


class TestSharedSeeds(unittest.TestCase):
    def test_example_and_cap(self):
        case = dict(ceiling=F(1,10), target=F(2,5), exceptions=2, risk=F(1,8))
        p = plan(**case, costs=(4,4,5), max_seeds=40)
        self.assertEqual((p.forward,p.reverse,p.shared,p.cost), (2,2,10,66))
        self.assertEqual((p.each_required,p.total_required), (12,14))
        self.assertIsNone(plan(**case, costs=(4,4,5), max_seeds=13))
        constrained = plan(**case, costs=(2,2,9), max_seeds=17)
        self.assertEqual((constrained.forward,constrained.reverse,constrained.shared), (5,5,7))

    def test_every_integer_design(self):
        for k, costs in product(range(4), ((1,2,1),(1,2,4),(2,3,4),(4,2,5),(1,1,2))):
            with self.subTest(k=k,costs=costs):
                best = enumeration(7,k,costs,F(1,2))
                p = plan(F(1,4),F(1,2),k,costs=costs,max_seeds=7,risk=F(1,2))
                if best is None:
                    self.assertIsNone(p)
                else:
                    self.assertEqual((p.cost,p.forward+p.reverse+p.shared,p.forward,p.reverse,p.shared),best)

    def test_risk_equality(self):
        for k in range(5):
            # At the center the tail on k+2 seeds is exactly the permitted risk.
            a = recurrence([F(2,3)]*(k+2), k)
            kw = dict(costs=(2,3,2), max_seeds=k+2)
            self.assertIsNotNone(plan(F(1,4),F(1,2),k,risk=a,**kw))
            self.assertIsNone(plan(F(1,4),F(1,2),k,risk=a-F(1,10**30),**kw))
            self.assertIsNone(plan(F(1,4),F(1,2),k+2,risk=a,**kw))

    def test_prices_cannot_change_after_validation(self):
        class Changing(tuple):
            reads = 0

            def __iter__(self):
                self.reads += 1
                return iter((-9, 5, 7) if self.reads > 2 else (1, 1, 1))

        with self.assertRaises(TypeError):
            plan(F(1,4), F(1,2), 0, costs=Changing((1,1,1)), max_seeds=10)

    def test_validation(self):
        kw = dict(ceiling=F(1,4),target=F(1,2),exceptions=0,costs=(1,1,1),max_seeds=10)
        for field, bad in [('ceiling',.25),('target',True),('risk',float('nan')),
                           ('max_seeds',False),('exceptions',F(1)),('costs',(True,1,1))]:
            with self.subTest(field=field), self.assertRaises(TypeError):
                plan(**{**kw,field:bad})
        for field, bad in [('ceiling',0),('ceiling',F(1,2)),('target',1),('risk',1),
                           ('risk',0),('exceptions',-1),('costs',(1,0,1)),('max_seeds',-1)]:
            with self.subTest(field=field), self.assertRaises(ValueError):
                plan(**{**kw,field:bad})
        self.assertIsNone(plan(**{**kw,'max_seeds':0}))
