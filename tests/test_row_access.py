"""Synthetic checks of what can be learned from every attempted draw."""
from fractions import Fraction as Q
from itertools import product
import math
import unittest

from rattle_evolve.row_access import audit, _rates, _first


class RowAccess(unittest.TestCase):
    def test_cutoff_including_equality(self):
        # A binary test with errors 1/5 has squared affinity at most 16/25.
        self.assertEqual(_first(Q(16,25),Q(16,25)),1)
        self.assertEqual(_first(Q(4,5),Q(16,25)),2)
        self.assertEqual(_first(Q(4,5),Q(16,25),Q(1,2)),0)
        self.assertGreater(_first(1-Q(1,10**16),Q(1,2)),10**15)

    def test_recompute_in_two_worlds(self):
        for a,b in product(range(1,6),repeat=2):
            p=[Q(a,16),1-Q(a,16)]
            q=[1-Q(b,16),Q(b,16)]
            h=[(y-x)/(y+x) for x,y in zip(p,q)]
            overlap=sum(2*x*y/(x+y) for x,y in zip(p,q))
            j=min(sum(x*(1-z*z) for x,z in zip(side,h)) for side in (p,q))
            t=Q(1,10)
            end,extra=_rates((overlap,j),t)
            for side,sign in ((p,-1),(q,1),([Q(1,3),Q(2,3)],0)):
                rows=[[x*(1+s*t*z/(1-overlap)) for x,z in zip(side,h)] for s in (-1,1)]
                if sign:
                    self.assertEqual([sum(r) for r in rows],[1-sign*t,1+sign*t])
                affinity=sum(math.sqrt(x*y) for x,y in zip(*rows))
                squared=affinity**2/float(sum(rows[0])*sum(rows[1]))
                self.assertLessEqual(float(end if sign else extra),squared+1e-14)

    def test_per_phase_and_extra_have_different_units(self):
        summary=(Q(1,50),Q(1,60))
        result=audit(summary,summary,tilt=Q(1,10),tolerance=Q(2,5),per_phase=100)
        self.assertGreater(result.endpoint_per_phase,100)
        self.assertGreater(result.extra_total,0)
        enough=audit(summary,summary,tilt=Q(1,10),tolerance=Q(2,5),
                     per_phase=result.endpoint_per_phase)
        self.assertEqual(enough.extra_total,0)
        weaker=audit((summary[0],0),summary,tilt=Q(1,10),tolerance=Q(2,5),per_phase=100)
        self.assertLess(weaker.endpoint_per_phase,result.endpoint_per_phase)
        self.assertLessEqual(weaker.extra_total,result.extra_total)

    def test_monotone_weaker_evidence(self):
        for h in range(1,8):
            for j in range(h+1):
                t=Q(1,10)
                strong=_rates((Q(h,10),Q(j,10)),t)
                weak=_rates((Q(h+1,10),Q(max(0,j-1),10)),t)
                self.assertTrue(all(x>=y for x,y in zip(strong,weak)))

    def test_invalid_or_uninformative_bounds(self):
        good=(Q(1,4),0)
        kw=dict(tilt=Q(1,10),tolerance=Q(1,3),per_phase=5)
        for bad in ((0,0),(Q(9,10),0),(1,0),(Q(1,4),Q(1,2)),(Q(1,3),-1),
                    (0.1,0),(True,0),(Q(1,4),)):
            with self.assertRaises(ValueError):
                audit(bad,good,**kw)
        for key,val in [('tilt',0),('tilt',1),('tolerance',Q(1,2)),('tolerance',-1),
                        ('per_phase',True),('per_phase',-2),('failure',Q(1,2)),('failure',0)]:
            with self.assertRaises(ValueError):
                audit(good,good,**(kw|{key:val}))

    def test_hidden_sampler_seed_changes_the_experiment(self):
        # For the same uniform input, the middle region discloses the world.
        # Two ordinary iid rows have TV 1/2. Seeing the seeds gives TV 3/4.
        p,q=Q(1,4),Q(3,4)
        law=lambda x:[x*x,x*(1-x),(1-x)*x,(1-x)**2]
        self.assertEqual(sum(abs(a-b) for a,b in zip(law(p),law(q)))/2,Q(1,2))
        self.assertEqual(1-(1-(q-p))**2,Q(3,4))
