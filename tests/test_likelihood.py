from fractions import Fraction as Q
from itertools import product
import math
import unittest

from rattle_evolve.likelihood import compare


def example():
    return dict(bias=[(1,Q(1,3)),(1,3)], weights=[(999999999,1),(999999,1)],
                omitted=[False,True], new_bias=(1,1), new_weights=(999999999,1), odds=Q(1,10000))


class TestLikelihood(unittest.TestCase):
    def test_opposite_decisions(self):
        x = compare(**example())
        self.assertEqual(x.fit_gap,0)
        self.assertEqual(x.total_gap,Q(1,5000))
        self.assertLess(x.trial_tv,Q(1,10000))
        self.assertGreater(x.fixed_spread,250)
        self.assertLess(x.uniform_spread,2)
        self.assertTrue(all(type(y) is Q for y in vars(x).values()))

    def test_direct_product_and_unequal_normalizers(self):
        # Two observed points, two disjoint new labels. Compute product TV directly.
        data = example()
        data.update(new_bias=[1,9],odds=Q(1,10))
        result = compare(**data)
        def trial(uniform):
            layers = []
            for masses,add in [([Q(3,4),Q(1,4)],Q(1,10)),([Q(1,4),Q(3,4)],Q(9,10))]:
                vec = masses + ([add/2,add/2] if uniform else [add,0])
                layers.append([x/(1+add) for x in vec])
            return [x*y for x,y in product(*layers)]
        p,q = trial(False),trial(True)
        self.assertEqual(sum(abs(a-b) for a,b in zip(p,q))/2,result.trial_tv)
        self.assertGreaterEqual(result.total_gap, math.log(1.1*1.9))
        self.assertEqual(p[:2],q[:2])
        self.assertEqual(p[4:6],q[4:6])

    def test_four_draws_three_labels(self):
        r = compare([(1,1)]*4, [(1,1,1)]*4, [False]*4, (1,2), (1,2,3), Q(1,2))
        def prob(sequence, uniform):
            p = Q(1)
            for i, label in enumerate(sequence):
                added = Q(1,3) if i < 2 else Q(1,2)
                if label < 4:
                    p *= (1-added)/4
                else:
                    p *= added/3 if uniform else added * int(label == 4)
            return p
        exact = sum(abs(prob(s,True)-prob(s,False)) for s in product(range(7), repeat=4))/2
        self.assertEqual(r.trial_tv,exact)
        self.assertEqual(r.fixed_spread,1)
        self.assertEqual(r.uniform_spread,1)

    def test_direct_spread_and_repeated_observations(self):
        data = example()
        data.update(bias=[(1,),(1,),(1,)], omitted=[False,False,True],
                    weights=[(2,1),(2,1),(1,2)], new_weights=(3,1), new_bias=(1,), odds=1)
        r = compare(**data)
        def spread(f,g):
            a = (Q(4,9)+f)/(Q(5,9)+f)
            b = (Q(2,9)+g)/(Q(4,9)+g)
            return max(a/b,b/a)
        self.assertEqual(r.fixed_spread,spread(Q(3,4),Q(1,4)))
        self.assertEqual(r.uniform_spread,spread(Q(1,2),Q(1,2)))
        self.assertEqual(r.fit_gap,0)
        self.assertEqual(r.total_gap,3)

    def test_imbalanced_offer_vs_grid(self):
        data = example()
        data.update(bias=[(1,2),(1,5)])
        result = compare(**data)
        def loglik(q):
            return math.log(q*(1-q)/(2*q+5*(1-q)))
        fitted = (1/3)/(1/3+1/6)
        best = max(loglik(i/1000) for i in range(1,1000))
        self.assertGreater(result.fit_gap,0)
        self.assertLessEqual(best-loglik(fitted),result.fit_gap)

    def test_validation(self):
        for key,x in [
            ("odds",0),("odds",True),("odds",.1),("new_bias",(1,)),("new_bias",(2,1)),
            ("weights",[(1,2)]),("weights",[(1,),(1,)]),("weights",[(1,2),(1,)]),
            ("new_weights",(1,-1)),("omitted",[True,True]),("omitted",[0,1]),
            ("omitted",[True]),("bias",[]),("bias",[(1,),(1,0)]),
            ("bias",[(1,2),(1,2),(1,2)]),("bias",[(1,2),(2,3)]),("new_weights",(1,)),
        ]:
            with self.subTest(key=key,x=x), self.assertRaises((TypeError,ValueError)):
                compare(**{**example(),key:x})
