from fractions import Fraction as Q
from itertools import product
from random import Random
import unittest

from rattle_evolve import midpoint as m


class Midpoint(unittest.TestCase):
    def test_acquisition_and_replay(self):
        # Fresh archives per repetition. Acceptance probabilities 1/2 and 1/4.
        # Normalized marks (4/5,1/5) and (1/5,4/5) give a uniform midpoint.
        rng = Random(118217)
        def acquire(i):
            t = 0
            x = []
            while len(x) < 2+i:
                t += 1
                if rng.randrange(2 if i==0 else 4)==0:
                    x.append(i if rng.randrange(5) else 1-i)
            return m.Run(t, tuple(x), tuple((Q(1,8),2)[z] for z in x))
        def fresh(k):
            return [rng.randrange(2) for _ in range(k)]
        hist = {w:0 for w in product(range(2),repeat=2)}
        for _ in range(16000):
            hist[m.sample(acquire(0),acquire(1),2,fresh,rng.randrange)] += 1
        for value in hist.values():
            self.assertLess(abs(value-4000),350)

    def test_coin_edges(self):
        # Odds 4 give acceptance 4/5. The boundary spans more than one chunk.
        cut = (4 << 32)//5
        for a,b in [(4,1),(1,4),(40,10)]:
            self.assertTrue(m._thin(a,b,lambda n: cut-1))
            self.assertFalse(m._thin(a,b,lambda n: cut+1))
            self.assertTrue(m._thin(a,b,iter_pick([cut,0])))
            self.assertFalse(m._thin(a,b,iter_pick([cut,2**32-1])))
        self.assertTrue(m._thin(1,1,iter_pick([])))
        self.assertTrue(m._thin(1,1<<200,iter_pick([0]*4)))
        self.assertFalse(m._thin(1,1<<200,iter_pick([1])))

    def test_real_draws(self):
        left = m.Run(3,("a","b"),(1,1))
        right = m.Run(2,("c","d"),(1,1))
        calls = []
        def fresh(k):
            calls.append(k)
            return ["new"]*k
        x = m.sample(left,right,6,fresh,Random(20).randrange)
        self.assertEqual(len(calls),1)
        self.assertEqual(len(x),6)
        self.assertEqual(x[-calls[0]:],("new",)*calls[0])
        self.assertEqual(len(set(x[:-calls[0]])),6-calls[0])
        a = m.Run(1,("a",),(1,))
        b = m.Run(1,("b",),(1,))
        self.assertEqual(m.sample(a,b,1,fresh,iter_pick([0])),("a",))
        self.assertEqual(len(calls),1)
        self.assertEqual(m.sample(m.Run(1,("a",),(4,)),b,1,fresh,iter_pick([0,2**32-1])),("new",))
        self.assertEqual(calls[-1],1)

    def test_bad_records(self):
        for args in [(0,(),()),(1,(1,2),(1,2)),(2,(1,),()),(True,(1,),(1,)),
                     (1,(1,),(True,)),(1,(1,),(1.,)),(1,(1,),(0,)),(1,(1,),(-1,))]:
            with self.assertRaises(ValueError):
                m.Run(*args)
        x = m.Run(1,(1,),(1,))
        y = m.Run(1,(2,),(1,))
        with self.assertRaises(ValueError):
            m.sample(x,x,1,lambda k: (0,)*k,Random(22).randrange)
        for count in (False,-1,0,2.):
            with self.assertRaises(ValueError):
                m.sample(x,y,count,lambda k: (0,)*k,Random(22).randrange)
        for value in (-1,2,False,1.0):
            with self.assertRaises(ValueError):
                m.sample(x,y,1,lambda k: (0,)*k,lambda n: value)
        with self.assertRaises(ValueError):
            m.sample(x,y,2,lambda k: (),Random(22).randrange)

    def test_exact_equal_capacity_counterexample(self):
        # Independent two-atom model. Per-tick label odds 4:1, success always.
        out = {w:Q(0) for w in product(range(2),repeat=2)}
        stocked = out.copy()
        def walk(a,b,word,p):
            k = 2-len(word)
            if k==0:
                out[word] += p
                stocked[word] += p
                return
            if min(a,b)==0:
                for tail in product(range(2),repeat=k):
                    out[word+tail] += p/2**k
                return
            for i,z in product(range(2),repeat=2):
                q = Q((4,1)[i],5)*Q(4 if i==z else 1,5)
                r = (Q(8,17),Q(1))[z]
                walk(a-(i==0),b-(i==1),word+(z,),p*q*r)
                if r<1:
                    walk(a-(i==0),b-(i==1),word,p*q*(1-r))
        walk(2,2,(),Q(1))
        self.assertEqual(set(out.values()),{Q(1,4)})
        self.assertEqual(sum(v for x,v in stocked.items() if x[0]==0)/sum(stocked.values()),Q(7801,17627))


def iter_pick(xs):
    it = iter(xs)
    return lambda n: next(it)
