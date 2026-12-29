"""Compare every selected state with an exhaustive sum, including rare events."""
from decimal import Decimal as D, localcontext
from itertools import combinations, product
import json
from pathlib import Path
import random
import subprocess
import sys
import unittest

if __package__:
    from .odds import evaluate, read
else:
    from odds import evaluate, read

HERE = Path(__file__).resolve().parent
SOLVER = None


def direct(model):
    energy = model["unary"]
    bias = model.get("log10_bias", [[0]*len(u) for u in energy])
    with localcontext() as ctx:
        ctx.prec = 80
        mass = [[D(0), D(0)] for _ in model["queries"]]
        for state in product(*(range(len(u)) for u in energy)):
            e = sum(D(energy[i][s]) for i,s in enumerate(state))
            e += sum(D(table[state[i]][state[j]]) for i,j,table in model["pairs"])
            field = sum(D(bias[i][s]) for i,s in enumerate(state))
            w = (-e).exp() * D(10)**field
            for row,(i,s) in zip(mass,model["queries"]):
                row[int(state[i]==s)] += w
        return [(a/b).log10() for b,a in mass]


class Check(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        if SOLVER is None:
            raise RuntimeError("run test_odds.py with the path of the compiled solver")

    def check(self, model, depth, cutoff):
        result = evaluate(SOLVER, model, depth=depth, cutoff=cutoff)
        for entry,exact in zip(result["answers"],direct(model),strict=True):
            lo,hi = map(D,entry["log10_odds"])
            self.assertTrue(lo<=exact<=hi,(lo,exact,hi))
            if depth>=len(model["unary"])-1 and cutoff==0:
                self.assertLess(hi-lo,D("1e-9"))

    def test_near_tie_in_pivot_choice(self):
        # The middle contribution can vanish between two opposing terms.
        model = dict(unary=[[0, 0], [-10, 0, 10]],
                     pairs=[[0, 1, [[10, D("6e-16"), -10], [10, 0, -10]]]],
                     queries=[[1, 1]])
        result = evaluate(SOLVER, model, depth=1, cutoff=0)
        lo, hi = map(D, result["answers"][0]["log10_odds"])
        self.assertTrue(lo <= direct(model)[0] <= hi)
        self.assertEqual(result["pivots"], [1, 1])

    def test_single_rare_state(self):
        self.check(dict(unary=[[0,90,175]],pairs=[],queries=[[0,2]]),0,0)
        self.check(dict(unary=[[0,0]],pairs=[],queries=[[0,0]]),0,0)

    def test_energy_origin_and_overflow(self):
        self.check(dict(unary=[[-250, -235, 0]], pairs=[], queries=[[0, 2]]), 0, 0)
        self.check(dict(unary=[[10000, 10001]], pairs=[], queries=[[0, 0]]), 0, 0)
        with self.assertRaises(ValueError):
            evaluate(SOLVER, dict(unary=[[0, 10000]], pairs=[], queries=[[0, 0]]))
        for v in (D("1e500"), D("1e-71")):
            with self.assertRaises(ValueError):
                evaluate(SOLVER, dict(unary=[[v, v]], pairs=[], queries=[[0, 0]]))
        # Equal common shifts cancel exactly even at the input precision limit.
        tied = dict(unary=[[D("1e70")]*2], pairs=[], queries=[[0,1]])
        lo, hi = evaluate(SOLVER, tied)["answers"][0]["log10_odds"]
        self.assertTrue(D(lo) <= 0 <= D(hi))

    def test_cancelling_log_scales(self):
        # The large terms cancel before exponentiation.
        e = 2302585092994045684017991454684364207601101488628772976033328
        model = dict(unary=[[D("0e71"), e]], log10_bias=[[0,D("1e60")]],
                     pairs=[], queries=[[0,0]])
        with localcontext() as ctx:
            ctx.prec = 120
            exact = D(e)/D(10).ln()-D("1e60")
        lo,hi = map(D,evaluate(SOLVER,model)["answers"][0]["log10_odds"])
        self.assertTrue(lo <= exact <= hi and hi-lo < D("1e-10"))

    def test_exhaustive(self):
        rng = random.Random(93)
        for _ in range(6):
            sizes = [rng.randint(2,5) for _ in range(4)]
            def row(m):
                return [D(rng.randint(-35,35))/16 for _ in range(m)]
            pairs = [[i,j,[row(sizes[j]) for _ in range(sizes[i])]]
                     for i,j in combinations(range(4),2)]
            model = dict(unary=list(map(row,sizes)),pairs=pairs,
                         log10_bias=list(map(row,sizes)),queries=[[2,1],[0,0]])
            for depth,cutoff in [(0,0),(2,0.003),(3,0)]:
                self.check(model,depth,cutoff)

    def test_bad_input(self):
        for bad in (dict(queries=[[0,True]]),dict(unary=[[1]]),dict(unary=[[0,0.1]]),
                    dict(queries=[[0,1],[0,0]]),dict(pairs=[[0,0,[[0,0],[0,1]]]]),
                    dict(log10_bias=[[0]]),dict(extra=1),dict(unary=[[0,D("NaN")]])):
            model=dict(unary=[[0,1]],pairs=[],queries=[[0,1]])
            with self.assertRaises(ValueError):
                evaluate(SOLVER, model|bad)
        for buf in (b"",bytes([1,2]),bytes([1,6]),bytes([1,2])+bytes(16)):
            self.assertNotEqual(subprocess.run([SOLVER,"0"],input=buf,capture_output=True).returncode,0)

    def test_example(self):
        path = HERE/"example.json"
        self.check(read(path),2,0)
        response = subprocess.check_output(
            [sys.executable,"-IB",HERE/"odds.py",SOLVER,path],text=True)
        self.assertEqual(len(json.loads(response)["answers"]),2)


if __name__=="__main__":
    if len(sys.argv) != 2:
        raise SystemExit("usage: python test_odds.py /path/to/odds-check")
    SOLVER = Path(sys.argv[1]).resolve()
    del sys.argv[1]
    unittest.main()
