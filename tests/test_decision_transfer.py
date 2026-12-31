"""Exercise the portable skill in both the checkout and the installed share tree."""
import itertools
import json
from pathlib import Path
import random
import runpy
import subprocess
import sys
import unittest


SCRIPT = (Path(__file__).resolve().parents[1] / "skills" / "check-decision-transfer"
          / "scripts" / "select_cases.py")


def case(name, cost, *answers, source="recorded"):
    return {"id": name, "source": source, "cost": cost, "expected": True,
            "answers": {str(i): v for i, v in enumerate(answers)}}


def payload(rows, n=2):
    return {"alternatives": list(map(str, range(n))), "cases": rows}


class DecisionTransfer(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        cls.select = staticmethod(runpy.run_path(str(SCRIPT))["select_cases"])

    def test_absent_and_unknown(self):
        out = self.select(payload([case("first", 0, True, None)]))
        self.assertEqual(out["unresolved"], ["0", "1"])
        self.assertEqual(out["selected"], [])
        self.assertEqual(self.select(payload([]))["unresolved"], ["0", "1"])

    def test_synthetic_does_not_become_an_observation(self):
        rows = [case("control", 1, False, True),
                case("probe", 1, None, False, source="synthetic")]
        out = self.select(payload(rows))
        self.assertEqual(out["unresolved"], [])
        self.assertEqual(out["recorded_unresolved"], ["1"])
        self.assertEqual(out["witness"], {"0": "control", "1": "probe"})
        self.assertEqual(out["cost"], 2)

    def test_all_subsets(self):
        rng = random.Random(200)
        for _ in range(60):
            rows = [case(str(j), rng.randrange(6),
                         *(rng.choice([True, False, None]) for _ in range(5))) for j in range(8)]
            rng.shuffle(rows)
            def hits(row):
                return {i for i, v in row["answers"].items() if v is False}
            possible = set.union(*(hits(r) for r in rows))
            def key(r):
                return sum(t["cost"] for t in r), len(r), sorted(t["id"] for t in r)
            best = min(key(r) for j in range(9) for r in itertools.combinations(rows, j)
                       if set().union(*(hits(t) for t in r)) == possible)
            out = self.select(payload(rows, 5))
            self.assertEqual((out["cost"], len(out["selected"]), out["selected"]), best)
            self.assertEqual(set(out["witness"]), possible)

    def test_bad_input(self):
        row = case("x", 1, True, False)
        for change in ({"expected": 1}, {"expected": None}, {"cost": True}, {"cost": -1},
                       {"id": ""}, {"answers": {"0": 1, "1": False}}, {"answers": {}},
                       {"source": "unsure"}, {"extra": 1}):
            with self.assertRaises(ValueError):
                self.select(payload([row | change]))
        for data in (payload([row, row]), payload([], 17), payload([], 0),
                     {"alternatives": ["r","r"], "cases": []}):
            with self.assertRaises(ValueError):
                self.select(data)

    def test_cli(self):
        doc = payload([case("a", 0, True, False)])
        def run(text):
            return subprocess.run([sys.executable, "-IB", str(SCRIPT)], text=True,
                                  input=text, capture_output=True, timeout=10)
        self.assertEqual(json.loads(run(json.dumps(doc)).stdout), self.select(doc))
        for text in ('{"alternatives":["x"],"cases":[],"cases":[]}', '{'):
            bad = run(text)
            self.assertNotEqual(bad.returncode, 0)
            self.assertEqual(bad.stdout, "")
