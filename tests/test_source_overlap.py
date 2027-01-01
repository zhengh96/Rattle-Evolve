"""Exercise the skill in a checkout or an installed share tree."""

import itertools
import json
import random
import runpy
import subprocess
import sys
import unittest
from pathlib import Path

SCRIPT = (
    Path(__file__).resolve().parents[1]
    / "skills/check-source-overlap/scripts/panels.py"
)


def row(name, change, *units):
    return {"id": name, "delta": change, "units": list(units)}


class Panels(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        cls.audit = staticmethod(runpy.run_path(str(SCRIPT))["audit"])

    def test_direct_exposure_then_largest_not_maximal(self):
        rows = [
            row("old", 7, "z", "x"),
            row("hub", -100, "x", "y"),
            row("a", 3, "x", "x"),
            row("b", 2, "y"),
        ]
        result = self.audit({"cases": rows, "exposed": ["z"]})
        self.assertEqual(result["excluded"], ["old"])
        self.assertEqual(result["never_in_largest"], ["hub"])
        self.assertEqual(result["low"], {"ids": ["a", "b"], "delta": 5})
        self.assertEqual(result["high"], result["low"])

    def test_exhaustive(self):
        rng = random.Random(982)
        for _ in range(120):
            cases = [
                row(
                    str(i),
                    rng.randint(-3, 3),
                    *rng.choices("abcdefg", k=rng.randint(1, 3)),
                )
                for i in range(rng.randint(1, 8))
            ]
            keep = [c for c in cases if "g" not in c["units"]]
            options = []
            for size in range(1, len(keep) + 1):
                panels = []
                for group in itertools.combinations(keep, size):
                    units = [u for c in group for u in set(c["units"])]
                    if len(set(units)) == len(units):
                        panels.append(
                            (sum(c["delta"] for c in group), [c["id"] for c in group])
                        )
                if panels:
                    options = panels
            out = self.audit({"cases": cases[::-1], "exposed": ["g"]})
            self.assertEqual(out["eligible"], len(keep))
            self.assertEqual(out["size"], len(options[0][1]) if options else 0)
            self.assertEqual(out["panels"], len(options))
            self.assertEqual(
                out["never_in_largest"],
                sorted(
                    {c["id"] for c in keep} - {i for _, ids in options for i in ids}
                ),
            )
            for k, choice in [("low", min), ("high", max)]:
                if not options:
                    self.assertIsNone(out[k])
                else:
                    delta = choice(x for x, _ in options)
                    self.assertEqual(
                        out[k],
                        {
                            "delta": delta,
                            "ids": min(ids for x, ids in options if x == delta),
                        },
                    )

    def test_no_support_and_limits(self):
        out = self.audit({"cases": [row("a", -1, "u")], "exposed": ["u"]})
        self.assertIsNone(out["low"])
        self.assertIsNone(out["high"])
        self.assertEqual(out["panels"], 0)
        rows = [row(str(i), 10**40, str(i // 2)) for i in range(120)]
        out = self.audit({"cases": rows, "exposed": []})
        self.assertEqual(
            (out["size"], out["panels"], out["high"]["delta"]), (60, 2**60, 60 * 10**40)
        )
        with self.assertRaisesRegex(ValueError, "component"):
            self.audit(
                {"cases": [row(str(i), 0, "x") for i in range(21)], "exposed": []}
            )

    def test_refuse_incomplete_and_ambiguous(self):
        a = row("a", 1, "z")
        for data in [
            None,
            {"cases": [a]},
            {"exposed": "z", "cases": [a]},
            {"cases": [a], "exposed": [""]},
            *[
                {"cases": rows, "exposed": []}
                for rows in (
                    [],
                    [a, a],
                    [{}],
                    [row(" ", 1, "z")],
                    [row("a", 1)],
                    [row("a", True, "z")],
                    [row("a", 1.0, "z")],
                    [row("a", 1, None)],
                    [row("a", 1, " y")],
                    [dict(a, units="a")],
                    [dict(a, weight=1)],
                )
            ],
        ]:
            with self.assertRaises((ValueError, TypeError)):
                self.audit(data)

    def test_cli(self):
        def run(text):
            return subprocess.run(
                [sys.executable, "-IO", str(SCRIPT)],
                input=text,
                check=False,
                text=True,
                capture_output=True,
            )

        ok = run(json.dumps({"cases": [row("A", 0, "b")], "exposed": []}))
        self.assertEqual(json.loads(ok.stdout)["size"], 1)
        for t in [
            '{"cases":[{"id":"a","delta":1,"units":["x"]}],"exposed":["x"],"exposed":[]}',
            "[]",
            "{",
        ]:
            bad = run(t)
            self.assertNotEqual(bad.returncode, 0)
            self.assertFalse(bad.stdout)
