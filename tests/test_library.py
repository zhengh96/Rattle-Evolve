"""The same discovery surface must work from a checkout and a clean installation."""
from importlib import import_module
import json
import subprocess
import sys
import unittest

import rattle_evolve


def invoke(*args):
    return subprocess.run([sys.executable, "-B", "-m", "rattle_evolve", *args],
                          text=True, capture_output=True, timeout=15)


class Library(unittest.TestCase):
    def test_recipients_can_find_the_entry_and_result(self):
        self.assertIn("python -m rattle_evolve", rattle_evolve.__doc__)
        result = json.loads(invoke("--show", "roster", "--json").stdout)
        self.assertIn("counts.fractions", result["guide"])
        self.assertIn("first_window(", result["signature"])

    def test_catalog(self):
        p = invoke("--json")
        self.assertEqual(p.returncode, 0, p.stderr)
        doc = json.loads(p.stdout)
        self.assertEqual(doc["version"], rattle_evolve.__version__)
        entries = doc["capabilities"]
        self.assertEqual(len(entries), 11)
        from rattle_evolve.examples import EXAMPLES
        self.assertEqual(set(entries), set(EXAMPLES))
        for name, item in entries.items():
            with self.subTest(name=name):
                self.assertEqual(set(item), {"question", "entry", "requires", "avoid"})
                self.assertTrue(all(isinstance(v, str) and v.strip() for v in item.values()))
                module = import_module(f"rattle_evolve.{name}")
                self.assertTrue(callable(getattr(module, item["entry"])))
                detail = invoke("--show", name)
                self.assertEqual(detail.returncode, 0, detail.stderr)
                self.assertIn(item["requires"], detail.stdout)
                self.assertIn(item["avoid"], detail.stdout)
                self.assertIn("#", detail.stdout)

    def test_offline_checks(self):
        p = invoke("--check", "--json")
        self.assertEqual(p.returncode, 0, p.stderr)
        self.assertEqual(json.loads(p.stdout)["passed"], sorted(json.loads(invoke("--json").stdout)["capabilities"]))
        self.assertEqual(json.loads(invoke("--check", "pairing", "--json").stdout)["passed"], ["pairing"])

    def test_user_supplied_paths_cannot_select_guides(self):
        for option in ("--check", "--show"):
            self.assertNotEqual(invoke(option, "../README").returncode, 0)
