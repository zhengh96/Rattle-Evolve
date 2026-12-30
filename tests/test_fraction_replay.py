import json
from pathlib import Path
import subprocess
import sys
from tempfile import TemporaryDirectory
import unittest


class Replay(unittest.TestCase):
    def run_file(self, body, *flags, product="def check(x): return x > 0", setup=""):
        with TemporaryDirectory() as temp:
            client = Path(temp)/"test_client.py"
            client.write_text("import unittest\nfrom fractions import Fraction as F\n"
                              "import product\n"+setup+"\nclass Example(unittest.TestCase):\n"
                              "    def test_case(self):\n        "+body+"\n", encoding="utf-8")
            (Path(temp)/"product.py").write_text(product+"\n",encoding="utf-8")
            cmd = [sys.executable, "-B"]
            if sys.flags.isolated:
                cmd.append("-I")
            return subprocess.run(cmd+["-m","rattle_evolve.fraction_replay",str(client),
                                       "--target","product",*flags],capture_output=True,text=True)

    def test_pair(self):
        call = "x=F(2,3); self.assertIs(type(x),F); self.assertTrue(product.check(x))"
        baseline = self.run_file(call,"--baseline")
        self.assertEqual(baseline.returncode,0,baseline.stderr)
        risky = self.run_file(call)
        self.assertEqual(risky.returncode,1,risky.stderr)
        self.assertEqual(json.loads(risky.stdout)["lines"],[1])
        clean = self.run_file(call,product="from operator import index\ndef check(x): return index(x.numerator)>0")
        self.assertEqual(clean.returncode,0,clean.stderr)
        self.assertEqual(json.loads(clean.stdout)["injected"],1)

    def test_no_evidence(self):
        for call in ("self.assertTrue(product.check(1))","self.assertFalse(product.check(F(1)))",
                     "x=F(2,3); self.assertTrue(x>0)"):
            self.assertEqual(self.run_file(call).returncode,2)

    def test_loading_failures(self):
        for setup in ("import missing_replay_module", "raise SystemExit(0)", "if"):
            result = self.run_file("pass", setup=setup)
            self.assertEqual(result.returncode,2)
            self.assertFalse(json.loads(result.stdout)["success"])

    def test_only_successful_tests_can_confirm_reach(self):
        for setup,body in (
            ("product.check(F(1))", "pass"),
            ("", "product.check(F(1)); self.skipTest('fixture')\n    def test_other(self): pass"),
            ("", "pass\n    @unittest.expectedFailure\n    def test_expected(self):\n"
                 "        product.check(F(1)); self.fail()"),
        ):
            p = self.run_file(body,setup=setup,product="def check(x): return bool(x)")
            self.assertEqual(p.returncode,2,p.stdout)
            self.assertFalse(json.loads(p.stdout)["reached"])

    def test_shadowed_import_and_local_name(self):
        p = self.run_file("F=lambda n: saved(n); product.check(F(1))",setup="saved=F")
        self.assertEqual(p.returncode,2)
        p = self.run_file("_replay_fraction=lambda x:x; product.check(F(1))")
        self.assertEqual(p.returncode,1,p.stderr)
