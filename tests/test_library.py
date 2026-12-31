"""The same discovery surface must work from a checkout and a clean installation."""
from importlib import import_module
from importlib.metadata import version
import json
from pathlib import Path
import subprocess
import sys
import unittest

import rattle_evolve


def invoke(*args):
    flags = "-IB" if sys.flags.isolated else "-B"
    return subprocess.run([sys.executable, flags, "-m", "rattle_evolve", *args],
                          text=True, capture_output=True, timeout=15)


class Library(unittest.TestCase):
    def test_runtime_version_matches_distribution(self):
        root = Path(rattle_evolve.__file__).resolve().parents[1]
        if (root / "pyproject.toml").is_file():
            if sys.version_info < (3, 11):
                import tomli as tomllib
            else:
                import tomllib
            with (root / "pyproject.toml").open("rb") as stream:
                expected = tomllib.load(stream)["project"]["version"]
        else:
            expected = version("rattle-evolve")
        self.assertEqual(rattle_evolve.__version__, expected)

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
        self.assertEqual(len(entries), 66)
        self.assertEqual(entries["work_cut"]["entry"], "find_cut")
        self.assertEqual(entries["panels"]["entry"], "options")
        self.assertEqual(entries["coverage"]["entry"], "bounds")
        self.assertEqual(entries["prefix"]["entry"], "bound")
        self.assertEqual(entries["readout"]["entry"], "compare")
        self.assertEqual(entries["pool"]["entry"], "optimize")
        self.assertEqual(entries["remaining"]["entry"], "first_rejection")
        self.assertEqual(entries["fit_stress"]["entry"], "check")
        self.assertEqual(entries["row_access"]["entry"], "audit")
        self.assertEqual(entries["label_path"]["entry"], "finite")
        self.assertEqual(entries["reported"]["entry"], "solve")
        self.assertEqual(entries["retained"]["entry"], "regimes")
        self.assertEqual(entries["shared_blocks"]["entry"], "certify")
        self.assertEqual(entries["paired_variance"]["entry"], "plan")
        self.assertEqual(entries["fixed_truth"]["entry"], "first_rejection")
        self.assertEqual(entries["allocation"]["entry"], "fit")
        self.assertEqual(entries["flow"]["entry"], "witness")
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

    def test_preview_links_each_catalog_entry_once(self):
        from rattle_evolve.__main__ import _GUIDES, guide

        result = invoke("--json")
        self.assertEqual(result.returncode, 0, result.stderr)
        entries = json.loads(result.stdout)["capabilities"]
        expected = [f"[{name}]({_GUIDES.get(name, (name,))[0]}.md)" for name in entries]
        links = []
        for block in guide("preview").split("\n\n"):
            lines = block.splitlines()
            if not lines or lines[0] != "| Question | Module | Essential distinction |":
                continue
            self.assertEqual(lines[1], "|---|---|---|")
            for row in lines[2:]:
                question, link, distinction = (cell.strip() for cell in row.strip("|").split("|"))
                self.assertTrue(question.endswith("?") and distinction, row)
                links.append(link)
        self.maxDiff = None
        self.assertCountEqual(links, expected)

    def test_paired_entry_discoverable_without_scanning_guide(self):
        from inspect import signature
        from rattle_evolve.pooling import paired_excess
        for options in ((), ("--show", "pooling")):
            result = json.loads(invoke(*options, "--json").stdout)
            self.assertEqual(result["capabilities"]["pooling"]["entry"], "excess")
            companion, = result["related"]["pooling"]
            self.assertEqual(companion["entry"], "paired_excess")
            module, entry = companion["callable"].rsplit(".", 1)
            self.assertIs(getattr(import_module(module), entry), paired_excess)
            self.assertIn("positive means worse", companion["returns"])
            self.assertIn("mean over pilots", companion["returns"])
            self.assertEqual(companion["signature"], "paired_excess" + str(signature(paired_excess)))
            self.assertIn("left minus right", companion["requires"])
            self.assertIn("pairing", companion["avoid"])
        self.assertNotIn("related", json.loads(invoke("--show", "bar", "--json").stdout))
        self.assertIn("paired_excess(", invoke("--show", "pooling").stdout)

    def test_stride_two_discovery(self):
        for options in ((), ("--show","refresh")):
            result = json.loads(invoke(*options, "--json").stdout)
            companion, = result["related"]["refresh"]
            self.assertEqual(companion["callable"], "rattle_evolve.refresh.stride_two")
            self.assertIn("prior", companion["signature"])
            self.assertIn("joint independence", companion["returns"])
        self.assertIn("stride_two(", invoke("--show", "refresh").stdout)

    def test_research_guides(self):
        titles = {
            "clean": ["How much must I check before accepting a binary total?"],
            "shared_seeds": ["How many independent seeds do I need before ruling out a two-way signal?"],
            "headroom": ["Could an earlier decision have saved enough work?"],
            "joint": ["Can one linear readout work across all conditions?"],
            "discount": ["Which costs should get the same proportional reduction?"],
            "retarget": ["Can an old sampler meet a second-moment limit after the target changes?"],
            "flow": ["Can a cheaper label move lose on a combination of states?"],
            "common_step": ["Can one correction improve predictions on two targets?"],
            "strata": ["Can old totals rule out a stratified sampling budget?"],
            "enclosure": ["Can archived pair distances rule out a common open ball?"],
            "rare": ["Can the audit detect a rare failure?"],
            "return_bound": ["Can a different score extract more from the same binary records?"],
            "proposal": ["How many conditional inputs can we drop?"],
            "count_gap": ["Can later running means identify a missing count?"],
            "grouped": ["Which pilot records must stay linked?"],
            "mixed": ["Can separate archives answer a new selection question?"],
            "coverage": ["Will every requested label appear?"],
            "work_cut": ["Could changing the work values rescue a Bennett comparison?"],
            "panels": ["Which measurement panel should I buy first?"],
            "visits": ["Which simultaneous visits can a table still identify?"],
            "continuation": ["Which of three runs should we finish?"],
            "archive": ["How much can archiving change a future MBAR fit?"],
            "frame_support": ["Could these frames yield the reported free energies?"],
            "cut_queries": ["Which gaps in a record matter for this decision?"],
            "recheck": ["How much of a historical prediction must we recheck?"],
            "judge": ["Does a revised distribution predict independent observations better?"],
            "inspection": ["Can we stop verifying predictions early?"],
            "retention": ["What can a fixed-size archive answer later?"],
            "budget": ["Can a pair of populations meet both sampling budgets?"],
            "tilt": ["Can both directions describe one equilibrium pair?"],
            "refresh": ["When a Gibbs label forgets and remembers"],
            "conditional": ["Taking expectations after solving a nonlinear equation"],
            "group_risk": ["How much error can a grouped sampling plan incur?"],
            "contrast": ["From residuals to a simultaneous error bound for finite MBAR"],
            "pool": ["Can changing the selection rule meet a variance target?"],
            "readout": ["Will a new heat bath help every planned reading?"],
            "pooling": ["When does a fixed historical contribution help?"],
            "prefix": ["Can selecting from a pool dilute dependence on earlier draws?"],
            "profile_box": ["Where can the minimum of a balanced logistic sum occur?",
                            "A sharp ratio condition for nonintegral totals"],
            "linkage": ["Can missing links reverse a repeat decision?"],
            "stopped": ["Reusing rejection runs stopped at fixed success counts"],
            "likelihood": ["Can excellent fits disagree about a missing region?"],
            "carryover": ["Did the calculator respond to the new setting?"],
            "midpoint": ["Buying fewer fresh draws at a geometric midpoint"],
            "repeat": ["When buying another measurement can hurt"],
        }
        for name, expected in titles.items():
            with self.subTest(name=name):
                result = invoke("--show", name, "--json")
                self.assertEqual(result.returncode, 0, result.stderr)
                detail = json.loads(result.stdout)
                entry = detail["capabilities"][name]["entry"]
                self.assertTrue(detail["signature"].startswith(entry + "("))
                headings = [line[2:] for line in detail["guide"].splitlines() if line.startswith("# ")]
                self.assertEqual(headings, expected)

    def test_offline_checks(self):
        p = invoke("--check", "--json")
        self.assertEqual(p.returncode, 0, p.stderr)
        self.assertEqual(json.loads(p.stdout)["passed"], sorted(json.loads(invoke("--json").stdout)["capabilities"]))
        self.assertEqual(json.loads(invoke("--check", "pairing", "--json").stdout)["passed"], ["pairing"])

    def test_user_supplied_paths_cannot_select_guides(self):
        for option in ("--check", "--show"):
            self.assertNotEqual(invoke(option, "../README").returncode, 0)
