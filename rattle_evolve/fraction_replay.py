"""Replay a trusted unittest file with marked integer components in Fraction calls."""

import argparse
import ast
from fractions import Fraction
import json
from pathlib import Path
import sys
from types import ModuleType
import unittest


def _marked(x, depth=4):
    if type(x) is Fraction:
        return type(x.numerator) is _Component or type(x.denominator) is _Component
    if depth and type(x) in (tuple, list, dict):
        items = x.values() if type(x) is dict else x
        return any(_marked(item, depth-1) for item in items)
    return False


class _Report:
    def __init__(self, target):
        self.target = target
        self.lines = set()
        self.injected = 0
        self.reached = False

    def observe(self, frame, event, arg):
        if event == "call" and frame.f_globals.get("__name__") == self.target:
            if any(_marked(x) for x in frame.f_locals.values()):
                self.reached = True
                sys.setprofile(None)

    def multiply(self, frame):
        while frame and frame.f_globals.get("__name__") == "fractions":
            frame = frame.f_back
        if frame and frame.f_globals.get("__name__") == self.target:
            self.lines.add(frame.f_lineno)

    def inject(self, value):
        if type(value) is not Fraction:
            return value
        q = Fraction(_Source(value.numerator), _Source(value.denominator))
        if not _marked(q):
            raise RuntimeError("this interpreter discarded the probe components")
        self.injected += 1
        return q


class _Component(int):
    def __mul__(self, other):
        _report.multiply(sys._getframe(1))
        return int.__mul__(self, other)

    __rmul__ = __mul__


class _Source(int):
    @property
    def numerator(self):
        return self

    def __mul__(self, other):
        return _Source(int(self)*other)

    def __floordiv__(self, other):
        return _Component(int(self)//other)


class _Constructors(ast.NodeTransformer):
    def __init__(self, tree):
        self.names = {alias.asname or alias.name for node in ast.walk(tree)
                      if isinstance(node, ast.ImportFrom) and node.module == "fractions"
                      for alias in node.names if alias.name == "Fraction"}

    def visit_Call(self, node):
        self.generic_visit(node)
        if isinstance(node.func, ast.Name) and node.func.id in self.names:
            wrap = ast.Call(ast.Name("_replay_fraction", ast.Load()), [node], [])
            return ast.copy_location(wrap, node)
        return node


def main():
    global _report
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("client", type=Path, help="trusted Python test file; runs its code")
    parser.add_argument("--target", required=True, help="exact imported module name")
    parser.add_argument("--baseline", action="store_true", help="run the same tests unchanged")
    args = parser.parse_args()
    _report = _Report(args.target)
    path = args.client.resolve()
    tree = ast.parse(path.read_bytes(), filename=str(path))
    mod = ModuleType("_fraction_client")
    mod.__file__ = str(path)
    sys.modules[mod.__name__] = mod
    sys.path.insert(0, str(path.parent))
    if not args.baseline:
        if any(isinstance(n,ast.Name) and n.id == "_replay_fraction" for n in ast.walk(tree)):
            parser.error("reserved client name _replay_fraction")
        tree = ast.fix_missing_locations(_Constructors(tree).visit(tree))
        mod._replay_fraction = _report.inject
        sys.setprofile(_report.observe)
    try:
        exec(compile(tree,str(path),"exec"),vars(mod))
        suite = unittest.defaultTestLoader.loadTestsFromModule(mod)
        result = unittest.TextTestRunner().run(suite)
    finally:
        if not args.baseline:
            sys.setprofile(None)
    ok = result.wasSuccessful() and result.testsRun>len(result.skipped)
    print(json.dumps(dict(target=args.target,baseline=args.baseline,tests=result.testsRun,
                          skipped=len(result.skipped),success=ok,injected=_report.injected,
                          reached=_report.reached,lines=sorted(_report.lines))))
    if not ok:
        return 2
    if _report.lines:
        return 1
    return 0 if args.baseline or _report.reached else 2


if __name__ == "__main__":
    sys.exit(main())
