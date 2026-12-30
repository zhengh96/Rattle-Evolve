"""Replay a trusted unittest file with marked integer components in Fraction calls."""

import argparse
import ast
from contextlib import redirect_stdout
from fractions import Fraction
import json
from pathlib import Path
import sys
import traceback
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
        self.active = False
        self.current = False
        self.products = set()

    def start(self):
        self.active = True
        self.current = False
        self.products.clear()
        if self.injected and not self.reached:
            sys.setprofile(self.observe)

    def observe(self, frame, event, arg):
        if event == "call" and frame.f_globals.get("__name__") == self.target:
            if any(_marked(x) for x in frame.f_locals.values()):
                self.current = True
                sys.setprofile(None)

    def multiply(self, frame):
        if not self.active:
            return
        while frame and frame.f_globals.get("__name__") == "fractions":
            frame = frame.f_back
        if frame and frame.f_globals.get("__name__") == self.target:
            self.products.add(frame.f_lineno)

    def constructor(self, fn):
        return self.inject if fn is Fraction else fn

    def inject(self, *args, **kwargs):
        value = Fraction(*args, **kwargs)
        q = Fraction(_Source(value.numerator), _Source(value.denominator))
        if not _marked(q):
            raise RuntimeError("this interpreter discarded the probe components")
        self.injected += 1
        if self.active and not (self.current or self.reached):
            sys.setprofile(self.observe)
        return q


class _Results(unittest.TextTestResult):
    passed = 0

    def startTest(self, test):
        super().startTest(test)
        _report.start()

    def addSuccess(self, test):
        self.passed += 1
        _report.reached |= _report.current
        _report.lines.update(_report.products)
        super().addSuccess(test)

    def stopTest(self, test):
        sys.setprofile(None)
        _report.active = False
        super().stopTest(test)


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
        self.hook = "_replay_fraction"
        identifiers = ast.dump(tree)
        while self.hook in identifiers:
            self.hook += "_"
        self.names = {alias.asname or alias.name for node in ast.walk(tree)
                      if isinstance(node, ast.ImportFrom) and node.module == "fractions"
                      for alias in node.names if alias.name == "Fraction"}

    def visit_Call(self, node):
        self.generic_visit(node)
        if isinstance(node.func, ast.Name) and node.func.id in self.names:
            wrap = ast.Call(ast.Name(self.hook, ast.Load()), [node.func], [])
            node.func = ast.copy_location(wrap, node.func)
        return node


def _run(args):
    path = args.client.resolve()
    tree = ast.parse(path.read_bytes(), filename=str(path))
    mod = ModuleType("_fraction_client")
    mod.__file__ = str(path)
    sys.modules[mod.__name__] = mod
    sys.path.insert(0, str(path.parent))
    if not args.baseline:
        transform = _Constructors(tree)
        tree = ast.fix_missing_locations(transform.visit(tree))
        setattr(mod, transform.hook, _report.constructor)
    exec(compile(tree, str(path), "exec"), vars(mod))
    suite = unittest.defaultTestLoader.loadTestsFromModule(mod)
    return unittest.TextTestRunner(resultclass=_Results).run(suite)


def main():
    global _report
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("client", type=Path, help="trusted Python test file; runs its code")
    parser.add_argument("--target", required=True, help="exact imported module name")
    parser.add_argument("--baseline", action="store_true", help="run the same tests unchanged")
    args = parser.parse_args()
    _report = _Report(args.target)
    result = None
    try:
        with redirect_stdout(sys.stderr):
            result = _run(args)
    except (Exception, SystemExit):
        traceback.print_exc()
    finally:
        sys.setprofile(None)
    ok = result is not None and result.wasSuccessful() and result.passed > 0
    print(json.dumps(dict(target=args.target, baseline=args.baseline, success=ok,
                          tests=result.testsRun if result else 0, passed=result.passed if result else 0,
                          skipped=len(result.skipped) if result else 0, injected=_report.injected,
                          reached=_report.reached, lines=sorted(_report.lines))))
    if not ok:
        return 2
    if _report.lines:
        return 1
    return 0 if args.baseline or _report.reached else 2


if __name__ == "__main__":
    sys.exit(main())
