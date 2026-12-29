"""Discover installed capabilities and verify them using fixed synthetic examples."""
import argparse
from importlib import import_module
from importlib.metadata import distribution
from inspect import signature
import json
from pathlib import Path

from . import __version__


_GUIDES = {
    "conditional": ("conditional-root",),
    "label_path": ("label_path", "count_motion"),
    "profile_box": ("balanced-minimum", "fractional-minimum"),
    "repeat": ("repeat-value",),
}


def guide(name):
    return "\n".join(_read_guide(stem) for stem in _GUIDES.get(name, (name,)))


def _read_guide(name):
    root = Path(__file__).resolve().parent.parent
    if (root / "pyproject.toml").is_file():
        return (root / "research" / f"{name}.md").read_text(encoding="utf-8")
    package = distribution("rattle-evolve")
    suffix = ("share", "rattle-evolve", "research", f"{name}.md")
    candidates = [p for p in package.files or () if p.parts[-4:] == suffix]
    if len(candidates) != 1 or package.version != __version__:
        raise RuntimeError("Install this revision in a clean environment to get matching guides.")
    return candidates[0].read_text(encoding="utf-8")


def _paired_entry():
    from .pooling import paired_excess
    return {
        "entry": paired_excess.__name__,
        "callable": f"{paired_excess.__module__}.{paired_excess.__name__}",
        "signature": paired_excess.__name__ + str(signature(paired_excess)),
        "returns": "Fraction, mean over pilots of pooled squared loss minus unpooled squared loss "
                   "against the remaining pairs' mean difference, positive means worse.",
        "question": "How does fixed historical pooling change squared loss for a paired difference?",
        "requires": "Use left minus right, two or more intact pairs of exact rational readings, "
                    "and a historical pair and separate weights in [0, 1] fixed before the replay.",
        "avoid": "Do not break the pairing, subtract marginal losses or assume independent future benefit.",
    }


def _stride_entry():
    from .refresh import stride_two
    return {
        "entry": stride_two.__name__,
        "callable": f"{stride_two.__module__}.{stride_two.__name__}",
        "signature": stride_two.__name__ + str(signature(stride_two)),
        "returns": "A prior, label word and probability discrepancy, or None for joint independence.",
        "question": "Are stationary labels kept every other draw jointly independent?",
        "requires": "Use the same normalized symmetric flows as audit. Specify one exact prior or omit it to test all interior priors.",
        "avoid": "Use small finite models only. A single lag-two correlation is insufficient.",
    }


def main():
    catalog = json.loads(Path(__file__).with_name("catalog.json").read_text(encoding="utf-8"))
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--json", action="store_true", help="emit machine-readable results")
    action = parser.add_mutually_exclusive_group()
    action.add_argument("--show", choices=sorted(catalog), metavar="NAME", help="read assumptions and derivation")
    action.add_argument("--check", choices=["all", *catalog], const="all", nargs="?", metavar="NAME",
                        help="run one built-in example or all of them")
    args = parser.parse_args()
    output = {"version": __version__}
    if args.check:
        from .examples import EXAMPLES
        names = sorted(catalog) if args.check == "all" else [args.check]
        for name in names:
            EXAMPLES[name]()
        output["passed"] = names
        lines = ["Passed synthetic checks for " + ", ".join(names)]
    else:
        names = [args.show] if args.show else sorted(catalog)
        output["capabilities"] = {name: catalog[name] for name in names}
        lines = [f"{key:12} {catalog[key]['question']}" for key in names]
        for module, build in (("pooling", _paired_entry), ("refresh", _stride_entry)):
            if module not in names:
                continue
            related = build()
            output.setdefault("related", {})[module] = [related]
            lines.append(f"{module:12} {related['entry']}: {related['question']}")
            if args.show:
                lines.extend([related[k] for k in ("signature","requires","returns","avoid")])
        if args.show:
            item = catalog[args.show]
            entry = getattr(import_module(f"rattle_evolve.{args.show}"), item["entry"])
            output["signature"] = item["entry"] + str(signature(entry))
            output["guide"] = guide(args.show)
            lines.extend([f"from rattle_evolve.{args.show} import {item['entry']}",
                          output["signature"], item["requires"], item["avoid"], "", output["guide"]])
        else:
            lines.append("Run with --show NAME for limits, --check for built-in checks or --json for agent use.")
    print(json.dumps(output, ensure_ascii=False) if args.json else "\n".join(lines))


if __name__ == "__main__":
    main()
