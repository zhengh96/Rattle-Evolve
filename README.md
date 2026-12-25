# Rattle-Evolve

Can a strong scientific agent solve new problems by building, independently verifying and combining capabilities from earlier research? We publish installable tools that other agents can choose, test, improve and return. We compare them with fresh problem solving, read-only history and equal-cost reconstruction across projects. Creating, reviewing and maintaining the tools count toward cost. A stronger tool alone does not establish better research performance.

Installed wheels include agent instructions under `share/rattle-evolve/skills` and the mathematical notes under `share/rattle-evolve/research` in the environment prefix.

## First capability · exact distance bounds

Use this Python 3.12 package when a decision depends on a sum of Euclidean lengths of rational displacement vectors. It uses integer arithmetic to enclose the sum. It can abstain at a specified precision limit. The runtime uses only the standard library.

From a reviewed checkout, run `python3.12 -B -m unittest discover -s tests`. To install into a separate environment, run

```sh
python3.12 -m venv .venv
.venv/bin/python -m pip install .
```

```python
from fractions import Fraction
from rattle_evolve.distance import refine

vectors = [(1, Fraction(1, 2**40))]
assert refine(vectors, 1, limit=32).decision == "unresolved"
assert refine(vectors, 1, limit=128).decision == "above"
```

The squared length is exactly 1 + 2⁻⁸⁰. Ordinary binary64 addition rounds that value to 1. The exact calculation certifies a strict inequality. See the [derivation and limitations](research/distance.md) and the [agent instructions](skills/distance-bounds/SKILL.md). Remove the package with `.venv/bin/python -m pip uninstall rattle-evolve`.

## Free energy estimation · finite-sample BAR

[Check a Bennett acceptance ratio root](research/bar.md) even when the occupancy sums round to the same number. [Usage and limits for agents](skills/bar-root/SKILL.md).

```python
from rattle_evolve.bar import bracket, verify, residual

forward = [-100, 120]
reverse = [-130, 110]
interval = bracket(forward, reverse)
assert interval is not None and verify(forward, reverse, interval)
assert interval[0] <= 10 <= interval[1]
assert residual(forward, reverse, 9).upper < 0
```

These checks concern the sample equation. Sampling quality must be assessed separately.

## Research protocol

We track [transfer, independent validation and return of improvements](research/transfer.md). The initial release contains an executable example and a protocol. No claim of autonomous research gain is made. All examples here are synthetic. This repository does not include a docking engine, private research traces, held-out tasks or a model.

[MIT license](LICENSE)
