# Rattle-Evolve

Can one scientific agent pass a capability to another agent that can choose it, verify it, improve it and return a better version? This repository publishes small reproducible experiments and tools for testing that question. A stronger tool alone does not establish better research performance.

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

## Growth on a geometric grid

When a positive quantity increases by a multiple of its enclosing grid power, [bound the long-run growth](research/growth.md) or [check a proposed cycle](skills/geometric-growth/SKILL.md).

```python
from fractions import Fraction as Q
from rattle_evolve.growth import bounds, invariant_rate, periodic_rate

assert bounds(3, Q(1, 2), 20) == (Q(1, 2), Q(1, 2))
assert periodic_rate(3, Q(1, 2), 1, (1, 0)) == Q(1, 2)
assert periodic_rate(3, Q(1, 2), 1, (0, 1)) is None
assert invariant_rate(2, Q(1, 2), Q(1, 2), 1, 1) == 1
```

## Research protocol

We track [transfer, independent validation and return of improvements](research/transfer.md). The initial release contains an executable example and a protocol. No claim of autonomous research gain is made. All examples here are synthetic. This repository does not include a docking engine, private research traces, held-out tasks or a model.

[MIT license](LICENSE)
