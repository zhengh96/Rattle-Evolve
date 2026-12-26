# Rattle-Evolve

Can one scientific agent pass a capability to another agent that can choose it, verify it, improve it and return a better version? This repository publishes small reproducible experiments and tools for testing that question. A stronger tool alone does not establish better research performance.

## Can I trust the free energy differences from a numerical fit?

Use [finite MBAR contrast bounds](research/contrast.md) when all states are sampled and you have the complete table of reduced potentials. A small residual can accompany a large error. This offline check combines a residual bound with overlap across states. It also handles deterministic uncertainty in every table entry.

```python
from fractions import Fraction as F
from rattle_evolve.contrast import bound

fit = bound([1, 1], [0, 0], [[0, 0], [0, 0]], error=F(1, 100))
assert fit.within(F(3, 100))
assert not fit.within(F(2, 100))  # equality fails a strict test
weak = bound([1, 1], [0, 1], [[0, 500], [500, 0]])
assert weak.radius is None
```

The second table is symmetric and its true contrast is zero. The candidate is wrong by one reduced unit even though the residual is tiny. A missing bound means the check abstains. This tool cannot assess sampling bias or validate the physical model. All examples are synthetic. See [returning a change](research/transfer.md) for independent verification and rollback.

To build a custom analysis from certified per-row probabilities, use [lower_row and the missing mass](research/contrast.md#reuse-one-row). It uses the same arithmetic as the full checker.

## Exact distance bounds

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

## Research protocol

We track [transfer, independent validation and return of improvements](research/transfer.md). The initial release contains an executable example and a protocol. No claim of autonomous research gain is made. All examples here are synthetic. This repository does not include a docking engine, private research traces, held-out tasks or a model.

[MIT license](LICENSE)
