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

## Should a new pilot borrow from an older measurement?

If you have at least two current repeats, compare a **fixed** pooling rule with using one new reading alone. Positive excess means higher squared error in this replay. Keep paired readings together. Even the sign can depend on the pairing.

```python
from fractions import Fraction
from rattle_evolve.pooling import excess, paired_excess

assert excess([-1, 1], 0, Fraction(1, 2)) == Fraction(-7, 4)
assert paired_excess([(-1, -1), (1, 1)], (1, 0), (1, 1)) == 1
assert paired_excess([(-1, 1), (1, -1)], (1, 0), (1, 1)) == -11
```

Shared starts and adaptive weights can invalidate forecasts of future benefit. See [what the score estimates, with an exact sign reversal](research/pooling.md) before using it to plan new work.

## Research protocol

We track [transfer, independent validation and return of improvements](research/transfer.md). The initial release contains an executable example and a protocol. No claim of autonomous research gain is made. All examples here are synthetic. This repository does not include a docking engine, private research traces, held-out tasks or a model.

[MIT license](LICENSE)
