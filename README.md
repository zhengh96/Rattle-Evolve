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

## Which paired measurements should survive a handoff?

Suppose two instruments record contributions to the same residual. A later analyst will keep both streams but may lose the links between rows. Before separating the streams, use [the pairing planner](research/pairing.md) to identify which exact mean scores preserve all the comparisons you have specified.

```python
from rattle_evolve.pairing import capture

values = [-1, 1]
def change(scale):
    return [[(scale*x+y)**2 - (x+y)**2 for y in values] for x in values]

record, saved = capture([change(0), change(2)], [0, 1])
assert record.keep == (0,)
assert record.restore(saved) == (-3, 5)
```

The comparison at scale zero reverses sign if the streams are paired in reverse order. Saving just the two separate histograms loses that distinction. Keep the original links whenever possible. This calculation assumes equal weights and a common pairing across all comparisons.

## Research protocol

We track [transfer, independent validation and return of improvements](research/transfer.md). The initial release contains an executable example and a protocol. No claim of autonomous research gain is made. All examples here are synthetic. This repository does not include a docking engine, private research traces, held-out tasks or a model.

[MIT license](LICENSE)
