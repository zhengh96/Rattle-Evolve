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

## Checking an analytic reference

Use `contains_root` to test a closed rational interval against an analytic length of the form √(a + b√d). A rounded reference can agree with a wrong singleton. This [worked example](research/reference.md) was developed in response to an independent review.

```python
from fractions import Fraction
from rattle_evolve.reference import contains_root

q = Fraction(4160783518353059, 2251799813685248)
assert not contains_root(q, q, a=2, b=1, d=2)
assert contains_root(q, q + Fraction(1, 2**52), a=2, b=1, d=2)
```

## Comparing two paths

Two separately computed intervals can overlap at every precision. The [path comparison](research/paths.md) works with the signed difference. Both paths must use displacements in the same units and dimension.

```python
from fractions import Fraction
from rattle_evolve.paths import compare_paths

assert compare_paths([(1, 1), (1, 1)], [(2, 2)]).decision == "equal"
a, b = [(1, 1)], [(1, 1 + Fraction(1, 2**300))]
assert compare_paths(a, b, limit=37, rank_limit=1).decision == "unresolved"
assert compare_paths(a, b, limit=37, rank_limit=2).upper < 0
```

## Research protocol

We track [transfer, independent validation and return of improvements](research/transfer.md). The initial release contains an executable example and a protocol. No claim of autonomous research gain is made. All examples here are synthetic. This repository does not include a docking engine, private research traces, held-out tasks or a model.

[MIT license](LICENSE)
