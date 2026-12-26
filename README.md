# Rattle-Evolve

Can one scientific agent pass a capability to another agent that can choose it, verify it, improve it and return a better version? This repository publishes small reproducible experiments and tools for testing that question. A stronger tool alone does not establish better research performance.

## Which measurements should you repeat?

Use [repeat allocation](research/repeat-value.md) to audit a frozen rule on historical triplicates. It separates the benefit of buying repeats on selected items from the effect of choosing particular first measurements. All role assignments are integrated exactly, including decisions at ties. To measure the extra gain from choosing difficult items over buying uniformly, subtract `out.baseline * budget / (4 * len(values))` from `out.between`.

```python
from fractions import Fraction
from rattle_evolve.repeat import evaluate

# Rows are items. Scores must come from the matching single trial alone.
values = [(-1, 0, 1), (7, 7, 7)]
priority = [(0, 2, 0), (1, 1, 1)]
budget = 1
out = evaluate(values, priority, budget)
assert out.baseline == 1
assert out.loss == Fraction(29, 24)  # buying according to this rule hurts
assert out.expected_cost([(10, 1, 1), (4, 4, 4)]) == Fraction(9, 2)
```

Use three completed trials per item, a fixed purchase count and a predeclared row order. If trial prices vary, `expected_cost` measures the expected repeat bill under that same rule. It cannot guarantee a deadline or detect a bias shared by all trials. The example is synthetic. See [how to return a change](research/transfer.md) for evidence and rollback requirements.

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
