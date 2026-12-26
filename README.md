# Rattle-Evolve

Can one scientific agent pass a capability to another agent that can choose it, verify it, improve it and return a better version? This repository publishes small reproducible experiments and tools for testing that question. A stronger tool alone does not establish better research performance.

## Try the portable preview

This preview combines the public candidates in [one Python 3.12 distribution](research/preview.md). It uses only the standard library at runtime and requires no particular model, API key or agent host. The scientific functions are available directly in Python. A command-line catalog exposes their assumptions and signatures to other clients.

From a reviewed checkout, run `python3.12 -B -m unittest discover -s tests`. To install into a separate environment, run

```sh
python3.12 -m venv .venv
.venv/bin/python -m pip install .
.venv/bin/python -I -m rattle_evolve
.venv/bin/python -I -m rattle_evolve --check
.venv/bin/python -I -m rattle_evolve --show roster
.venv/bin/python -I -m rattle_evolve --json
```

Use `--show NAME --json` for a single guide and `--check NAME` to verify its synthetic example. The checks test the installation. Callers still need to establish the scientific assumptions. To pass a correction forward, follow the [return procedure](research/preview.md#returning-a-correction).

## Example · exact distance bounds

Use integer arithmetic to enclose the sum of Euclidean lengths of rational displacement vectors. The comparison can abstain at a specified precision limit.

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
