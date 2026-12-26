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

## How much error can a short importance run have?

Estimate a finite normalizing constant with four independent draws. Two proposals can rank in opposite orders by variance and expected absolute relative error. This small exact check uses only synthetic integer masses.

```python
from rattle_evolve.risk import enclose

target = [4, 96]
left = enclose(target, [1, 99], draws=4)
right = enclose(target, [9, 91], draws=4)
assert left[1] < right[0]
```

See the [derivation and example](research/risk.md). The reference requires an enumerated target for offline evaluation. It uses only the Python standard library.

## How often could an entire run miss an event?

For a [fixed list of runs](research/roster.md), include every start once, even when follow-up ended early. Each row contains an origin ID, the number of consecutive observations checked and the one-based first hit, if observed.

```python
from fractions import Fraction as Q
from rattle_evolve.roster import first_window

counts = first_window(3, [("a", 4, 4), ("b", 1, 1), ("c", 2, None)])
assert counts.fractions == (Q(1, 3), Q(2, 3))
```

These fractions describe only the listed starts. They cannot serve as probability inputs to the methods below.

For exact stationary miss probabilities and a separately justified spectral bound, use the [consecutive miss bounds](research/avoidance.md). In this example the probability of a miss is 4/5 and the probability of two consecutive misses is 7/10. The finite reversible chain must have all nonconstant eigenvalues in [0, 3/5].

```python
from fractions import Fraction as Q
from rattle_evolve.avoidance import bounds

assert bounds([Q(4,5), Q(7,10)], Q(3,5), 3) == (Q(49,80), Q(313,500))
```

The bounds are simultaneously attainable at all longer horizons. Substituting observed frequencies can give an incorrect answer even when the input passes every consistency test. See the [agent instructions](skills/finite-sampling/SKILL.md).

## Only one duration was recorded

Use [single-duration bounds](research/window.md) when the record contains a guaranteed probability interval or counts from independent equilibrium starts. Suppose 8 of 40 independent runs miss an event in all three observations. In this example the reversible chain has all nonconstant eigenvalues in [0, 2/3]. What is the complete-miss probability over nine observations?

```python
from fractions import Fraction as Q
from rattle_evolve.window import from_independent_runs

lo, hi = from_independent_runs(3, 9, Q(2,3), starts=40, misses=8, alpha=Q(1,20))
assert 0 < lo < Q(1,1000) and Q(12,100) < hi < Q(13,100)
```

The resulting 95% confidence interval, rounded outward to five decimal places, is 0.00074 to 0.12213. The spectral cap must be justified independently. Overlapping windows do not qualify as independent starts.

Installed agent guides and derivations are under `share/rattle-evolve/` in the environment prefix. For rollback remove the isolated environment or reinstall the previously reviewed revision.

## What could be lost by merging observations?

A later agent can fund selected cases under an expected budget. Three distinguishable signals occur with relative frequencies 3, 1 and 4. The first two get the same label. Compare optimal funding with and without the full observation for every possible conditional reward in [0,1].

```python
from fractions import Fraction as Q
from rattle_evolve.reporting import audit

result = audit([3, 1, 4], ["small", "small", "large"])
assert result.loss == Q(3, 32)
assert result.budget == Q(1, 8) and result.successes == (1,)
```

For this witness, only the second signal pays. With full observations the return is 1/8. With labels alone it is 1/32. The gap of 3/32 is the most the merger can cost in this model. See the [proof, assumptions and resource limits](research/reporting.md).

## Research protocol

We track [transfer, independent validation and return of improvements](research/transfer.md). The initial release contains an executable example and a protocol. No claim of autonomous research gain is made. All examples here are synthetic. This repository does not include a docking engine, private research traces, held-out tasks or a model.

[MIT license](LICENSE)
